using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 組み上がった配列に全長で完全に一致するリードを、その場所に置く
    /// </summary>
    internal static class ReadPlacer
    {
        #region 定数

        /// <summary>
        /// 場所を引く k-mer の長さ
        /// </summary>
        private const int C_シードの長さ = 32;

        /// <summary>
        /// 片の k-mer を索引に入れる間隔
        /// </summary>
        private const int C_シードの間隔 = 16;

        /// <summary>
        /// 一致する場所があれば必ず見つかる、リードの長さの下限
        /// </summary>
        public const int C_置くリードの長さの下限 = C_シードの長さ + C_シードの間隔 - 1;

        /// <summary>
        /// スレッドあたりの待ち行列の要素数
        /// </summary>
        private const int C_スレッドあたりの待ち行列 = 256;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 全部のリードを配列に当て、全長で一致したものを置き、残りを控えに書く
        /// </summary>
        /// <param name="p_配列群">組み上がった配列、ACGT のほかの文字で分ける</param>
        /// <param name="p_パス群">リードのファイル</param>
        /// <param name="p_スレッド数"></param>
        /// <returns></returns>
        public static 置いたリード Get_置いた結果(IEnumerable<string> p_配列群, IReadOnlyList<string> p_パス群, int p_スレッド数)
        {
            var l_片群 = p_配列群.SelectMany(Get_片群).ToArray();
            var l_逆相補群 = new string[l_片群.Length];
            _ = Parallel.For(0, l_片群.Length, new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, i => l_逆相補群[i] = Util.V_逆相補(l_片群[i]));
            var l_索引 = Get_索引(l_片群);
            var l_置き場所群 = Enumerable.Range(0, p_スレッド数).Select(static _ => new List<リードの置き場所>()).ToArray();
            var l_残りの控えパス群 = new string[p_パス群.Count];
            var l_残りの塩基数 = 0L;
            for (var l_ファイル番号 = 0; l_ファイル番号 < p_パス群.Count; l_ファイル番号++)
            {
                var l_残り群 = Enumerable.Range(0, p_スレッド数).Select(static _ => new List<string>()).ToArray();
                ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * C_スレッドあたりの待ち行列, 塩基列控え.Get_塩基列(p_パス群[l_ファイル番号]), (l_リード, l_ワーカー番号) =>
                {
                    if (Get_置き場所(l_リード, l_片群, l_逆相補群, l_索引) is { } l_場所)
                    {
                        l_置き場所群[l_ワーカー番号].Add(l_場所);
                    }
                    else
                    {
                        l_残り群[l_ワーカー番号].Add(l_リード);
                    }
                });
                l_残りの塩基数 += l_残り群.Sum(static x => x.Sum(static y => (long)y.Length));
                l_残りの控えパス群[l_ファイル番号] = 塩基列控え.Get_書いた控え(l_残り群.SelectMany(static x => x));
            }

            return new 置いたリード(l_片群, l_置き場所群, l_残りの控えパス群, l_残りの塩基数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列を ACGT だけの片に分け、リードを置ける長さのものを返す
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static IEnumerable<string> Get_片群(string p_配列)
        {
            var l_開始 = 0;
            for (var l_位置 = 0; l_位置 <= p_配列.Length; l_位置++)
            {
                if (l_位置 < p_配列.Length && !Util.Is曖昧塩基(p_配列[l_位置]))
                {
                    continue;
                }

                if (l_位置 - l_開始 >= C_置くリードの長さの下限)
                {
                    yield return p_配列[l_開始..l_位置];
                }

                l_開始 = l_位置 + 1;
            }
        }

        /// <summary>
        /// 片の飛び飛びの k-mer の正規形から、初めに現れた場所を引く索引
        /// </summary>
        /// <param name="p_片群"></param>
        /// <returns></returns>
        private static Dictionary<ulong, (int A_片番号, int A_位置)> Get_索引(string[] p_片群)
        {
            Dictionary<ulong, (int A_片番号, int A_位置)> l_索引 = [];
            for (var l_片番号 = 0; l_片番号 < p_片群.Length; l_片番号++)
            {
                var l_窓 = new SmallRollingKmer(C_シードの長さ);
                for (var l_位置 = 0; l_位置 < p_片群[l_片番号].Length; l_位置++)
                {
                    var l_開始 = l_位置 - C_シードの長さ + 1;
                    if (l_窓.Is成功_追加(p_片群[l_片番号][l_位置], out var l_シード) && l_開始 % C_シードの間隔 == 0)
                    {
                        _ = l_索引.TryAdd(l_シード, (l_片番号, l_開始));
                    }
                }
            }

            return l_索引;
        }

        /// <summary>
        /// リードかその逆相補が全長で一致する場所
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_片群"></param>
        /// <param name="p_逆相補群">片の逆相補</param>
        /// <param name="p_索引"></param>
        /// <returns>見つからなければ null</returns>
        private static リードの置き場所? Get_置き場所(string p_リード, string[] p_片群, string[] p_逆相補群, Dictionary<ulong, (int A_片番号, int A_位置)> p_索引)
        {
            if (p_リード.Length < C_置くリードの長さの下限)
            {
                return null;
            }

            var l_窓 = new SmallRollingKmer(C_シードの長さ);
            for (var l_位置 = 0; l_位置 < C_置くリードの長さの下限; l_位置++)
            {
                if (!l_窓.Is成功_追加(p_リード[l_位置], out var l_シード) || !p_索引.TryGetValue(l_シード, out var l_場所))
                {
                    continue;
                }

                var l_片の長さ = p_片群[l_場所.A_片番号].Length;
                var l_シードの開始 = l_位置 - C_シードの長さ + 1;
                var l_順の開始 = l_場所.A_位置 - l_シードの開始;
                if (Has一致(p_片群[l_場所.A_片番号], l_順の開始, p_リード))
                {
                    return new リードの置き場所(l_場所.A_片番号, l_順の開始, p_リード.Length);
                }

                var l_逆の開始 = l_場所.A_位置 + l_位置 + 1 - p_リード.Length;
                if (Has一致(p_逆相補群[l_場所.A_片番号], l_片の長さ - l_逆の開始 - p_リード.Length, p_リード))
                {
                    return new リードの置き場所(l_場所.A_片番号, l_逆の開始, p_リード.Length);
                }
            }

            return null;
        }

        /// <summary>
        /// 配列の位置からリードの全長が収まり、すべての塩基が同じか
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_リード"></param>
        /// <returns></returns>
        private static bool Has一致(string p_配列, int p_開始, string p_リード)
        {
            return p_開始 >= 0 && p_開始 + p_リード.Length <= p_配列.Length && p_配列.AsSpan(p_開始, p_リード.Length).SequenceEqual(p_リード);
        }

        #endregion
    }
}
