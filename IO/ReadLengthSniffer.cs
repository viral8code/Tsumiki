using System.Collections.Concurrent;
using Tsumiki.Utilities;

namespace Tsumiki.IO
{
    /// <summary>
    /// リードファイルの先頭を標本抽出して代表的なリード長を求める
    /// </summary>
    internal static class ReadLengthSniffer
    {
        #region 内部変数

        /// <summary>
        /// 数えたファイルごとの、数えたときの長さと更新時刻と、リード長ごとの本数
        /// </summary>
        private static readonly ConcurrentDictionary<string, ((long A_長さ, DateTime A_更新時刻) A_版, IReadOnlyDictionary<int, long> A_分布)> _数えた分布群 = new();

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 標本の中央値をリード長とする
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <param name="p_標本上限"></param>
        /// <returns></returns>
        public static int? Get_代表リード長(string p_ファイルパス, int p_標本上限 = 20_000)
        {
            var l_長さ標本 = new List<int>();
            using (var l_読み込み = new FastqReader(p_ファイルパス))
            {
                while (l_長さ標本.Count < p_標本上限 && l_読み込み.Has続き())
                {
                    l_長さ標本.Add(l_読み込み.Get_次のレコード().A_配列.Length);
                }
            }

            if (l_長さ標本.Count == 0)
            {
                return null;
            }

            l_長さ標本.Sort();
            return l_長さ標本[l_長さ標本.Count / 2];
        }

        /// <summary>
        /// リード長ごとの本数を全リードから数える (一度数えたファイルは、書き換わっていなければ数えた分布を返す)
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <returns></returns>
        public static IReadOnlyDictionary<int, long> Get_リード長分布(string p_ファイルパス)
        {
            Dictionary<int, long> l_分布 = [];
            if (!中間データ置き場.Is存在(p_ファイルパス))
            {
                return l_分布;
            }

            var l_情報 = new FileInfo(p_ファイルパス);
            var l_キー = Path.GetFullPath(p_ファイルパス);
            if (l_情報.Exists && _数えた分布群.TryGetValue(l_キー, out var l_数えた分布) && l_数えた分布.A_版 == (l_情報.Length, l_情報.LastWriteTimeUtc))
            {
                return l_数えた分布.A_分布;
            }

            using var l_読み込み = new FastqReader(p_ファイルパス);
            while (l_読み込み.Has続き())
            {
                var l_長さ = l_読み込み.Get_次のレコード().A_配列.Length;
                l_分布[l_長さ] = l_分布.GetValueOrDefault(l_長さ) + 1L;
            }

            if (l_情報.Exists)
            {
                _数えた分布群[l_キー] = ((l_情報.Length, l_情報.LastWriteTimeUtc), l_分布);
            }

            return l_分布;
        }

        /// <summary>
        /// k の梯子の上限を決めるリード長
        /// </summary>
        /// <param name="p_分布">リード長ごとの本数</param>
        /// <param name="p_必要な塩基の割合">この割合以上の塩基を供給する長さまでを採る</param>
        /// <returns>1 リードも無ければ null</returns>
        public static int? Get_梯子上限のリード長(IReadOnlyDictionary<int, long> p_分布, double p_必要な塩基の割合 = 0.1D)
        {
            if (p_分布.Count == 0)
            {
                return null;
            }

            var l_総塩基 = p_分布.Sum(x => (double)x.Key * x.Value);
            if (l_総塩基 <= 0D)
            {
                return null;
            }

            var l_長い順 = p_分布.Keys.OrderByDescending(x => x).ToList();
            var l_累積 = 0D;
            foreach (var l_長さ in l_長い順)
            {
                l_累積 += (double)l_長さ * p_分布[l_長さ];
                if (l_累積 / l_総塩基 >= p_必要な塩基の割合)
                {
                    return l_長さ;
                }
            }

            return l_長い順[^1];
        }

        /// <summary>
        /// 両ファイルの代表リード長のうち短いほう
        /// </summary>
        /// <param name="p_順リードのパス"></param>
        /// <param name="p_逆リードのパス"></param>
        /// <param name="p_標本上限"></param>
        /// <returns></returns>
        public static int? Get_代表リード長(string p_順リードのパス, string? p_逆リードのパス, int p_標本上限 = 20_000)
        {
            var l_リード長1 = Get_代表リード長(p_順リードのパス, p_標本上限);
            if (string.IsNullOrWhiteSpace(p_逆リードのパス))
            {
                return l_リード長1;
            }

            var l_リード長2 = Get_代表リード長(p_逆リードのパス, p_標本上限);
            return l_リード長1 is not { } l_基準長 ? l_リード長2 : l_リード長2 is not { } l_比較長 ? l_リード長1 : Math.Min(l_基準長, l_比較長);
        }

        /// <summary>
        /// 全ライブラリを合わせた分布から、k の梯子の上限を決めるリード長を返す
        /// </summary>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_分布">数え上げた分布の書き留め先</param>
        /// <returns></returns>
        public static int? Get_梯子上限のリード長(IEnumerable<(string A_順リード, string A_逆リード)> p_ライブラリ群, out Dictionary<int, long> p_分布)
        {
            p_分布 = [];
            foreach (var (l_順リード, l_逆リード) in p_ライブラリ群)
            {
                Task<IReadOnlyDictionary<int, long>>[] l_数える群 = [Task.Run(() => Get_リード長分布(l_順リード)), Task.Run(() => Get_リード長分布(l_逆リード))];
                Task.WhenAll(l_数える群).ContinueWith(static _ => { }, TaskScheduler.Default).Wait();
                foreach (var l_分布 in l_数える群.Select(static x => x.GetAwaiter().GetResult()))
                {
                    foreach (var (l_長さ, l_本数) in l_分布)
                    {
                        p_分布[l_長さ] = p_分布.GetValueOrDefault(l_長さ) + l_本数;
                    }
                }
            }

            return Get_梯子上限のリード長(p_分布);
        }

        #endregion
    }
}
