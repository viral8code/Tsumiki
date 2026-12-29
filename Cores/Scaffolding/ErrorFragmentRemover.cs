using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// コピー数の多いプラスミドなどの深い配列の、読み誤りだけからできた短い配列を最終配列から除く
    /// </summary>
    internal static class ErrorFragmentRemover
    {
        #region 定数

        /// <summary>
        /// 調べる配列の長さの上限 (リード長の倍数)
        /// </summary>
        internal const int C_調べる長さの倍率 = 2;

        /// <summary>
        /// 読み誤りとみなす、ほかの配列に無い部分のリードの本数の、ほかの配列にもある部分の本数に対する比
        /// </summary>
        internal const double C_読み誤りとみなす比 = 0.05D;

        /// <summary>
        /// 長い配列に無い部分のリードの本数が、長い配列全体の中央に対してこの比以上なら、染色体の配列とみなす
        /// </summary>
        internal const double C_染色体とみなす比 = 0.5D;

        /// <summary>
        /// 残す、ほかの配列に無い部分のリードの本数の、ほかの配列にもある部分の本数に対する比
        /// </summary>
        private const double C_残す比 = 0.25D;

        /// <summary>
        /// 長い配列の型違いとみなす、違いの長さに対する割合
        /// </summary>
        private const double C_型違いの違いの割合 = 0.02D;

        /// <summary>
        /// 長い配列の型違いとみなす、違いの数の下限
        /// </summary>
        private const int C_型違いの違いの数 = 2;

        /// <summary>
        /// 1 つの窓について覚える、長い配列での場所の数
        /// </summary>
        private const int C_覚える場所の数 = 8;

        /// <summary>
        /// 長い配列全体の中央を決めるのに見る窓の数
        /// </summary>
        private const int C_見本の数 = 1_001;

        /// <summary>
        /// 1 本の配列の、長い配列に無い部分とある部分のそれぞれで、リードの本数を数える窓の数の目安
        /// </summary>
        private const int C_数える窓の数 = 15;

        /// <summary>
        /// リードの本数を数える上限
        /// </summary>
        private const int C_数える上限 = 10_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一部が長い配列と同じで、残りの部分のリードが同じ部分の 4 分の 1 に満たない短い配列のうち、次の 2 つ以上に当たるものを除く<br/>
        /// 残りの部分のリードが同じ部分の 5% に満たない、残りの部分が長い配列全体の中央の半分より浅い、全体が長い配列の 1 か所の型違い
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>残った配列群</returns>
        public static List<(string A_ID, string A_配列)> Get_残した配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_リード索引, int p_リード長)
        {
            var l_窓長 = p_リード索引.A_最短の問い合わせ長;
            var l_候補 = p_配列群.Where(x => x.A_配列.Length <= C_調べる長さの倍率 * p_リード長 && !Util.Is環状の名前(x.A_ID)).ToHashSet();
            var l_長い配列群 = p_配列群.Where(x => !l_候補.Contains(x)).Select(x => Util.Is環状の名前(x.A_ID) ? x.A_配列 + x.A_配列[..Math.Min(x.A_配列.Length, C_調べる長さの倍率 * p_リード長)] : x.A_配列).ToList();
            var l_場所 = l_候補.SelectMany(x => Get_窓群(x.A_配列, l_窓長)).Select(x => x.A_キー).Distinct().ToDictionary(x => x, _ => new List<(string A_配列, int A_開始)>());
            foreach (var l_配列 in l_場所.Count == 0 ? [] : l_長い配列群)
            {
                foreach (var (l_開始, l_キー) in Get_窓群(l_配列, l_窓長))
                {
                    if (l_場所.TryGetValue(l_キー, out var l_一覧) && l_一覧.Count < C_覚える場所の数)
                    {
                        l_一覧.Add((l_配列, l_開始));
                    }
                }
            }

            var l_染色体の下限 = l_場所.Values.All(x => x.Count == 0) ? 0D : C_染色体とみなす比 * Get_中央の本数([.. p_配列群.Where(x => !l_候補.Contains(x)).Select(x => x.A_配列)], p_リード索引);
            return [.. p_配列群.AsParallel().AsOrdered().WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)).Where(x => !l_候補.Contains(x) || !Is読み誤り(x.A_配列, l_場所, p_リード索引, l_染色体の下限))];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 長い配列に無い部分のリードの本数と、全体の並び方から、読み誤りだけの配列とみなすか
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_場所">窓ごとの、長い配列での場所</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_染色体の下限">これ以上のリードがあれば、染色体の配列とみなす本数</param>
        /// <returns></returns>
        private static bool Is読み誤り(string p_配列, Dictionary<(UInt128, UInt128), List<(string A_配列, int A_開始)>> p_場所, ReadMinimizerIndex p_リード索引, double p_染色体の下限)
        {
            var l_窓群 = Get_窓群(p_配列, p_リード索引.A_最短の問い合わせ長).ToList();
            var l_開始 = l_窓群.ToLookup(x => p_場所[x.A_キー].Count > 0, x => x.A_開始);
            if (l_開始.Count < 2)
            {
                return false;
            }

            var (l_無い部分, l_ある部分) = (Get_本数(p_配列, [.. l_開始[false]], p_リード索引), Get_本数(p_配列, [.. l_開始[true]], p_リード索引));
            if (l_無い部分 >= C_残す比 * l_ある部分)
            {
                return false;
            }

            var l_Is少ない = l_無い部分 < C_読み誤りとみなす比 * l_ある部分;
            var l_Is浅い = l_無い部分 < p_染色体の下限;
            return (l_Is少ない && l_Is浅い) || ((l_Is少ない || l_Is浅い) && Is型違い(p_配列, [.. l_窓群.Where(x => p_場所[x.A_キー].Count > 0).Select(x => (x.A_開始, p_場所[x.A_キー]))], p_リード索引.A_最短の問い合わせ長));
        }

        /// <summary>
        /// 窓群から等間隔に選んだ窓の、リードの本数の中央を返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_開始群">窓の開始位置 (1 つ以上)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <returns></returns>
        private static int Get_本数(string p_配列, List<int> p_開始群, ReadMinimizerIndex p_リード索引)
        {
            var l_間隔 = Math.Max(1, p_開始群.Count / C_数える窓の数);
            return Get_中央値(p_開始群.Where((_, i) => i % l_間隔 == l_間隔 / 2).Select(x => p_リード索引.Get_出現数(p_配列.AsSpan(x, p_リード索引.A_最短の問い合わせ長), C_数える上限)));
        }

        /// <summary>
        /// 配列の全体が、長い配列の 1 か所に少ない違いで並ぶか
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_ある窓">長い配列にもある窓の開始位置と、長い配列での場所 (1 つ以上)</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <returns></returns>
        private static bool Is型違い(string p_配列, List<(int A_開始, List<(string A_配列, int A_開始)> A_場所)> p_ある窓, int p_窓長)
        {
            var l_上限 = Math.Max(C_型違いの違いの数, (int)(C_型違いの違いの割合 * p_配列.Length));
            var l_逆相補 = Util.V_逆相補_曖昧塩基あり(p_配列);
            return new[] { p_ある窓[0], p_ある窓[p_ある窓.Count / 2], p_ある窓[^1] }.Any(x => x.A_場所.Any(y =>
            {
                var l_Is順向き = p_配列.AsSpan(x.A_開始, p_窓長).SequenceEqual(y.A_配列.AsSpan(y.A_開始, p_窓長));
                var l_左端 = y.A_開始 - (l_Is順向き ? x.A_開始 : p_配列.Length - p_窓長 - x.A_開始);
                var l_始め = Math.Max(0, l_左端 - l_上限);
                var l_終わり = Math.Min(y.A_配列.Length, l_左端 + p_配列.Length + l_上限);
                return LongReadBridger.Get_半大域の編集距離(l_Is順向き ? p_配列 : l_逆相補, y.A_配列.AsSpan(l_始め, l_終わり - l_始め)).A_距離 <= l_上限;
            }));
        }

        /// <summary>
        /// 配列群から等間隔に取った窓の、リードの本数の中央を返す
        /// </summary>
        /// <param name="p_配列群">配列</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <returns></returns>
        internal static int Get_中央の本数(List<string> p_配列群, ReadMinimizerIndex p_リード索引)
        {
            var l_窓長 = p_リード索引.A_最短の問い合わせ長;
            var l_間隔 = Math.Max(1L, p_配列群.Sum(x => (long)x.Length) / C_見本の数);
            List<int> l_本数群 = [0];
            var l_次 = 0L;
            foreach (var l_配列 in p_配列群)
            {
                for (; l_次 < l_配列.Length; l_次 += l_間隔)
                {
                    if (l_次 + l_窓長 <= l_配列.Length && l_配列.AsSpan((int)l_次, l_窓長).IndexOfAnyExcept(Consts.塩基文字) < 0)
                    {
                        l_本数群.Add(p_リード索引.Get_出現数(l_配列.AsSpan((int)l_次, l_窓長), C_数える上限));
                    }
                }

                l_次 -= l_配列.Length;
            }

            return Get_中央値(l_本数群);
        }

        /// <summary>
        /// 並べたときの中央の値を返す
        /// </summary>
        /// <param name="p_値群">1 つ以上の値</param>
        /// <returns></returns>
        private static int Get_中央値(IEnumerable<int> p_値群)
        {
            var l_昇順 = p_値群.Order().ToList();
            return l_昇順[l_昇順.Count / 2];
        }

        /// <summary>
        /// 配列の、塩基だけからなる窓を返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <returns>窓の開始位置と、向きによらないキー</returns>
        private static IEnumerable<(int A_開始, (UInt128, UInt128) A_キー)> Get_窓群(string p_配列, int p_窓長)
        {
            var l_窓 = new RollingKmer(p_窓長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                if (l_窓.Is成功_追加(p_配列[l_配列の位置], out var l_キー))
                {
                    yield return (l_配列の位置 - p_窓長 + 1, l_キー);
                }
            }
        }

        #endregion
    }
}
