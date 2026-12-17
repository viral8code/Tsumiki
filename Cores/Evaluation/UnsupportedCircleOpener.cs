using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 環状の配列を 1 周し、リードがほとんど読んでいない所があれば、そこで開いて線状の配列にする
    /// </summary>
    internal static class UnsupportedCircleOpener
    {
        #region 定数

        /// <summary>
        /// 1 周を調べる窓の長さの、リード長に対する比
        /// </summary>
        internal const double C_窓のリード長比 = 0.5D;

        /// <summary>
        /// 読まれていないとみなす、窓を読んだリードの本数の、その環の中央に対する比
        /// </summary>
        internal const double C_読まれていないとみなす比 = 0.05D;

        /// <summary>
        /// 中央を決めるのに見る窓の数
        /// </summary>
        private const int C_見本の数 = 101;

        /// <summary>
        /// リードの本数を数える上限
        /// </summary>
        private const int C_数える上限 = 100_000;

        /// <summary>
        /// 配列 ID の中で環状の目印の前に付く区切り
        /// </summary>
        private const string C_目印の区切り = "_";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 裏付けの無い環を開いた配列群を返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>配列群 (並びは同じ。開いた配列は ID から環状の目印を外す)</returns>
        public static List<(string A_ID, string A_配列)> Get_開いた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_リード索引, int p_リード長)
        {
            var l_窓長 = Math.Max(p_リード索引.A_最短の問い合わせ長, (int)(C_窓のリード長比 * p_リード長));
            return [.. p_配列群.Select(x => x.A_ID.Contains(Consts.環状の目印, StringComparison.Ordinal) && Get_開く位置(x.A_配列, p_リード索引, l_窓長) is { } l_位置 ? (x.A_ID.Replace(C_目印の区切り + Consts.環状の目印, string.Empty, StringComparison.Ordinal), x.A_配列[l_位置..] + x.A_配列[..l_位置]) : x)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードがほとんど読んでいない窓が最も長く続く所の、中央の位置を返す
        /// </summary>
        /// <param name="p_環">環の配列</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <returns>開く位置、どの窓も読まれていれば null</returns>
        private static int? Get_開く位置(string p_環, ReadMinimizerIndex p_リード索引, int p_窓長)
        {
            if (p_環.Length < p_窓長)
            {
                return null;
            }

            var l_輪 = p_環 + p_環[..(p_窓長 - 1)];
            var l_中央 = Enumerable.Range(0, C_見本の数).Select(x => Get_本数(l_輪, (int)((long)x * p_環.Length / C_見本の数), C_数える上限)).Order().ElementAt(C_見本の数 / 2);
            var l_下限 = Math.Max(1, (int)Math.Ceiling(C_読まれていないとみなす比 * l_中央));
            var l_Is不足 = new bool[p_環.Length];
            _ = Parallel.For(0, p_環.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i => l_Is不足[i] = Get_本数(l_輪, i, l_下限) < l_下限);
            var (l_最長, l_最長の終わり, l_続き) = (0, 0, 0);
            for (var l_環の位置 = 0; l_環の位置 < 2 * p_環.Length; l_環の位置++)
            {
                l_続き = l_Is不足[l_環の位置 % p_環.Length] ? l_続き + 1 : 0;
                (l_最長, l_最長の終わり) = l_続き > l_最長 ? (l_続き, l_環の位置) : (l_最長, l_最長の終わり);
            }

            return l_最長 == 0 ? null : (l_最長の終わり - ((Math.Min(l_最長, p_環.Length) - p_窓長) / 2)) % p_環.Length;

            int Get_本数(string p_輪, int p_開始, int p_上限)
            {
                var l_窓 = p_輪.AsSpan(p_開始, p_窓長);
                return l_窓.IndexOfAnyExcept(Consts.塩基文字) >= 0 ? p_上限 : p_リード索引.Get_出現数(l_窓, p_上限);
            }
        }

        #endregion
    }
}
