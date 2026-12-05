using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 両端が重なり、末尾の先が先頭に続く深い線状の配列を、環に閉じる
    /// </summary>
    internal static class OverlapCircleCloser
    {
        #region 定数

        /// <summary>
        /// 閉じるのに要る重なりの最短長 (bp)
        /// </summary>
        private const int C_重なりの最短長 = 31;

        /// <summary>
        /// 閉じ目の窓を、重なりの両側に広げる長さ (bp)
        /// </summary>
        private const int C_重なりの外の長さ = 10;

        /// <summary>
        /// 閉じるのに要る、閉じ目の窓のリードの本数の、配列の中ほどの中央値に対する比
        /// </summary>
        private const double C_閉じ目の本数の比 = 0.5D;

        /// <summary>
        /// 配列の中ほどの中央値を決めるのに見る窓の数
        /// </summary>
        private const int C_見本の数 = 101;

        /// <summary>
        /// リードの本数を数える上限
        /// </summary>
        private const int C_数える上限 = 10_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 両端が重なる深い線状の配列を環に閉じた配列群を返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>配列群 (並びは同じ。閉じた配列は、重なりの片方を除き、ID に環状の目印を付ける)</returns>
        public static List<(string A_ID, string A_配列)> Get_閉じた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_リード索引, int p_リード長)
        {
            return [.. p_配列群.Select(x => !x.A_ID.Contains(Consts.環状の目印, StringComparison.Ordinal)
                && Get_重なり(x.A_配列, p_リード長 - (2 * C_重なりの外の長さ)) is var l_重なり and > 0
                && Is環(x.A_配列, l_重なり, [.. p_配列群.Where(y => y != x).Select(y => y.A_配列)], p_リード索引)
                ? ($"{x.A_ID}_{Consts.環状の目印}", Util.Get_最小回転(x.A_配列[..^l_重なり]))
                : x)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 先頭と末尾がそのまま重なる長さを返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_最長">重なりの最長</param>
        /// <returns>最短長以上の重なりが無いか、閉じた環が短すぎれば 0</returns>
        private static int Get_重なり(string p_配列, int p_最長)
        {
            for (var l_長さ = Math.Min(p_最長, p_配列.Length - Consts.環状として数える最小長); l_長さ >= C_重なりの最短長; l_長さ--)
            {
                if (p_配列.AsSpan(0, l_長さ).SequenceEqual(p_配列.AsSpan(p_配列.Length - l_長さ)) && p_配列.AsSpan(0, l_長さ).IndexOfAnyExcept(Consts.塩基文字) < 0)
                {
                    return l_長さ;
                }
            }

            return 0;
        }

        /// <summary>
        /// 末尾の先が先頭に続き、ほかの配列よりずっと深いか
        /// </summary>
        /// <param name="p_配列">両端が重なる配列</param>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <param name="p_ほかの配列群">ほかの配列</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <returns></returns>
        private static bool Is環(string p_配列, int p_重なり, List<string> p_ほかの配列群, ReadMinimizerIndex p_リード索引)
        {
            var l_環 = p_配列[..^p_重なり];
            var l_窓長 = Math.Max(p_リード索引.A_最短の問い合わせ長, p_重なり + (2 * C_重なりの外の長さ));
            var l_外の長さ = (l_窓長 - p_重なり) / 2;
            var l_輪 = l_環 + l_環[..l_窓長];
            var l_本数群 = Enumerable.Range(0, C_見本の数).Select(x => Get_本数(l_輪, (int)((long)x * l_環.Length / C_見本の数))).Order().ToList();
            return Get_本数(l_環[^l_外の長さ..] + l_環[..(l_窓長 - l_外の長さ)], 0) >= Math.Max(1D, C_閉じ目の本数の比 * l_本数群[C_見本の数 / 2])
                && ErrorFragmentRemover.Get_中央の本数([l_環], p_リード索引) >= LinkedCircleOpener.C_開かない深さの比 * ErrorFragmentRemover.Get_中央の本数(p_ほかの配列群, p_リード索引);

            int Get_本数(string p_輪, int p_開始)
            {
                var l_窓 = p_輪.AsSpan(p_開始, l_窓長);
                return l_窓.IndexOfAnyExcept(Consts.塩基文字) >= 0 ? 0 : p_リード索引.Get_出現数(l_窓, C_数える上限);
            }
        }

        #endregion
    }
}
