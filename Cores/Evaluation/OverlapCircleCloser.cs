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
                && Get_重なり(x.A_配列, Get_閉じる重なりの最長(p_リード長)) is var l_重なり and > 0
                && Is閉じ目のリードが足りる(x.A_配列, l_重なり, p_リード索引)
                && Is深い(x.A_配列, l_重なり, [.. p_配列群.Where(y => y != x).Select(y => y.A_配列)], p_リード索引)
                ? ($"{x.A_ID}_{Consts.環状の目印}", Util.Get_最小回転(x.A_配列[..^l_重なり]))
                : x)];
        }

        /// <summary>
        /// 環に閉じる重なりの最長の長さ (閉じ目の窓が、重なりの両側の C_重なりの外の長さ と一緒にリードに収まる長さ)
        /// </summary>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>重なりの最長 (bp)</returns>
        internal static int Get_閉じる重なりの最長(int p_リード長)
        {
            return p_リード長 - (2 * C_重なりの外の長さ);
        }

        /// <summary>
        /// 先頭と末尾がそのまま重なる長さを返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_最長">重なりの最長</param>
        /// <returns>最短長以上の重なりが無いか、閉じた環が短すぎれば 0</returns>
        internal static int Get_重なり(string p_配列, int p_最長)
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
        /// 末尾の先が先頭に続くか: 閉じ目の窓を読むリードが、配列の中ほどの窓の中央値の C_閉じ目の本数の比 倍以上 (1 本以上) あるか
        /// </summary>
        /// <param name="p_配列">両端が重なる配列</param>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <returns>閉じ目のリードが足りれば true</returns>
        internal static bool Is閉じ目のリードが足りる(string p_配列, int p_重なり, ReadMinimizerIndex p_リード索引)
        {
            var l_環 = p_配列[..^p_重なり];
            var l_窓長 = Math.Max(p_リード索引.A_最短の問い合わせ長, p_重なり + (2 * C_重なりの外の長さ));
            var l_外の長さ = (l_窓長 - p_重なり) / 2;
            var l_輪 = l_環 + l_環[..l_窓長];
            var l_本数群 = Enumerable.Range(0, C_見本の数).Select(x => Get_窓の本数(l_輪, (int)((long)x * l_環.Length / C_見本の数), l_窓長, p_リード索引)).Order().ToList();
            return Get_窓の本数(l_環[^l_外の長さ..] + l_環[..(l_窓長 - l_外の長さ)], 0, l_窓長, p_リード索引) >= Math.Max(1D, C_閉じ目の本数の比 * l_本数群[C_見本の数 / 2]);
        }

        /// <summary>
        /// 重なりを除いた配列が、ほかの配列より LinkedCircleOpener.C_開かない深さの比 倍以上深いか
        /// </summary>
        /// <param name="p_配列">両端が重なる配列</param>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <param name="p_ほかの配列群">ほかの配列</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <returns>十分に深ければ true</returns>
        internal static bool Is深い(string p_配列, int p_重なり, List<string> p_ほかの配列群, ReadMinimizerIndex p_リード索引)
        {
            return ErrorFragmentRemover.Get_中央の本数([p_配列[..^p_重なり]], p_リード索引) >= LinkedCircleOpener.C_開かない深さの比 * ErrorFragmentRemover.Get_中央の本数(p_ほかの配列群, p_リード索引);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 輪の配列の開始位置から窓長の窓を読むリードの本数 (窓に A・C・G・T 以外があれば 0)
        /// </summary>
        /// <param name="p_輪">1 周に窓長ぶんを足した配列</param>
        /// <param name="p_開始">窓の開始位置</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <param name="p_リード索引">生リードの索引</param>
        /// <returns>リードの本数 (C_数える上限 まで)</returns>
        private static int Get_窓の本数(string p_輪, int p_開始, int p_窓長, ReadMinimizerIndex p_リード索引)
        {
            var l_窓 = p_輪.AsSpan(p_開始, p_窓長);
            return l_窓.IndexOfAnyExcept(Consts.塩基文字) >= 0 ? 0 : p_リード索引.Get_出現数(l_窓, C_数える上限);
        }

        #endregion
    }
}
