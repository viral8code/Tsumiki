using System.Text;

using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 最終配列の端と N の隣に接して終わる、G だけ・C だけの長い連なりのうち、連なりから手前へ読んだリードの無いものを外す
    /// </summary>
    internal static class EndHomopolymerTrimmer
    {
        #region 定数

        /// <summary>
        /// 外す連なりの長さの下限
        /// </summary>
        internal const int C_連なりの下限 = 20;

        /// <summary>
        /// 反対向きのリードを探す並びに含める、連なりの塩基の数
        /// </summary>
        internal const int C_確かめる連なりの長さ = 8;

        /// <summary>
        /// 反対向きのリードを探す並びに含める、連なりの手前の塩基の数
        /// </summary>
        internal const int C_確かめる手前の長さ = ReadMinimizerIndex.C_最短の問い合わせ長 - C_確かめる連なりの長さ;

        /// <summary>
        /// N の文字
        /// </summary>
        private const char C_N = 'N';

        /// <summary>
        /// 塩基 G
        /// </summary>
        private const char C_G = 'G';

        /// <summary>
        /// 塩基 C
        /// </summary>
        private const char C_C = 'C';

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の端と N の隣から、反対向きのリードで確かめられない G・C の連なりを外す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_長さ不明の番号">配列名ごとの、長さ不明のギャップの N の列の番号 (外しても番号は変わらない)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_残す長さ">外したあとの片に要る長さ (これより短くなる片は触らない)</param>
        /// <param name="p_統計">外した所の数と長さ</param>
        /// <returns>連なりを外した配列群</returns>
        public static List<(string A_ID, string A_配列)> Get_外した配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, IReadOnlyDictionary<string, HashSet<int>> p_長さ不明の番号, ReadMinimizerIndex p_リード索引, int p_残す長さ, out 端の連なりを外した統計 p_統計)
        {
            List<(string A_ID, string A_配列)> l_結果 = [];
            var l_所の数 = 0;
            var l_長さ = 0;
            foreach (var (l_ID, l_配列) in p_配列群)
            {
                _ = p_長さ不明の番号.TryGetValue(Util.Get_配列名(l_ID), out var l_番号群);
                l_結果.Add((l_ID, Get_外した配列(l_配列, l_番号群 ?? [], Util.Is環状の名前(l_ID), p_リード索引, p_残す長さ, out var l_外した長さ群)));
                l_所の数 += l_外した長さ群.Count;
                l_長さ += l_外した長さ群.Sum();
            }

            p_統計 = new 端の連なりを外した統計(l_所の数, l_長さ);
            return l_結果;
        }

        /// <summary>
        /// 1 本の配列の端と N の隣から、G・C の連なりを外す。長さの分かる N の隣では N に置き換えて、全体の長さを保つ
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ不明の番号">長さ不明のギャップの N の列の番号</param>
        /// <param name="p_Is環状">環状なら真 (配列の端は見ない)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_残す長さ">外したあとの片に要る長さ</param>
        /// <param name="p_外した長さ群">外した所ごとの長さ</param>
        /// <returns>連なりを外した配列</returns>
        internal static string Get_外した配列(string p_配列, IReadOnlySet<int> p_長さ不明の番号, bool p_Is環状, ReadMinimizerIndex p_リード索引, int p_残す長さ, out List<int> p_外した長さ群)
        {
            p_外した長さ群 = [];
            var l_出力 = new StringBuilder(p_配列.Length);
            var l_位置 = 0;
            var l_Nの列の番号 = 0;
            while (l_位置 < p_配列.Length)
            {
                var l_終わり = l_位置;
                var l_IsN = p_配列[l_位置] == C_N;
                while (l_終わり < p_配列.Length && (p_配列[l_終わり] == C_N) == l_IsN)
                {
                    l_終わり++;
                }

                if (l_IsN)
                {
                    _ = l_出力.Append(p_配列, l_位置, l_終わり - l_位置);
                    l_Nの列の番号++;
                    l_位置 = l_終わり;
                    continue;
                }

                var l_片 = p_配列.AsSpan(l_位置, l_終わり - l_位置);
                var l_Is先頭 = l_位置 == 0;
                var l_Is末尾 = l_終わり == p_配列.Length;
                var l_左 = l_Is先頭 && p_Is環状 ? 0 : Get_外す長さ(l_片, true, p_リード索引);
                var l_右 = l_Is末尾 && p_Is環状 ? 0 : Get_外す長さ(l_片, false, p_リード索引);
                if (l_片.Length - l_左 - l_右 < p_残す長さ)
                {
                    l_左 = 0;
                    l_右 = 0;
                }

                p_外した長さ群.AddRange(new[] { l_左, l_右, }.Where(static x => x > 0));
                _ = l_出力.Append(C_N, l_Is先頭 || p_長さ不明の番号.Contains(l_Nの列の番号 - 1) ? 0 : l_左);
                _ = l_出力.Append(l_片[l_左..(l_片.Length - l_右)]);
                _ = l_出力.Append(C_N, l_Is末尾 || p_長さ不明の番号.Contains(l_Nの列の番号) ? 0 : l_右);
                l_位置 = l_終わり;
            }

            return p_外した長さ群.Count == 0 ? p_配列 : l_出力.ToString();
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 片の端に接した連なりのうち、連なりから手前へ読んだリードで確かめられないものの長さを返す
        /// </summary>
        /// <param name="p_片">N を含まない片</param>
        /// <param name="p_Is左">左の端なら真、右の端なら偽</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <returns>外す長さ (外さなければ 0)</returns>
        private static int Get_外す長さ(ReadOnlySpan<char> p_片, bool p_Is左, ReadMinimizerIndex p_リード索引)
        {
            var l_長さ = Get_端の連なりの長さ(p_片, p_Is左);
            if (l_長さ == 0 || p_片.Length < l_長さ + C_確かめる手前の長さ)
            {
                return 0;
            }

            var l_始まり = p_Is左 ? l_長さ - C_確かめる連なりの長さ : p_片.Length - l_長さ - C_確かめる手前の長さ;
            var (l_同じ向き, l_反対向き) = p_リード索引.Get_向きごとの出現数(p_片.Slice(l_始まり, ReadMinimizerIndex.C_最短の問い合わせ長));
            return (p_Is左 ? l_同じ向き : l_反対向き) > 0 ? 0 : l_長さ;
        }

        /// <summary>
        /// 片の端に接した G だけ・C だけの連なりの長さを返す
        /// </summary>
        /// <param name="p_片">N を含まない片</param>
        /// <param name="p_Is左">左の端なら真、右の端なら偽</param>
        /// <returns>連なりの長さ (下限より短ければ 0)</returns>
        private static int Get_端の連なりの長さ(ReadOnlySpan<char> p_片, bool p_Is左)
        {
            var l_塩基 = p_Is左 ? p_片[0] : p_片[^1];
            if (l_塩基 is not (C_G or C_C))
            {
                return 0;
            }

            var l_違う位置 = p_Is左 ? p_片.IndexOfAnyExcept(l_塩基) : p_片.LastIndexOfAnyExcept(l_塩基);
            var l_長さ = l_違う位置 < 0 ? p_片.Length : p_Is左 ? l_違う位置 : p_片.Length - l_違う位置 - 1;
            return l_長さ >= C_連なりの下限 ? l_長さ : 0;
        }

        #endregion
    }
}
