using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列の端どうしが短く完全に一致して重なり、互いに相手がただ 1 つで、どちらの側にも重なりを越えて別の配列へ続くリードが無い組を、重なりを畳んで繋ぐ<br/>
    /// ライブラリの断片が越えない所で、左右のリードが重なるだけで跨ぐリードもペアも無い切れ目を繋ぐ。配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class EndOverlapJoiner
    {
        #region 定数

        /// <summary>
        /// 繋ぐ対象の配列の最短の長さ
        /// </summary>
        internal const int C_対象の最短長 = 500;

        /// <summary>
        /// 端どうしの重なりとみなす完全な一致の最短の長さ (端が多いときは Get_重なりの最短長 がこれより長くする)
        /// </summary>
        internal const int C_重なりの最短長 = 12;

        /// <summary>
        /// 重なりの長さごとに、偶然に合う端の組の見込みを、実際の組の数のこの割合以下に抑える
        /// </summary>
        private const double C_偶然に合う組の割合の上限 = 0.05D;

        /// <summary>
        /// 畳む重なりの最長の長さ。これより長い重なりは、重なりと両側をリードの中に含められず、続くリードを確かめられない
        /// </summary>
        internal const int C_畳む重なりの最長 = 100;

        /// <summary>
        /// 相手がただ 1 つかを見るときに探す重なりの最長の長さ
        /// </summary>
        private const int C_相手を探す重なりの最長 = 200;

        /// <summary>
        /// 重なりの外に置く錨の長さ (ReadMinimizerIndex の最短の問い合わせ長)
        /// </summary>
        private const int C_錨長 = ReadMinimizerIndex.C_最短の問い合わせ長;

        /// <summary>
        /// リードの続きを相手と比べる、重なりを越えた先の長さ
        /// </summary>
        internal const int C_越えて比べる長さ = 15;

        /// <summary>
        /// Get_前後群 に渡す、続きを見るリード数の上限
        /// </summary>
        private const int C_続きを見るリード数の上限 = 512;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 繋ぐ対象の端の数と塩基の割合から偶然に合う組の見込みを出し、長さごとの実際の組の数と比べて、端どうしの重なりとみなす一致の最短の長さを決める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>その長さの組のうち偶然に合うものの見込みが C_偶然に合う組の割合の上限 以下になる最短の長さ (C_重なりの最短長 以上)</returns>
        public static int Get_重なりの最短長(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            var l_数 = new long[Consts.塩基文字.Length];
            var l_端の数 = 0L;
            foreach (var (_, l_配列) in p_配列群.Where(static x => Is対象(x.A_ID, x.A_配列)))
            {
                l_端の数 += 2L;
                for (var l_塩基 = 0; l_塩基 < l_数.Length; l_塩基++)
                {
                    l_数[l_塩基] += l_配列.AsSpan().Count(Consts.塩基文字[l_塩基]);
                }
            }

            var l_計 = (double)l_数.Sum();
            if (l_計 == 0D)
            {
                return C_重なりの最短長;
            }

            var l_二乗の和 = l_数.Sum(x => x / l_計 * (x / l_計));
            var l_見込み = 0.5D * l_端の数 * l_端の数 * Math.Pow(l_二乗の和, C_重なりの最短長);
            if (l_見込み <= C_偶然に合う組の割合の上限)
            {
                return C_重なりの最短長;
            }

            var (l_頂点, l_片長) = Get_頂点と片長(p_配列群);
            var l_長さごとの組の数 = Get_互いにただ1つの組(Get_重なる相手(l_頂点, l_片長)).CountBy(static x => x.A_重なり).ToDictionary();
            return Get_偶然の少ない長さ(l_見込み, l_二乗の和, l_長さごとの組の数);
        }

        /// <summary>
        /// 互いにただ 1 つの相手と短く完全に重なる端どうしのうち、重なりを越えて別の配列へ続くリードが無い組を、重なりを畳んで鎖にして繋ぐ
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_候補数">互いにただ 1 つの相手と重なる端の組の数</param>
        /// <param name="p_長くて調べない数">候補のうち、重なりが C_畳む重なりの最長 より長いか、錨を置く片が足りず、続くリードを確かめなかった組の数</param>
        /// <param name="p_続くリードで除いた数">候補のうち、重なりを越えて別の配列へ続くリードがあったので繋がなかった組の数</param>
        /// <param name="p_繋いだ数">連結に使った辺の数</param>
        /// <param name="p_最短長">端どうしの重なりとみなす一致の最短の長さ</param>
        /// <returns>繋いだ後の配列の ID と配列 (鎖に入らなかった配列は元の順と ID のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, out int p_候補数, out int p_長くて調べない数, out int p_続くリードで除いた数, out int p_繋いだ数, int p_最短長 = C_重なりの最短長)
        {
            var (l_頂点, l_片長) = Get_頂点と片長(p_配列群);
            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            p_候補数 = 0;
            p_長くて調べない数 = 0;
            p_続くリードで除いた数 = 0;
            foreach (var (l_頂点の番号, l_x, l_重なり) in Get_互いにただ1つの組(Get_重なる相手(l_頂点, l_片長, p_最短長)))
            {
                p_候補数++;
                if (!Is続くリードを確かめられる(l_重なり, l_片長[l_頂点の番号], l_片長[l_x ^ 1]))
                {
                    p_長くて調べない数++;
                    continue;
                }

                if (Has重なりを越えて別へ続くリード(p_索引, l_頂点[l_頂点の番号], l_頂点[l_x], l_重なり))
                {
                    p_続くリードで除いた数++;
                    continue;
                }

                l_出る[l_頂点の番号] = (l_x, 0, "", l_重なり);
                l_出る[l_x ^ 1] = (l_頂点の番号 ^ 1, l_重なり, "", 0);
                l_入る[l_x] = l_頂点の番号;
                l_入る[l_頂点の番号 ^ 1] = l_x ^ 1;
            }

            return ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out p_繋いだ数);
        }

        /// <summary>
        /// u の末尾と x の先頭の重なりを越えて、別の配列へ続くリードがあるかを調べる<br/>
        /// u の重なりの手前の錨を含むリードの続き (重なり + C_越えて比べる長さ) が、重なりと x の続きに合わないもの、
        /// または x の重なりの後ろの錨を含むリードの手前 (同じ長さ) が、u の末尾に合わないものが 1 本でもあれば真。続きが足りないリードは数えない
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u">向き付きの配列 u (末尾が重なり)</param>
        /// <param name="p_x">向き付きの配列 x (先頭が重なり)</param>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <returns>別の配列へ続くリードがあれば true</returns>
        internal static bool Has重なりを越えて別へ続くリード(ReadMinimizerIndex p_索引, string p_u, string p_x, int p_重なり)
        {
            return Get_続くリードの数(p_索引, p_u, p_x, p_重なり).A_別へ続く数 > 0;
        }

        /// <summary>
        /// u の末尾と x の先頭の重なりを越えるリードを、x のとおりに続くものと別の配列へ続くものに分けて数える<br/>
        /// u の重なりの手前の錨を含むリードの続き (重なり + C_越えて比べる長さ) が重なりと x の続きに合うか、
        /// x の重なりの後ろの錨を含むリードの手前 (同じ長さ) が u の末尾に合うかを見る。続きが足りないリードは数えない
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u">向き付きの配列 u (末尾が重なり)</param>
        /// <param name="p_x">向き付きの配列 x (先頭が重なり)</param>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <returns>x のとおりに続くリードの本数と、別の配列へ続くリードの本数 (u 側と x 側の和)</returns>
        internal static (int A_続く数, int A_別へ続く数) Get_続くリードの数(ReadMinimizerIndex p_索引, string p_u, string p_x, int p_重なり)
        {
            var l_比べる長さ = p_重なり + C_越えて比べる長さ;
            var l_u側の期待 = string.Concat(p_u.AsSpan(p_u.Length - p_重なり), p_x.AsSpan(p_重なり, C_越えて比べる長さ));
            var l_x側の期待 = p_u[^l_比べる長さ..];
            var l_u側 = p_索引.Get_前後群(p_u.AsSpan(p_u.Length - p_重なり - C_錨長, C_錨長), l_比べる長さ, C_続きを見るリード数の上限);
            var l_x側 = p_索引.Get_前後群(p_x.AsSpan(p_重なり, C_錨長), l_比べる長さ, C_続きを見るリード数の上限);
            var l_u側の続く数 = l_u側.Count(x => x.A_続き.Length >= l_比べる長さ && x.A_続き.StartsWith(l_u側の期待, StringComparison.Ordinal));
            var l_u側の別へ続く数 = l_u側.Count(x => x.A_続き.Length >= l_比べる長さ && !x.A_続き.StartsWith(l_u側の期待, StringComparison.Ordinal));
            var l_x側の続く数 = l_x側.Count(x => x.A_前.Length >= l_比べる長さ && x.A_前.EndsWith(l_x側の期待, StringComparison.Ordinal));
            var l_x側の別へ続く数 = l_x側.Count(x => x.A_前.Length >= l_比べる長さ && !x.A_前.EndsWith(l_x側の期待, StringComparison.Ordinal));
            return (l_u側の続く数 + l_x側の続く数, l_u側の別へ続く数 + l_x側の別へ続く数);
        }

        /// <summary>
        /// 重なりと両側の錨がそれぞれの片に収まり、重なりを越えるリードを確かめられるか
        /// </summary>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <param name="p_u側の片長">u の右端の片の長さ</param>
        /// <param name="p_x側の片長">x の左端の片の長さ (x の逆相補の右端の片の長さ)</param>
        /// <returns>重なりが C_畳む重なりの最長 以下で、両側の片が重なりと錨を収めれば true</returns>
        internal static bool Is続くリードを確かめられる(int p_重なり, int p_u側の片長, int p_x側の片長)
        {
            return p_重なり <= C_畳む重なりの最長 && p_u側の片長 >= p_重なり + C_錨長 && p_x側の片長 >= p_重なり + C_錨長;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 端どうしを繋ぐ対象の配列か
        /// </summary>
        /// <param name="p_ID">配列の ID</param>
        /// <param name="p_配列">配列</param>
        /// <returns>C_対象の最短長 以上で、環でなければ true</returns>
        private static bool Is対象(string p_ID, string p_配列)
        {
            return p_配列.Length >= C_対象の最短長 && !Util.Is環状の名前(p_ID);
        }

        /// <summary>
        /// 配列ごとに 2 つの向きの頂点と、その右端の片の長さを求める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>向き付きの配列と、頂点ごとの右端の片の長さ (対象外は 0)</returns>
        private static (string[] A_頂点, int[] A_片長) Get_頂点と片長(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            var l_頂点 = new string[2 * p_配列群.Count];
            var l_片長 = new int[2 * p_配列群.Count];
            for (var l_配列 = 0; l_配列 < p_配列群.Count; l_配列++)
            {
                l_頂点[2 * l_配列] = p_配列群[l_配列].A_配列;
                l_頂点[(2 * l_配列) + 1] = Util.V_逆相補_曖昧塩基あり(p_配列群[l_配列].A_配列);
                var l_Is対象 = Is対象(p_配列群[l_配列].A_ID, p_配列群[l_配列].A_配列);
                l_片長[2 * l_配列] = l_Is対象 ? Get_右端の片長(l_頂点[2 * l_配列]) : 0;
                l_片長[(2 * l_配列) + 1] = l_Is対象 ? Get_右端の片長(l_頂点[(2 * l_配列) + 1]) : 0;
            }

            return (l_頂点, l_片長);
        }

        /// <summary>
        /// 重なる相手の表から、互いにただ 1 つの相手である端の組を、同じ組の裏返しを除いて返す
        /// </summary>
        /// <param name="p_相手">頂点ごとの、重なる相手と最長の重なりの表</param>
        /// <returns>頂点 u、頂点 x、重なりの長さ (u の番号の順)</returns>
        private static List<(int A_u, int A_x, int A_重なり)> Get_互いにただ1つの組(Dictionary<int, int>[] p_相手)
        {
            var l_元の数 = new int[p_相手.Length];
            foreach (var l_x in p_相手.SelectMany(static x => x.Keys))
            {
                l_元の数[l_x]++;
            }

            var l_組群 = new List<(int A_u, int A_x, int A_重なり)>();
            for (var l_u = 0; l_u < p_相手.Length; l_u++)
            {
                if (p_相手[l_u].Count != 1)
                {
                    continue;
                }

                var (l_x, l_重なり) = p_相手[l_u].First();
                if (l_元の数[l_x] == 1 && l_u < (l_x ^ 1))
                {
                    l_組群.Add((l_u, l_x, l_重なり));
                }
            }

            return l_組群;
        }

        /// <summary>
        /// ちょうどその長さで偶然に合う組の見込みが、実際の組の数の C_偶然に合う組の割合の上限 以下になる最短の一致の長さ
        /// </summary>
        /// <param name="p_見込み">端の組が無作為な配列のときに、C_重なりの最短長 以上で偶然に合う組の見込み</param>
        /// <param name="p_塩基の割合の二乗の和">2 つの塩基が偶然に同じになる確率</param>
        /// <param name="p_長さごとの組の数">ちょうどその長さで重なる、互いにただ 1 つの相手である組の数 (無い長さは 1 とみる)</param>
        /// <returns>C_重なりの最短長 以上、C_畳む重なりの最長 以下の長さ</returns>
        internal static int Get_偶然の少ない長さ(double p_見込み, double p_塩基の割合の二乗の和, IReadOnlyDictionary<int, int> p_長さごとの組の数)
        {
            var l_長さ = C_重なりの最短長;
            var l_見込み = p_見込み;
            while (l_見込み * (1D - p_塩基の割合の二乗の和) > C_偶然に合う組の割合の上限 * Math.Max(1, p_長さごとの組の数.GetValueOrDefault(l_長さ)) && l_長さ < C_畳む重なりの最長)
            {
                l_見込み *= p_塩基の割合の二乗の和;
                l_長さ++;
            }

            return l_長さ;
        }

        /// <summary>
        /// 向き付きの配列の右端の片 (最後のギャップ文字より後ろ) のうち、末尾から続く A・C・G・T だけの部分の長さを返す
        /// </summary>
        /// <param name="p_配列">向き付きの配列</param>
        /// <returns>末尾から続く A・C・G・T の長さ</returns>
        internal static int Get_右端の片長(string p_配列)
        {
            var l_位置 = p_配列.AsSpan().LastIndexOfAnyExcept(Consts.塩基文字);
            return p_配列.Length - l_位置 - 1;
        }

        /// <summary>
        /// 頂点 u ごとに、u の末尾と先頭が p_最短長 以上 C_相手を探す重なりの最長 以下で完全に一致する頂点 x (u と同じ配列は除く) と、その最長の重なりを求める<br/>
        /// 重なりは u の右端の片と x の左端の片 (x^1 の右端の片) の中に収まるものだけ
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_片長">頂点ごとの右端の片の長さ (対象外は 0)</param>
        /// <param name="p_最短長">重なりとみなす一致の最短の長さ (相手を探すときの鍵の長さ)</param>
        /// <returns>頂点ごとの、重なる相手と最長の重なりの表</returns>
        internal static Dictionary<int, int>[] Get_重なる相手(string[] p_頂点, int[] p_片長, int p_最短長 = C_重なりの最短長)
        {
            var l_先頭 = new Dictionary<string, List<int>>(StringComparer.Ordinal);
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                if (p_片長[l_頂点の番号 ^ 1] >= p_最短長)
                {
                    var l_鍵 = p_頂点[l_頂点の番号][..p_最短長];
                    if (!l_先頭.TryGetValue(l_鍵, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_先頭[l_鍵] = l_一覧;
                    }

                    l_一覧.Add(l_頂点の番号);
                }
            }

            var l_相手 = new Dictionary<int, int>[p_頂点.Length];
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                l_相手[l_頂点の番号] = [];
                var l_u = p_頂点[l_頂点の番号];
                for (var l_長さ = p_最短長; l_長さ <= Math.Min(C_相手を探す重なりの最長, p_片長[l_頂点の番号]); l_長さ++)
                {
                    if (!l_先頭.TryGetValue(l_u.Substring(l_u.Length - l_長さ, p_最短長), out var l_一覧))
                    {
                        continue;
                    }

                    foreach (var l_uの位置 in l_一覧)
                    {
                        if (l_uの位置 >> 1 != l_頂点の番号 >> 1 && p_片長[l_uの位置 ^ 1] >= l_長さ && string.CompareOrdinal(l_u, l_u.Length - l_長さ, p_頂点[l_uの位置], 0, l_長さ) == 0)
                        {
                            l_相手[l_頂点の番号][l_uの位置] = l_長さ;
                        }
                    }
                }
            }

            return l_相手;
        }

        #endregion
    }
}
