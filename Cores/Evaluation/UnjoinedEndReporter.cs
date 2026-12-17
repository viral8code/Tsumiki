using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Reporting;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 最終の配列で、端どうしが完全に重なるのに繋がなかった組と、相手が 2 つ以上ある端と、両端が重なるのに閉じなかった配列を、理由とリードの本数と深さと一緒に拾う (配列は変えない)<br/>
    /// 重なりの見つけ方は EndOverlapJoiner、環の判定は OverlapCircleCloser と同じ。配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class UnjoinedEndReporter
    {
        #region 定数

        /// <summary>
        /// 閉じなかった環の候補として探す、両端の重なりの最長 (bp)
        /// </summary>
        private const int C_環の重なりの最長 = 200;

        /// <summary>
        /// 配列の末尾を表す印
        /// </summary>
        private const string C_末尾 = "tail";

        /// <summary>
        /// 配列の先頭を表す印
        /// </summary>
        private const string C_先頭 = "head";

        /// <summary>
        /// 配列 ID と端の印の区切り
        /// </summary>
        private const char C_端の区切り = ':';

        /// <summary>
        /// 分かれる端とみなす、500 bp 以上の相手の最少の数
        /// </summary>
        private const int C_分かれる相手の最少数 = 2;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 繋がなかった端の組と、相手の分かれる端と、閉じなかった環の候補を拾う
        /// </summary>
        /// <param name="p_配列群">最終の配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>拾った組 (別の配列どうしの組と分かれる端を頂点の番号順に、続けて同じ配列の組を配列の順に)</returns>
        public static List<繋がなかった端> Get_繋がなかった端群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_リード長)
        {
            var l_配列数 = p_配列群.Count;
            var l_頂点 = new string[2 * l_配列数];
            var l_片長 = new int[2 * l_配列数];
            var l_Is長い = new bool[l_配列数];
            for (var l_配列の番号 = 0; l_配列の番号 < l_配列数; l_配列の番号++)
            {
                l_頂点[2 * l_配列の番号] = p_配列群[l_配列の番号].A_配列;
                l_頂点[(2 * l_配列の番号) + 1] = Util.V_逆相補_曖昧塩基あり(p_配列群[l_配列の番号].A_配列);
                var l_Is環状 = p_配列群[l_配列の番号].A_ID.Contains(Consts.環状の目印, StringComparison.OrdinalIgnoreCase);
                l_片長[2 * l_配列の番号] = l_Is環状 ? 0 : EndOverlapJoiner.Get_右端の片長(l_頂点[2 * l_配列の番号]);
                l_片長[(2 * l_配列の番号) + 1] = l_Is環状 ? 0 : EndOverlapJoiner.Get_右端の片長(l_頂点[(2 * l_配列の番号) + 1]);
                l_Is長い[l_配列の番号] = !l_Is環状 && p_配列群[l_配列の番号].A_配列.Length >= EndOverlapJoiner.C_対象の最短長;
            }

            var l_相手 = EndOverlapJoiner.Get_重なる相手(l_頂点, l_片長);
            var l_長い相手から入る数 = new int[l_頂点.Length];
            for (var l_頂点の番号 = 0; l_頂点の番号 < l_頂点.Length; l_頂点の番号++)
            {
                if (l_Is長い[l_頂点の番号 >> 1])
                {
                    foreach (var l_x in l_相手[l_頂点の番号].Keys.Where(x => l_Is長い[x >> 1]))
                    {
                        l_長い相手から入る数[l_x]++;
                    }
                }
            }

            var l_基準 = ErrorFragmentRemover.Get_中央の本数([.. Enumerable.Range(0, l_配列数).Where(x => l_Is長い[x]).Select(x => p_配列群[x].A_配列)], p_索引);
            var l_深さ = new Dictionary<int, double?>();
            var l_結果 = new List<繋がなかった端>();
            for (var l_頂点の番号 = 0; l_頂点の番号 < l_頂点.Length; l_頂点の番号++)
            {
                if (!l_Is長い[l_頂点の番号 >> 1])
                {
                    continue;
                }

                var l_長い相手群 = l_相手[l_頂点の番号].Where(x => l_Is長い[x.Key >> 1]).ToList();
                if (l_長い相手群.Count >= C_分かれる相手の最少数)
                {
                    l_結果.Add(new 繋がなかった端(繋がなかった端の種類.分かれる端, Get_末尾の名前(p_配列群, l_頂点の番号), null, null, 繋がなかった理由.相手が一意でない, null, null,
                        Get_深さ(p_配列群, l_頂点の番号 >> 1, p_索引, l_基準, l_深さ), null, Get_末尾に重なる端(p_配列群, l_相手, l_頂点の番号, null, p_索引, l_基準, l_深さ)));
                    continue;
                }

                if (l_長い相手群.Count == 0)
                {
                    continue;
                }

                var (l_x, l_重なり) = l_長い相手群[0];
                if (l_長い相手から入る数[l_x] != 1 || !Is先に書く向き(l_頂点の番号, l_x ^ 1))
                {
                    continue;
                }

                var l_Is確かめられる = EndOverlapJoiner.Is続くリードを確かめられる(l_重なり, l_片長[l_頂点の番号], l_片長[l_x ^ 1]);
                (int A_続く数, int A_別へ続く数)? l_数 = l_Is確かめられる ? EndOverlapJoiner.Get_続くリードの数(p_索引, l_頂点[l_頂点の番号], l_頂点[l_x], l_重なり) : null;
                var l_理由 = l_数 is not { } l_確かめた数 ? 繋がなかった理由.重なりが長い
                    : l_確かめた数.A_別へ続く数 > 0 ? 繋がなかった理由.別へ続くリード
                    : 繋がなかった理由.リードは合う;
                l_結果.Add(new 繋がなかった端(繋がなかった端の種類.別の配列, Get_末尾の名前(p_配列群, l_頂点の番号), Get_先頭の名前(p_配列群, l_x), l_重なり, l_理由, l_数?.A_続く数, l_数?.A_別へ続く数,
                    Get_深さ(p_配列群, l_頂点の番号 >> 1, p_索引, l_基準, l_深さ), Get_深さ(p_配列群, l_x >> 1, p_索引, l_基準, l_深さ),
                    Get_ほかの相手(p_配列群, l_相手, l_頂点の番号, l_x, p_索引, l_基準, l_深さ)));
            }

            var l_閉じる最長 = OverlapCircleCloser.Get_閉じる重なりの最長(p_リード長);
            for (var l_配列の番号 = 0; l_配列の番号 < l_配列数; l_配列の番号++)
            {
                var l_配列 = p_配列群[l_配列の番号].A_配列;
                var l_重なり = l_Is長い[l_配列の番号] ? OverlapCircleCloser.Get_重なり(l_配列, C_環の重なりの最長) : 0;
                if (l_重なり == 0)
                {
                    continue;
                }

                var l_理由 = l_重なり > l_閉じる最長 ? 繋がなかった理由.重なりが長い
                    : !OverlapCircleCloser.Is閉じ目のリードが足りる(l_配列, l_重なり, p_索引) ? 繋がなかった理由.閉じ目のリード不足
                    : !OverlapCircleCloser.Is深い(l_配列, l_重なり, [.. p_配列群.Where((_, y) => y != l_配列の番号).Select(y => y.A_配列)], p_索引) ? 繋がなかった理由.深さ不足
                    : 繋がなかった理由.リードは合う;
                (int A_続く数, int A_別へ続く数)? l_数 = EndOverlapJoiner.Is続くリードを確かめられる(l_重なり, l_片長[2 * l_配列の番号], l_片長[(2 * l_配列の番号) + 1]) ? EndOverlapJoiner.Get_続くリードの数(p_索引, l_配列, l_配列, l_重なり) : null;
                var l_深さa = Get_深さ(p_配列群, l_配列の番号, p_索引, l_基準, l_深さ);
                l_結果.Add(new 繋がなかった端(繋がなかった端の種類.同じ配列, Get_末尾の名前(p_配列群, 2 * l_配列の番号), Get_先頭の名前(p_配列群, 2 * l_配列の番号), l_重なり, l_理由, l_数?.A_続く数, l_数?.A_別へ続く数, l_深さa, l_深さa,
                    Get_ほかの相手(p_配列群, l_相手, 2 * l_配列の番号, 2 * l_配列の番号, p_索引, l_基準, l_深さ)));
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 同じ組の 2 つの書き方 (u の末尾 → x の先頭 と、x^1 の末尾 → u^1 の先頭) のうち、u から書くほうか<br/>
        /// a を順向きの頂点にできる書き方を先にし (a が配列の末尾になる)、どちらも同じなら番号の小さいほう
        /// </summary>
        /// <param name="p_u">末尾の側の頂点</param>
        /// <param name="p_もう一方">もう一方の書き方の末尾の側の頂点 (x^1)</param>
        /// <returns>u から書くなら true</returns>
        private static bool Is先に書く向き(int p_u, int p_もう一方)
        {
            return (p_u & 1) != (p_もう一方 & 1) ? (p_u & 1) == 0 : p_u < p_もう一方;
        }

        /// <summary>
        /// 頂点の末尾を、配列 ID と元の向きの端で表す (順向きの頂点の末尾は配列の末尾、逆相補の頂点の末尾は配列の先頭)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_頂点の番号">頂点の番号</param>
        /// <returns>例: SCAFFOLD4:tail</returns>
        private static string Get_末尾の名前(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, int p_頂点の番号)
        {
            return $"{p_配列群[p_頂点の番号 >> 1].A_ID}{C_端の区切り}{((p_頂点の番号 & 1) == 0 ? C_末尾 : C_先頭)}";
        }

        /// <summary>
        /// 頂点の先頭を、配列 ID と元の向きの端で表す (順向きの頂点の先頭は配列の先頭、逆相補の頂点の先頭は配列の末尾)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_頂点の番号">頂点の番号</param>
        /// <returns>例: SCAFFOLD5:head</returns>
        private static string Get_先頭の名前(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, int p_頂点の番号)
        {
            return $"{p_配列群[p_頂点の番号 >> 1].A_ID}{C_端の区切り}{((p_頂点の番号 & 1) == 0 ? C_先頭 : C_末尾)}";
        }

        /// <summary>
        /// 配列の深さの、全体に対する比 (配列の中ほどの窓のリードの本数の中央値 ÷ 500 bp 以上の全配列の同じ値)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_配列の番号">配列の番号</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_基準">500 bp 以上の全配列の、窓のリードの本数の中央値</param>
        /// <param name="p_済み">数え済みの比 (配列の番号ごと)</param>
        /// <returns>比 (基準が 0 なら null)</returns>
        private static double? Get_深さ(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, int p_配列の番号, ReadMinimizerIndex p_索引, int p_基準, Dictionary<int, double?> p_済み)
        {
            if (!p_済み.TryGetValue(p_配列の番号, out var l_比))
            {
                l_比 = p_基準 > 0 ? ErrorFragmentRemover.Get_中央の本数([p_配列群[p_配列の番号].A_配列], p_索引) / (double)p_基準 : null;
                p_済み[p_配列の番号] = l_比;
            }

            return l_比;
        }

        /// <summary>
        /// u の末尾か x の先頭に完全に重なる、ほかの配列の端 (500 bp 未満の片も含める)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_u">末尾の側の頂点</param>
        /// <param name="p_x">先頭の側の頂点</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_基準">深さの比の基準</param>
        /// <param name="p_済み">数え済みの深さの比</param>
        /// <returns>ほかの相手 (u の末尾の相手の先頭、x の先頭の相手の末尾の順)</returns>
        private static List<重なる相手> Get_ほかの相手(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Dictionary<int, int>[] p_相手, int p_u, int p_x, ReadMinimizerIndex p_索引, int p_基準, Dictionary<int, double?> p_済み)
        {
            var l_ほか = Get_末尾に重なる端(p_配列群, p_相手, p_u, p_x, p_索引, p_基準, p_済み);
            foreach (var l_y in p_相手[p_x ^ 1].Keys.Where(y => y != (p_u ^ 1)).Order())
            {
                l_ほか.Add(new 重なる相手(Get_末尾の名前(p_配列群, l_y ^ 1), Get_深さ(p_配列群, l_y >> 1, p_索引, p_基準, p_済み)));
            }

            return l_ほか;
        }

        /// <summary>
        /// u の末尾に完全に重なる配列の端を、先頭の名前で並べる (500 bp 未満の片も含める)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_u">末尾の側の頂点</param>
        /// <param name="p_除く">並べない頂点 (無ければ null)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_基準">深さの比の基準</param>
        /// <param name="p_済み">数え済みの深さの比</param>
        /// <returns>重なる端 (頂点の番号順)</returns>
        private static List<重なる相手> Get_末尾に重なる端(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Dictionary<int, int>[] p_相手, int p_u, int? p_除く, ReadMinimizerIndex p_索引, int p_基準, Dictionary<int, double?> p_済み)
        {
            var l_端群 = new List<重なる相手>();
            foreach (var l_y in p_相手[p_u].Keys.Where(y => y != p_除く).Order())
            {
                l_端群.Add(new 重なる相手(Get_先頭の名前(p_配列群, l_y), Get_深さ(p_配列群, l_y >> 1, p_索引, p_基準, p_済み)));
            }

            return l_端群;
        }

        #endregion
    }
}
