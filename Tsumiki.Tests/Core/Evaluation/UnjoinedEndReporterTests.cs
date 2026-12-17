using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Cores.Output;
using Tsumiki.Models.Reporting;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 端どうしが重なるのに繋がなかった組と、閉じなかった環の候補を拾う処理 (UnjoinedEndReporter) の検証
    /// </summary>
    public class UnjoinedEndReporterTests
    {
        #region 定数

        /// <summary>
        /// 模擬ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 6000;

        /// <summary>
        /// x の始まり (ゲノムでの位置)
        /// </summary>
        private const int C_x開始 = 3000;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 4417;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードを切り出す刻み
        /// </summary>
        private const int C_刻み = 5;

        /// <summary>
        /// 既定の重なりの長さ (錨 41 bp と重なりを越える 15 bp がリードに収まる長さ)
        /// </summary>
        private const int C_重なり = 50;

        /// <summary>
        /// 確かめられない長い重なり (EndOverlapJoiner.C_畳む重なりの最長 を超える)
        /// </summary>
        private const int C_長い重なり = 150;

        /// <summary>
        /// 重なりを越えるリードの、u の端より手前の長さ
        /// </summary>
        private const int C_越えるリードの手前 = 100;

        /// <summary>
        /// 重なりを越えるリードの、u の端より先の長さ
        /// </summary>
        private const int C_越えるリードの先 = 40;

        /// <summary>
        /// 重なりを越えるリードを足す数
        /// </summary>
        private const int C_越えるリードの数 = 3;

        /// <summary>
        /// 先頭だけ x と同じ別の配列 y の長さ
        /// </summary>
        private const int C_y長 = 1000;

        /// <summary>
        /// 末尾だけ u と同じ別の配列 w の長さ
        /// </summary>
        private const int C_w長 = 1000;

        /// <summary>
        /// 先頭だけ x と同じ短い片の長さ
        /// </summary>
        private const int C_短い片の長さ = 200;

        /// <summary>
        /// 環の候補の本体の長さ
        /// </summary>
        private const int C_環の長さ = 2000;

        /// <summary>
        /// 環の候補の両端の重なり
        /// </summary>
        private const int C_環の重なり = 60;

        #endregion

        #region テスト

        /// <summary>
        /// 繋ぐ形のリード: u の末尾と x の先頭が 50 bp 重なり、重なりを越えて x のとおりに続くリードだけなら、理由は reads_agree で、続く本数は足したリードの数
        /// </summary>
        [Fact]
        public void 繋ぐ形のリード_重なりを越えてxのとおりに続くリードを数える()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_越える = Enumerable.Range(0, C_越えるリードの数).Select(x => l_G[(l_u末尾 - C_越えるリードの手前 + (3 * x))..(l_u末尾 + C_越えるリードの先)]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [.. V_越えないリード群(l_G, C_x開始, l_u末尾), .. l_越える]);

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..])], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(繋がなかった端の種類.別の配列, l_組.A_種類);
            Assert.Equal("u:tail", l_組.A_端a);
            Assert.Equal("x:head", l_組.A_端b);
            Assert.Equal(C_重なり, l_組.A_重なり);
            Assert.Equal(繋がなかった理由.リードは合う, l_組.A_理由);
            Assert.Equal(C_越えるリードの数, l_組.A_続く数);
            Assert.Equal(0, l_組.A_別へ続く数);
            Assert.Empty(l_組.A_ほかの相手);
        }

        /// <summary>
        /// 別へ続くリード: 重なりを越えて別の配列へ続くリードを 3 本足すと、理由は reads_continue_elsewhere で、別へ続く本数は 3
        /// </summary>
        [Fact]
        public void 別へ続くリード_重なりを越えて別へ続くリードを数える()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_別 = V_生成(C_越えるリードの先, C_種 + 1);
            var l_別へ = Enumerable.Range(0, C_越えるリードの数).Select(x => l_G[(l_u末尾 - C_越えるリードの手前 + (3 * x))..l_u末尾] + l_別);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [.. V_越えないリード群(l_G, C_x開始, l_u末尾), .. l_別へ]);

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..])], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(繋がなかった理由.別へ続くリード, l_組.A_理由);
            Assert.Equal(0, l_組.A_続く数);
            Assert.Equal(C_越えるリードの数, l_組.A_別へ続く数);
        }

        /// <summary>
        /// 長い重なり: 150 bp の重なりはリードで確かめず、理由は overlap_too_long で、本数は無い
        /// </summary>
        [Fact]
        public void 長い重なり_確かめずに理由を書く()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_長い重なり;
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..])], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(C_長い重なり, l_組.A_重なり);
            Assert.Equal(繋がなかった理由.重なりが長い, l_組.A_理由);
            Assert.Null(l_組.A_続く数);
            Assert.Null(l_組.A_別へ続く数);
        }

        /// <summary>
        /// 向き: x を逆相補で渡すと、u の末尾の相手は x の末尾と書く
        /// </summary>
        [Fact]
        public void 向き_逆相補の相手は末尾と書く()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", Util.V_逆相補_曖昧塩基あり(l_G[C_x開始..]))], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal("u:tail", l_組.A_端a);
            Assert.Equal("x:tail", l_組.A_端b);
        }

        /// <summary>
        /// 向き: x を先に並べても、順向きで書ける組は u の末尾 → x の先頭 と書く
        /// </summary>
        [Fact]
        public void 向き_順向きで書ける組は順向きで書く()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("x", l_G[C_x開始..]), ("u", l_G[..l_u末尾])], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal("u:tail", l_組.A_端a);
            Assert.Equal("x:head", l_組.A_端b);
        }

        /// <summary>
        /// 分かれる端 (末尾): x と同じ先頭を持つ 1000 bp の y があると、u の末尾には長い相手が 2 つあり、u の末尾の end_branch を 1 行だけ書いて、相手に x と y の先頭を入れる
        /// </summary>
        [Fact]
        public void 分かれる端_末尾に長い相手が2つあれば1行にまとめる()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_y = l_G.Substring(C_x開始, C_重なり) + V_生成(C_y長 - C_重なり, C_種 + 2);
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..]), ("y", l_y)], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(繋がなかった端の種類.分かれる端, l_組.A_種類);
            Assert.Equal("u:tail", l_組.A_端a);
            Assert.Null(l_組.A_端b);
            Assert.Null(l_組.A_重なり);
            Assert.Equal(繋がなかった理由.相手が一意でない, l_組.A_理由);
            Assert.Null(l_組.A_深さb);
            Assert.Equal(["x:head", "y:head"], l_組.A_ほかの相手.Select(x => x.A_端));
        }

        /// <summary>
        /// 分かれる端 (先頭): u と同じ末尾を持つ 1000 bp の w があると、x の先頭に長い相手が 2 つ入り、x の先頭の end_branch を 1 行だけ書いて、相手に u と w の末尾を入れる
        /// </summary>
        [Fact]
        public void 分かれる端_先頭に長い相手が2つ入れば1行にまとめる()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_w = V_生成(C_w長 - C_重なり, C_種 + 5) + l_G.Substring(C_x開始, C_重なり);
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..]), ("w", l_w)], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(繋がなかった端の種類.分かれる端, l_組.A_種類);
            Assert.Equal("x:head", l_組.A_端a);
            Assert.Equal(["u:tail", "w:tail"], l_組.A_ほかの相手.Select(x => x.A_端));
        }

        /// <summary>
        /// 短い片: x と同じ先頭を持つ 200 bp の片は、組にはせず (500 bp 未満)、相手が一意かにも数えず、ほかの相手に入れる
        /// </summary>
        [Fact]
        public void 短い片_組にせずほかの相手に入れる()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_片 = l_G.Substring(C_x開始, C_重なり) + V_生成(C_短い片の長さ - C_重なり, C_種 + 3);
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, l_u末尾));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..]), ("s", l_片)], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal("x:head", l_組.A_端b);
            Assert.Equal(繋がなかった理由.リードは合う, l_組.A_理由);
            Assert.Equal(["s:head"], l_組.A_ほかの相手.Select(x => x.A_端));
        }

        /// <summary>
        /// 環の候補: 両端が 60 bp 重なる 1 本の配列で、閉じ目を跨ぐリードが無ければ、self_overlap の組を circle_closure_reads で書く
        /// </summary>
        [Fact]
        public void 環の候補_閉じ目を跨ぐリードが無ければ理由に書く()
        {
            var l_本体 = V_生成(C_環の長さ, C_種 + 4);
            var l_配列 = l_本体 + l_本体[..C_環の重なり];
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_配列, l_配列.Length, l_配列.Length));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([("c", l_配列)], l_索引, C_リード長);

            var l_組 = Assert.Single(l_結果);
            Assert.Equal(繋がなかった端の種類.同じ配列, l_組.A_種類);
            Assert.Equal("c:tail", l_組.A_端a);
            Assert.Equal("c:head", l_組.A_端b);
            Assert.Equal(C_環の重なり, l_組.A_重なり);
            Assert.Equal(繋がなかった理由.閉じ目のリード不足, l_組.A_理由);
        }

        /// <summary>
        /// 環状の目印: 環状の目印の付いた配列は、組にも環の候補にも入れない
        /// </summary>
        [Fact]
        public void 環状の目印_閉じた環は拾わない()
        {
            var l_本体 = V_生成(C_環の長さ, C_種 + 4);
            var l_配列 = l_本体 + l_本体[..C_環の重なり];
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_配列, l_配列.Length, l_配列.Length));

            var l_結果 = UnjoinedEndReporter.Get_繋がなかった端群([($"c_{Consts.環状の目印}", l_配列)], l_索引, C_リード長);

            Assert.Empty(l_結果);
        }

        /// <summary>
        /// 書き出し: 見出しの列と、値の無い欄を - で、ほかの相手を 端(深さ) の ; 区切りで書く (分かれる端の行は、端 b と重なりも -)
        /// </summary>
        [Fact]
        public void 書き出し_見出しと値の無い欄とほかの相手()
        {
            var l_パス = Path.GetTempFileName();
            try
            {
                ReportWriter.V_書き出し_繋がなかった端(l_パス, [
                    new 繋がなかった端(繋がなかった端の種類.別の配列, "a:tail", "b:head", 130, 繋がなかった理由.重なりが長い, null, null, 1D, 4.25D, [new 重なる相手("c:head", 3.5D), new 重なる相手("d:tail", null)]),
                    new 繋がなかった端(繋がなかった端の種類.分かれる端, "e:tail", null, null, 繋がなかった理由.相手が一意でない, null, null, 2D, null, [new 重なる相手("f:head", 1D), new 重なる相手("g:head", 1D)]),
                ]);

                var l_行群 = File.ReadAllLines(l_パス);
                Assert.Equal("kind\tend_a\tend_b\toverlap_bp\treason\treads_join\treads_elsewhere\tdepth_a\tdepth_b\tother_partners", l_行群[0]);
                Assert.Equal("end_pair\ta:tail\tb:head\t130\toverlap_too_long\t-\t-\t1\t4.25\tc:head(3.5);d:tail(-)", l_行群[1]);
                Assert.Equal("end_branch\te:tail\t-\t-\tnot_mutual\t-\t-\t2\t-\tf:head(1);g:head(1)", l_行群[2]);
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        #endregion

        #region 補助

        /// <summary>
        /// A・C・G・T の乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)])]);
        }

        /// <summary>
        /// 重なりを越えないリードを刻みごとに切り出す: 左のリードは u の終わりまで、右のリードは x の始まりから。奇数番目は逆相補で入れる
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_x開始">x の始まり</param>
        /// <param name="p_u終わり">u の終わり (重なりの終わり)</param>
        /// <returns>リード</returns>
        private static List<string> V_越えないリード群(string p_ゲノム, int p_x開始, int p_u終わり)
        {
            var l_リード群 = new List<string>();
            for (var l_ゲノムの位置 = 0; l_ゲノムの位置 + C_リード長 <= p_ゲノム.Length; l_ゲノムの位置 += C_刻み)
            {
                if (l_ゲノムの位置 + C_リード長 <= p_u終わり || l_ゲノムの位置 >= p_x開始)
                {
                    var l_リード = p_ゲノム.Substring(l_ゲノムの位置, C_リード長);
                    l_リード群.Add(l_リード群.Count % 2 == 0 ? l_リード : Util.V_逆相補_曖昧塩基あり(l_リード));
                }
            }

            return l_リード群;
        }

        #endregion
    }
}
