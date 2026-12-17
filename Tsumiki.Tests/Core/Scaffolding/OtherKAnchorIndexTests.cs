using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// ほかの k の連結配列の錨の位置の表 (OtherKAnchorIndex) の検証<br/>
    /// どのケースも、連結配列を頭から探す文字列の版 (OtherKGapFiller.V_集める_錨の間、string.IndexOf) と結果が同じことを確かめる
    /// </summary>
    public class OtherKAnchorIndexTests
    {
        #region 定数

        /// <summary>
        /// 錨の長さ
        /// </summary>
        private const int C_錨長 = 31;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 3131;

        /// <summary>
        /// ほかの k の contig を連結するときの区切りの文字
        /// </summary>
        private const char C_区切り = '#';

        /// <summary>
        /// 場面 区切り
        /// </summary>
        private const string C_場面_区切り = "区切り";

        /// <summary>
        /// 場面 N
        /// </summary>
        private const string C_場面_N = "N";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 錨の間: 左の錨と右の錨の間がちょうど 2,000 bp (OtherKGapFiller.C_埋める長さの上限) なら集め、2,001 bp なら集めない
        /// </summary>
        /// <param name="p_間の長さ">錨の間の長さ</param>
        /// <param name="p_Is集める">集めるはずか</param>
        [Theory]
        [InlineData(2000, true)]
        [InlineData(2001, false)]
        public void 錨の間_上限ちょうどなら集め1つ超えると集めない(int p_間の長さ, bool p_Is集める)
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_間 = V_生成_配列(p_間の長さ, C_種 + 2);
            List<string> l_ほかのk群 = [l_左 + l_間 + l_右];

            List<string> l_期待 = p_Is集める ? [l_間] : [];

            var l_集めた = V_確かめる_文字列版と同じ(l_ほかのk群, [l_左, l_右], l_左, l_右, false);

            Assert.Equal(l_期待, l_集めた);
        }

        /// <summary>
        /// 錨の間: 右の錨が左の錨のあとに 2 回出るときは、近い方までを集める
        /// </summary>
        [Fact]
        public void 錨の間_右の錨が2回出るとき近い方を使う()
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_間 = V_生成_配列(100, C_種 + 2);
            List<string> l_ほかのk群 = [l_左 + l_間 + l_右 + V_生成_配列(50, C_種 + 3) + l_右];

            var l_集めた = V_確かめる_文字列版と同じ(l_ほかのk群, [l_左, l_右], l_左, l_右, false);

            Assert.Equal([l_間], l_集めた);
        }

        /// <summary>
        /// 錨の間: 左の錨 (A が 31 個) が A 35 個の中に重なって 5 回出るときは、5 つの位置から A を 4〜0 個前に付けた間を集める
        /// </summary>
        [Fact]
        public void 錨の間_左の錨が重なって出るときも全部の位置から集める()
        {
            var l_左 = new string(Consts.塩基コード.A, C_錨長);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_間 = Consts.塩基コード.C + V_生成_配列(99, C_種 + 2);
            List<string> l_ほかのk群 = [new string(Consts.塩基コード.A, 35) + l_間 + l_右];

            var l_集めた = V_確かめる_文字列版と同じ(l_ほかのk群, [l_左, l_右], l_左, l_右, false);

            Assert.Equal([.. Enumerable.Range(0, 5).Select(i => new string(Consts.塩基コード.A, 4 - i) + l_間)], l_集めた);
        }

        /// <summary>
        /// 錨の間: ほかの k に逆相補の向きで出るときは、逆相補の錨で探して、間を逆相補に戻して集める。錨は逆相補の向きでだけあるとみなす
        /// </summary>
        [Fact]
        public void 錨の間_逆相補の向きで出るときは間を逆相補にして集める()
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_間 = V_生成_配列(100, C_種 + 2);
            List<string> l_ほかのk群 = [Util.V_逆相補(l_左 + l_間 + l_右)];

            var l_集めた = V_確かめる_文字列版と同じ(l_ほかのk群, [l_左, l_右], Util.V_逆相補(l_右), Util.V_逆相補(l_左), true);
            var l_表 = new OtherKAnchorIndex(l_ほかのk群, [l_左, l_右]);

            Assert.Equal([l_間], l_集めた);
            Assert.Empty(l_表.Get_位置群(l_左));
            Assert.True(l_表.Isある(l_左));
        }

        /// <summary>
        /// 錨の間: 間に contig の区切りか N があれば集めない
        /// </summary>
        /// <param name="p_場面">場面</param>
        [Theory]
        [InlineData(C_場面_区切り)]
        [InlineData(C_場面_N)]
        public void 錨の間_区切りかNを挟めば集めない(string p_場面)
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_前 = V_生成_配列(60, C_種 + 2);
            var l_後 = V_生成_配列(60, C_種 + 3);
            List<string> l_ほかのk群 = p_場面 == C_場面_区切り ? [l_左 + l_前, l_後 + l_右] : [l_左 + l_前 + Consts.塩基コード.N + l_後 + l_右];

            var l_集めた = V_確かめる_文字列版と同じ(l_ほかのk群, [l_左, l_右], l_左, l_右, false);

            Assert.Empty(l_集めた);
        }

        /// <summary>
        /// 位置群: 表に載せてほかの k に出てこない 31-mer は空を返し、Isある は偽
        /// </summary>
        [Fact]
        public void 位置群_表に載せて出てこない31merは空を返す()
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_無い錨 = V_生成_配列(C_錨長, C_種 + 4);
            var l_表 = new OtherKAnchorIndex([l_左 + V_生成_配列(100, C_種 + 2) + l_右], [l_左, l_右, l_無い錨]);

            Assert.Empty(l_表.Get_位置群(l_無い錨));
            Assert.False(l_表.Isある(l_無い錨));
            Assert.True(l_表.Isある(l_右));
        }

        /// <summary>
        /// 位置群: 表に載せていない文字列 (窓の外の 31-mer、小文字を含む 31-mer、20 bp と 32 bp) は、連結配列を頭から探した位置と同じ。<br/>
        /// 右の錨を表に載せていなくても、錨の間は文字列版と同じに集まる
        /// </summary>
        [Fact]
        public void 位置群_表に載せていない文字列は文字列の探し方と同じ()
        {
            var l_左 = V_生成_配列(C_錨長, C_種);
            var l_右 = V_生成_配列(C_錨長, C_種 + 1);
            var l_間 = V_生成_配列(100, C_種 + 2);
            var l_小文字 = V_生成_配列(40, C_種 + 5).ToLowerInvariant();
            List<string> l_ほかのk群 = [l_左 + l_間 + l_右 + l_小文字 + l_右];
            var l_連結 = string.Join(C_区切り, l_ほかのk群);
            var l_表 = new OtherKAnchorIndex(l_ほかのk群, [l_左]);

            foreach (var l_文字列 in new[] { l_右, l_小文字[..C_錨長], l_連結.Substring(10, 20), l_連結.Substring(10, C_錨長 + 1) })
            {
                Assert.Equal(Get_探した位置群(l_連結, l_文字列), l_表.Get_位置群(l_文字列));
            }

            Assert.Equal([l_間], V_確かめる_文字列版と同じ(l_ほかのk群, [l_左], l_左, l_右, false));
        }

        /// <summary>
        /// 位置群: 小文字・N・区切り・重なって出る写しを含む連結配列で、連結配列のどの 31 文字 (A・C・G・T だけならその逆相補も) も、表の位置が連結配列を頭から探した位置と同じ
        /// </summary>
        [Fact]
        public void 位置群_小文字やNを含む連結配列でも探した位置と同じ()
        {
            var l_1本目 = V_生成_配列(300, C_種 + 6);
            l_1本目 = l_1本目[..100] + l_1本目[100..130].ToLowerInvariant() + l_1本目[130..];
            var l_2本目 = V_生成_配列(200, C_種 + 7);
            l_2本目 = l_2本目[..50] + Consts.塩基コード.N + l_2本目[51..];
            List<string> l_ほかのk群 = [l_1本目, l_2本目, l_1本目[..120], new string(Consts.塩基コード.A, 60), Util.V_逆相補(l_2本目[60..160])];
            var l_連結 = string.Join(C_区切り, l_ほかのk群);
            var l_表 = new OtherKAnchorIndex(l_ほかのk群, l_ほかのk群);

            for (var l_連結の位置 = 0; l_連結の位置 + C_錨長 <= l_連結.Length; l_連結の位置++)
            {
                var l_文字列 = l_連結.Substring(l_連結の位置, C_錨長);
                Assert.Equal(Get_探した位置群(l_連結, l_文字列), l_表.Get_位置群(l_文字列));
                if (l_文字列.AsSpan().IndexOfAnyExcept(Consts.塩基文字) < 0)
                {
                    Assert.Equal(Get_探した位置群(l_連結, Util.V_逆相補(l_文字列)), l_表.Get_位置群(Util.V_逆相補(l_文字列)));
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表の版と文字列の版 (OtherKGapFiller.V_集める_錨の間) で錨の間を集め、同じ候補が同じ順に集まることを確かめて返す
        /// </summary>
        /// <param name="p_ほかのk群">ほかの k の contig</param>
        /// <param name="p_窓群">表に載せる窓</param>
        /// <param name="p_左">左の錨</param>
        /// <param name="p_右">右の錨</param>
        /// <param name="p_Is逆相補">逆相補の向きで探したか</param>
        /// <returns>表の版で集めた候補 (集めた順)</returns>
        private static List<string> V_確かめる_文字列版と同じ(List<string> p_ほかのk群, List<string> p_窓群, string p_左, string p_右, bool p_Is逆相補)
        {
            HashSet<string> l_文字列版 = new(StringComparer.Ordinal);
            OtherKGapFiller.V_集める_錨の間(string.Join(C_区切り, p_ほかのk群), p_左, p_右, p_Is逆相補, l_文字列版);
            HashSet<string> l_表の版 = new(StringComparer.Ordinal);
            new OtherKAnchorIndex(p_ほかのk群, p_窓群).V_集める_錨の間(p_左, p_右, p_Is逆相補, l_表の版);

            List<string> l_表の版の順 = [.. l_表の版];
            Assert.Equal([.. l_文字列版], l_表の版の順);
            return l_表の版の順;
        }

        /// <summary>
        /// 連結配列を頭から探した、文字列の出る位置 (重なって出る位置も含む)
        /// </summary>
        /// <param name="p_連結">連結配列</param>
        /// <param name="p_文字列">探す文字列</param>
        /// <returns>出る位置 (昇順)</returns>
        private static List<int> Get_探した位置群(string p_連結, string p_文字列)
        {
            List<int> l_位置群 = [];
            for (var l_位置 = p_連結.IndexOf(p_文字列, StringComparison.Ordinal); l_位置 >= 0; l_位置 = p_連結.IndexOf(p_文字列, l_位置 + 1, StringComparison.Ordinal))
            {
                l_位置群.Add(l_位置);
            }

            return l_位置群;
        }

        /// <summary>
        /// 乱数の種を固定した配列 (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成_配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion
    }
}
