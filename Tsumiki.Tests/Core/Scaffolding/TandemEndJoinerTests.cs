using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 縦列反復で切れた両端を長さ不明のギャップで繋ぐ処理 (TandemEndJoiner) の検証<br/>
    /// 乱数の配列 L・R (各 1,500 bp) の間に単位 U (200 bp) を 4 回並べた G を、150 bp のリードで 3 bp おきに覆う (91-mer は 20 本ほど)
    /// </summary>
    public class TandemEndJoinerTests
    {
        #region 定数

        /// <summary>
        /// 反復の両側の配列の長さ
        /// </summary>
        private const int C_脇の長さ = 1500;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードをずらす幅
        /// </summary>
        private const int C_リードのずれ = 3;

        #endregion

        #region フィールド

        /// <summary>
        /// 左の配列、右の配列、反復の単位、長さ不明のギャップ
        /// </summary>
        private static readonly string _左 = V_生成(C_脇の長さ, 1), _右 = V_生成(C_脇の長さ, 2), _単位 = V_生成(200, 3), _印 = new('N', 100);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 縦列反復の手前で切れた 2 本を、両側を削らずに N 100 個で繋ぐ。片方が逆向きでも同じ
        /// </summary>
        /// <param name="p_Is右が逆向き">右の配列を逆相補で渡すか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 繋いだ配列群_縦列反復の両端を長さ不明で繋ぐ(bool p_Is右が逆向き)
        {
            var l_G = _左 + _単位 + _単位 + _単位 + _単位 + _右;

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", p_Is右が逆向き ? Util.V_逆相補(_右) : _右)], Get_索引(l_G), C_リード長, 1, out var l_統計);

            Assert.Equal(_左 + _印 + _右, Assert.Single(l_結果).A_配列);
            Assert.Equal((4, 1, 1, 0, 0), (l_統計.A_対象の端数, l_統計.A_候補の組数, l_統計.A_繋いだ組数, l_統計.A_輪の無い組数, l_統計.A_深い組数));
        }

        /// <summary>
        /// 端が単位の途中 (左は 110 bp まで、右は 111 bp から) で切れていても繋ぐ。輪は端の配列の中を通る
        /// </summary>
        [Fact]
        public void 繋いだ配列群_単位の途中で切れた両端も繋ぐ()
        {
            var l_G = _左 + _単位 + _単位 + _単位 + _単位 + _右;
            var (l_a, l_b) = (_左 + _単位[..110], _単位[110..] + _右);

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", l_a), ("b", l_b)], Get_索引(l_G), C_リード長, 1, out _);

            Assert.Equal(l_a + _印 + l_b, Assert.Single(l_結果).A_配列);
        }

        /// <summary>
        /// 間が 1 本の道 (200 bp、輪が無い) でも、両脇が反復ほど深くなければ長さ不明で繋ぐ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_輪の無い抜けも深くなければ繋ぐ()
        {
            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右)], Get_索引(_左 + _単位 + _右), C_リード長, 1, out var l_統計);

            Assert.Equal(_左 + _印 + _右, Assert.Single(l_結果).A_配列);
            Assert.Equal((1, 1, 1, 0), (l_統計.A_候補の組数, l_統計.A_繋いだ組数, l_統計.A_輪の無い組数, l_統計.A_深い組数));
        }

        /// <summary>
        /// 両脇が、ほかの配列 (6,000 bp) の 3 倍深ければ、反復がまとまった配列とみて繋がない。間が 1 本の道 (単位 1 回) でも縦列反復 (4 回) でも同じ
        /// </summary>
        /// <param name="p_単位の数">間に並べる単位の数</param>
        [Theory]
        [InlineData(1)]
        [InlineData(4)]
        public void 繋いだ配列群_両脇が深ければ繋がない(int p_単位の数)
        {
            var (l_G, l_c) = (_左 + string.Concat(Enumerable.Repeat(_単位, p_単位の数)) + _右, V_生成(6000, 8));

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_c)], Get_索引(l_G, l_G, l_G, l_c), C_リード長, 1, out var l_統計);

            Assert.Equal(3, l_結果.Count);
            Assert.Equal((0, 0, 0, 1), (l_統計.A_候補の組数, l_統計.A_繋いだ組数, l_統計.A_輪の無い組数, l_統計.A_深い組数));
        }

        /// <summary>
        /// 同じ縦列反復がゲノムの 2 か所にあれば、相手が 1 つに決まらないので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_同じ縦列反復が2か所にあれば繋がない()
        {
            var (l_左2, l_右2) = (V_生成(C_脇の長さ, 4), V_生成(C_脇の長さ, 5));
            var l_反復 = _単位 + _単位 + _単位 + _単位;

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_左2), ("d", l_右2)], Get_索引(_左 + l_反復 + _右, l_左2 + l_反復 + l_右2), C_リード長, 1, out var l_統計);

            Assert.Equal(4, l_結果.Count);
            Assert.Equal(0, l_統計.A_候補の組数);
        }

        /// <summary>
        /// 単位がほかの配列の中ほどにもあれば、辿った範囲が配列の中ほどへ入るので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_単位がほかの配列の中ほどにあれば繋がない()
        {
            var l_G = _左 + _単位 + _単位 + _単位 + _単位 + _右;
            var l_c = V_生成(C_脇の長さ, 6) + _単位 + V_生成(C_脇の長さ, 7);

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_c)], Get_索引(l_G), C_リード長, 1, out var l_統計);

            Assert.Equal(3, l_結果.Count);
            Assert.Equal(0, l_統計.A_候補の組数);
        }

        /// <summary>
        /// 環状の配列は繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_環状の配列は繋がない()
        {
            var l_G = _左 + _単位 + _単位 + _単位 + _単位 + _右;

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ($"b_{Consts.環状の目印}", _右)], Get_索引(l_G), C_リード長, 1, out _);

            Assert.True(Util.Is環状の名前($"b_{Consts.環状の目印}"));
            Assert.Equal(2, l_結果.Count);
        }

        /// <summary>
        /// 100 bp の同じ配列がゲノムの 2 か所にあると、91-mer では相手が 2 つになるが、リード長 150 bp の 121-mer は 100 bp を跨ぐので 2 組とも決まる<br/>
        /// リード長が分からなければ 91-mer だけで辿るので繋がない
        /// </summary>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_繋ぐ組数">繋ぐはずの組の数</param>
        [Theory]
        [InlineData(C_リード長, 2)]
        [InlineData(0, 0)]
        public void 繋いだ配列群_長いkで決まる組を繋ぐ(int p_リード長, int p_繋ぐ組数)
        {
            var (l_左2, l_右2, l_反復) = (V_生成(C_脇の長さ, 4), V_生成(C_脇の長さ, 5), _単位[..100]);

            var l_結果 = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_左2), ("d", l_右2)], Get_索引(_左 + l_反復 + _右, l_左2 + l_反復 + l_右2), p_リード長, 1, out var l_統計);

            Assert.Equal(p_繋ぐ組数 == 2 ? [_左 + _印 + _右, l_左2 + _印 + l_右2] : [_左, _右, l_左2, l_右2], l_結果.Select(static x => x.A_配列));
            Assert.Equal((p_繋ぐ組数, 0), (l_統計.A_繋いだ組数, l_統計.A_食い違う組数));
        }

        /// <summary>
        /// 長いほうの k-mer で 1 組に決まって見えても、ほかの端へ続くリードが 1 本でもあれば、その組は繋がない<br/>
        /// 同じ 100 bp を挟む 2 か所の、片方の左からもう片方の右へ続くリードを 1 本ずつ足す (121-mer は 30 個ずつ。間を跨ぐものはどれも 1 回)
        /// </summary>
        /// <param name="p_足す本数">ほかの端へ続くリードの本数</param>
        /// <param name="p_繋ぐ組数">繋ぐはずの組の数</param>
        [Theory]
        [InlineData(0, 2)]
        [InlineData(1, 0)]
        public void 繋いだ配列群_長いkの相手は少ない枝でも確かめる(int p_足す本数, int p_繋ぐ組数)
        {
            var (l_左2, l_右2, l_反復) = (V_生成(C_脇の長さ, 4), V_生成(C_脇の長さ, 5), _単位[..100]);
            var l_足すリード群 = Enumerable.Repeat(_左[^25..] + l_反復 + l_右2[..25], p_足す本数).Concat(Enumerable.Repeat(l_左2[^25..] + l_反復 + _右[..25], p_足す本数));

            _ = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_左2), ("d", l_右2)], ReadMinimizerIndex.V_構築(() => Get_リード群(_左 + l_反復 + _右, l_左2 + l_反復 + l_右2).Concat(l_足すリード群)), C_リード長, 1, out var l_統計);

            Assert.Equal(p_繋ぐ組数, l_統計.A_繋いだ組数);
        }

        /// <summary>
        /// 91-mer だけで辿るときも、左の端から別の配列の端へ続くリードがあれば繋がない (境目を跨ぐ 91-mer は 1 組につき 1 回で、辿る下限の 3 回に届かない)<br/>
        /// 1 回だけの枝は、もう片方の枝 (20 回ほど) の 1/10 に満たないので読み誤りとみる
        /// </summary>
        /// <param name="p_足す本数">別の配列の端へ続くリードの本数</param>
        /// <param name="p_繋ぐ組数">繋ぐはずの組の数</param>
        [Theory]
        [InlineData(0, 1)]
        [InlineData(1, 1)]
        [InlineData(2, 0)]
        public void 繋いだ配列群_短いkの相手も少ない枝で確かめる(int p_足す本数, int p_繋ぐ組数)
        {
            var l_別 = V_生成(C_脇の長さ, 4);
            string[] l_続くリード群 = [_左[^100..] + l_別[..50], _左[^40..] + l_別[..110], l_別[..C_リード長]];
            var l_足すリード群 = l_続くリード群.SelectMany(x => Enumerable.Repeat(x, p_足す本数));

            _ = TandemEndJoiner.Get_繋いだ配列群([("a", _左), ("b", _右), ("c", l_別)], ReadMinimizerIndex.V_構築(() => Get_リード群(_左 + _単位 + _右).Concat(l_足すリード群)), 0, 1, out var l_統計);

            Assert.Equal(p_繋ぐ組数, l_統計.A_繋いだ組数);
        }

        /// <summary>
        /// 長いほうの k-mer は、91 とリード長の中間の奇数。91 より長くならなければ使わない
        /// </summary>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_期待">辿る k-mer の長さ</param>
        [Theory]
        [InlineData(151, new[] { 91, 121 })]
        [InlineData(251, new[] { 91, 171 })]
        [InlineData(100, new[] { 91, 95 })]
        [InlineData(92, new[] { 91 })]
        [InlineData(76, new[] { 91 })]
        [InlineData(0, new[] { 91 })]
        public void 辿るk長群_91とリード長の中間を足す(int p_リード長, int[] p_期待)
        {
            Assert.Equal(p_期待, TandemEndJoiner.Get_辿るk長群(p_リード長));
        }

        /// <summary>
        /// 長さごとの組を合わせる。同じ組 (0, 2) は 1 つにして、片方の輪を残す<br/>
        /// 端 4 の相手が 6 と 8 で食い違う 2 組と、組 (10, 12) の相手側の端 13 を別の端 11 が使う 2 組は捨てる
        /// </summary>
        [Fact]
        public void 食い違わない組群_端の相手が違う組を捨てる()
        {
            List<(int A_u, int A_x, bool Has輪)> l_短い = [(0, 2, false), (4, 6, false), (10, 12, false)];
            List<(int A_u, int A_x, bool Has輪)> l_長い = [(0, 2, true), (4, 8, true), (11, 12, false), (14, 16, false)];

            var l_結果 = TandemEndJoiner.Get_食い違わない組群([l_短い, l_長い], out var l_食い違う組数);

            Assert.Equal([(0, 2, true), (14, 16, false)], l_結果);
            Assert.Equal(4, l_食い違う組数);
        }

        /// <summary>
        /// スレッド数を変えても結果は同じ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_スレッド数で結果が変わらない()
        {
            var l_索引 = Get_索引(_左 + _単位 + _単位 + _単位 + _単位 + _右);
            List<(string A_ID, string A_配列)> l_配列群 = [("a", _左), ("b", _右)];

            Assert.Equal(TandemEndJoiner.Get_繋いだ配列群(l_配列群, l_索引, C_リード長, 1, out _), TandemEndJoiner.Get_繋いだ配列群(l_配列群, l_索引, C_リード長, 8, out _));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        /// <summary>
        /// ゲノムを等間隔のリードで覆った索引を作る
        /// </summary>
        /// <param name="p_ゲノム群">ゲノムの配列</param>
        /// <returns>リードの索引</returns>
        private static ReadMinimizerIndex Get_索引(params string[] p_ゲノム群)
        {
            var l_リード群 = Get_リード群(p_ゲノム群);
            return ReadMinimizerIndex.V_構築(() => l_リード群);
        }

        /// <summary>
        /// ゲノムを等間隔のリードで覆う
        /// </summary>
        /// <param name="p_ゲノム群">ゲノムの配列</param>
        /// <returns>リード</returns>
        private static List<string> Get_リード群(params string[] p_ゲノム群)
        {
            return [.. p_ゲノム群.SelectMany(static x => Enumerable.Range(0, ((x.Length - C_リード長) / C_リードのずれ) + 1).Select(l_番号 => x.Substring(l_番号 * C_リードのずれ, C_リード長)))];
        }

        #endregion
    }
}
