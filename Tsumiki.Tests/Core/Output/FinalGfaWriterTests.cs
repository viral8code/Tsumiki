using Tsumiki.Commons;
using Tsumiki.Cores.Output;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終の配列のグラフ (FinalGfaWriter) の検証
    /// </summary>
    public class FinalGfaWriterTests
    {
        #region 定数

        /// <summary>
        /// 見出しの行
        /// </summary>
        private const string C_見出し = "H\tVN:Z:1.0";

        /// <summary>
        /// L 行の始まり
        /// </summary>
        private const string C_辺の印 = "L\t";

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 3601;

        /// <summary>
        /// 重なりの長さ
        /// </summary>
        private const int C_重なり = 20;

        /// <summary>
        /// 辺にする重なりの最短より 1 短い長さ
        /// </summary>
        private const int C_短い重なり = 11;

        /// <summary>
        /// 1 本目の名前
        /// </summary>
        private const string C_名前a = "SCAFFOLD1";

        /// <summary>
        /// 2 本目の名前
        /// </summary>
        private const string C_名前b = "SCAFFOLD2";

        /// <summary>
        /// 環状の配列の名前
        /// </summary>
        private const string C_環状の名前 = "SCAFFOLD3_circular";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列を FASTA の順に S 行にし、見出しは最初の空白まで、配列は N を含めてそのまま書くことを確かめる
        /// </summary>
        [Fact]
        public void 行群_配列をそのまま節にする()
        {
            var l_行群 = FinalGfaWriter.Get_行群([($">{C_名前b} length=9", "ACGNNNTTA"), (C_名前a, "GGC")]);
            Assert.Equal([C_見出し, $"S\t{C_名前b}\tACGNNNTTA\tLN:i:9", $"S\t{C_名前a}\tGGC\tLN:i:3"], l_行群);
        }

        /// <summary>
        /// 配列が無ければ見出しだけを書くことを確かめる
        /// </summary>
        [Fact]
        public void 行群_配列が無ければ見出しだけ()
        {
            Assert.Equal([C_見出し], FinalGfaWriter.Get_行群([]));
        }

        /// <summary>
        /// 端の重なる 2 本を、渡した向きに合わせた 1 本の辺で結ぶことを確かめる
        /// </summary>
        /// <param name="p_Is逆">2 本目を逆相補で渡すか</param>
        /// <param name="p_向き">2 本目の向きの印</param>
        [Theory]
        [InlineData(false, "+")]
        [InlineData(true, "-")]
        public void 行群_重なる端を1本の辺にする(bool p_Is逆, string p_向き)
        {
            var l_ゲノム = Get_乱数配列(180);
            var l_b = l_ゲノム[80..];
            var l_辺群 = Get_辺群([(C_名前a, l_ゲノム[..(80 + C_重なり)]), (C_名前b, p_Is逆 ? Util.V_逆相補(l_b) : l_b)]);
            Assert.Equal([$"L\t{C_名前a}\t+\t{C_名前b}\t{p_向き}\t{C_重なり}M"], l_辺群);
        }

        /// <summary>
        /// 反復 1 本の前後に 2 本ずつあるとき、辺を 4 本だけ、始点と終点の順に書くことを確かめる
        /// </summary>
        [Fact]
        public void 行群_反復の前後の4本を4本の辺にする()
        {
            var l_乱数 = Get_乱数配列(500);
            var l_反復 = l_乱数[..100];
            var l_辺群 = Get_辺群(
            [
                ("A", l_乱数[100..200] + l_反復[..C_重なり]),
                ("X", l_反復[^C_重なり..] + l_乱数[200..300]),
                ("R", l_反復),
                ("B", l_乱数[300..400] + l_反復[..C_重なり]),
                ("Y", l_反復[^C_重なり..] + l_乱数[400..500])
            ]);
            Assert.Equal(["L\tA\t+\tR\t+\t20M", "L\tX\t-\tR\t-\t20M", "L\tR\t+\tY\t+\t20M", "L\tR\t-\tB\t-\t20M"], l_辺群);
        }

        /// <summary>
        /// 環状の配列は、自分の末尾から先頭への辺を 1 本だけ持つことを確かめる
        /// </summary>
        [Fact]
        public void 行群_環状の配列は自分への辺だけ()
        {
            var l_ゲノム = Get_乱数配列(180);
            var l_辺群 = Get_辺群([(C_環状の名前, l_ゲノム[..100]), (C_名前b, l_ゲノム[80..])]);
            Assert.Equal([$"L\t{C_環状の名前}\t+\t{C_環状の名前}\t+\t0M"], l_辺群);
        }

        /// <summary>
        /// 重なりが短い端と、重なりの中に N のある端は、辺にしないことを確かめる
        /// </summary>
        /// <param name="p_重なり">重なりの長さ</param>
        /// <param name="p_Is端にN">重なりの中ほどを N にするか</param>
        [Theory]
        [InlineData(C_短い重なり, false)]
        [InlineData(C_重なり, true)]
        public void 行群_短い重なりとNのある端は辺にしない(int p_重なり, bool p_Is端にN)
        {
            var l_ゲノム = Get_乱数配列(180);
            var l_b = l_ゲノム[80..];
            l_b = p_Is端にN ? $"{l_b[..10]}N{l_b[11..]}" : l_b;
            Assert.Empty(Get_辺群([(C_名前a, l_ゲノム[..(80 + p_重なり)]), (C_名前b, l_b)]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// グラフの L 行だけを取り出す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>L 行</returns>
        private static List<string> Get_辺群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            return [.. FinalGfaWriter.Get_行群(p_配列群).Where(static x => x.StartsWith(C_辺の印, StringComparison.Ordinal))];
        }

        /// <summary>
        /// 決まった種の乱数の配列
        /// </summary>
        /// <param name="p_長さ">長さ (bp)</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ)
        {
            var l_乱数 = new Random(C_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)]));
        }

        #endregion
    }
}
