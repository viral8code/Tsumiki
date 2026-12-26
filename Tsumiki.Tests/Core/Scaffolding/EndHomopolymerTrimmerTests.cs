using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 端と N の隣から G・C の連なりを外す処理 (EndHomopolymerTrimmer) の検証
    /// </summary>
    public class EndHomopolymerTrimmerTests
    {
        #region 定数

        /// <summary>
        /// 連なりの隣に置く、G・C で始まらず終わらない片
        /// </summary>
        private const string C_片 = "ATGCATTACGGATCCATTAGCAATCTGAACTTGAT";

        /// <summary>
        /// どの配列とも重ならないリード
        /// </summary>
        private const string C_関わりのないリード = "TCAGTTACGTTCAAGGCTATATCGCTAAGTCGTTACCATGACTTGCAGAT";

        /// <summary>
        /// 残す長さ
        /// </summary>
        private const int C_残す長さ = 35;

        /// <summary>
        /// N の列の長さ
        /// </summary>
        private const int C_Nの長さ = 100;

        /// <summary>
        /// 外す長さ
        /// </summary>
        private const int C_外す長さ = 20;

        #endregion

        #region テスト

        /// <summary>
        /// 端に接した連なりは、20 個以上なら外し、19 個なら残す
        /// </summary>
        [Theory]
        [InlineData('G', 19, false)]
        [InlineData('G', 20, true)]
        [InlineData('C', 20, true)]
        [InlineData('C', 63, true)]
        [InlineData('A', 30, false)]
        [InlineData('T', 30, false)]
        public void 端の連なりは20個から外す(char p_塩基, int p_長さ, bool p_Is外す)
        {
            var l_連なり = new string(p_塩基, p_長さ);

            var l_左 = V_外す(l_連なり + C_片, [], false, out var l_左の長さ群);
            var l_右 = V_外す(C_片 + l_連なり, [], false, out var l_右の長さ群);

            Assert.Equal(p_Is外す ? C_片 : l_連なり + C_片, l_左);
            Assert.Equal(p_Is外す ? C_片 : C_片 + l_連なり, l_右);
            Assert.Equal(p_Is外す ? [p_長さ] : [], l_左の長さ群);
            Assert.Equal(p_Is外す ? [p_長さ] : [], l_右の長さ群);
        }

        /// <summary>
        /// 連なりに入っていく向きのリードだけなら外し、連なりから手前へ読んだリードが連なりを 8 個含めば残す
        /// </summary>
        [Theory]
        [InlineData(false, 20, true)]
        [InlineData(true, 7, true)]
        [InlineData(true, 8, false)]
        public void 反対向きのリードで確かめた連なりは残す(bool p_Is反対向き, int p_載る長さ, bool p_Is外す)
        {
            var l_右の配列 = C_片 + new string('C', 30);
            var l_左の配列 = Util.V_逆相補(l_右の配列);
            var l_入るリード = C_片 + new string('C', p_載る長さ);
            var l_リード = p_Is反対向き ? Util.V_逆相補(l_入るリード) : l_入るリード;

            var l_右 = V_外す(l_右の配列, [], false, out _, [l_リード]);
            var l_左 = V_外す(l_左の配列, [], false, out _, [l_リード]);

            Assert.Equal(p_Is外す ? C_片 : l_右の配列, l_右);
            Assert.Equal(p_Is外す ? Util.V_逆相補(C_片) : l_左の配列, l_左);
        }

        /// <summary>
        /// 端から離れた連なりは触らない
        /// </summary>
        [Fact]
        public void 端から1塩基離れた連なりは残す()
        {
            var l_配列 = "T" + new string('G', 30) + C_片 + new string('C', 30) + "A";

            Assert.Equal(l_配列, V_外す(l_配列, [], false, out var l_長さ群));
            Assert.Empty(l_長さ群);
        }

        /// <summary>
        /// 長さ不明の N の隣では取り除き、長さの分かる N の隣では N に置き換える
        /// </summary>
        [Fact]
        public void Nの隣では長さ不明なら除き分かれば置き換える()
        {
            var l_N = new string('N', C_Nの長さ);
            var l_長いN = new string('N', C_Nの長さ + C_外す長さ);
            var l_連なり = new string('C', C_外す長さ);
            var l_配列 = C_片 + l_連なり + l_N + l_連なり + C_片 + l_連なり + l_N + C_片 + l_N + l_連なり + C_片;

            var l_結果 = V_外す(l_配列, [0], false, out var l_長さ群);

            Assert.Equal(C_片 + l_N + C_片 + l_長いN + C_片 + l_長いN + C_片, l_結果);
            Assert.Equal([C_外す長さ, C_外す長さ, C_外す長さ, C_外す長さ], l_長さ群);
        }

        /// <summary>
        /// 環状の配列では、配列の端は残し、N の隣だけを外す
        /// </summary>
        [Fact]
        public void 環状なら配列の端は残す()
        {
            var l_N = new string('N', C_Nの長さ);
            var l_連なり = new string('G', C_外す長さ);

            Assert.Equal(l_連なり + C_片 + l_N + C_片 + l_連なり, V_外す(l_連なり + C_片 + l_連なり + l_N + C_片 + l_連なり, [0], true, out var l_長さ群));
            Assert.Equal([C_外す長さ], l_長さ群);
        }

        /// <summary>
        /// 残りが短くなる片と、全部が連なりの片は触らない
        /// </summary>
        [Fact]
        public void 残りが短い片は触らない()
        {
            var l_短い = new string('G', C_外す長さ) + C_片[1..];
            var l_全部 = new string('C', 200);

            Assert.Equal(l_短い, V_外す(l_短い, [], false, out _));
            Assert.Equal(l_全部, V_外す(l_全部, [], false, out _));
            Assert.Equal(string.Empty, V_外す(string.Empty, [], false, out _));
        }

        /// <summary>
        /// 配列群: 配列名で番号を引き、外した所の数と長さを数える
        /// </summary>
        [Fact]
        public void 配列群は名前で番号を引いて数える()
        {
            var l_N = new string('N', C_Nの長さ);
            var l_連なり = new string('C', C_外す長さ);
            (string, string)[] l_配列群 = [("S1 len=1", C_片 + l_連なり + l_N + C_片), ("S2", C_片), ("S3", l_連なり + C_片)];

            var l_結果 = EndHomopolymerTrimmer.Get_外した配列群(l_配列群, new Dictionary<string, HashSet<int>> { ["S1"] = [0] }, V_索引([]), C_残す長さ, out var l_統計);

            Assert.Equal([("S1 len=1", C_片 + l_N + C_片), ("S2", C_片), ("S3", C_片)], l_結果);
            Assert.Equal(2, l_統計.A_所の数);
            Assert.Equal(2 * C_外す長さ, l_統計.A_長さ);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードの索引を作る
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <returns>索引</returns>
        private static ReadMinimizerIndex V_索引(string[] p_リード群)
        {
            string[] l_リード群 = [C_関わりのないリード, .. p_リード群];
            return ReadMinimizerIndex.V_構築(() => l_リード群);
        }

        /// <summary>
        /// 1 本の配列から連なりを外す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ不明の番号">長さ不明の N の列の番号</param>
        /// <param name="p_Is環状">環状なら真</param>
        /// <param name="p_長さ群">外した長さ</param>
        /// <param name="p_リード群">リード (無ければ、関わりのない 1 本だけの索引)</param>
        /// <returns>外した配列</returns>
        private static string V_外す(string p_配列, HashSet<int> p_長さ不明の番号, bool p_Is環状, out List<int> p_長さ群, string[]? p_リード群 = null)
        {
            return EndHomopolymerTrimmer.Get_外した配列(p_配列, p_長さ不明の番号, p_Is環状, V_索引(p_リード群 ?? []), C_残す長さ, out p_長さ群);
        }

        #endregion
    }
}
