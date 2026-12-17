using Tsumiki.Commons;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 曖昧塩基の判定
    /// </summary>
    public class AmbiguousBaseTests
    {
        #region 定数

        /// <summary>
        /// 配列
        /// </summary>
        private const string C_配列 = "ARKBDNSW";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 曖昧塩基かの判定が候補数による判定と一致する
        /// </summary>
        /// <param name="p_塩基文字"></param>
        [Theory]
        [InlineData('A')]
        [InlineData('C')]
        [InlineData('G')]
        [InlineData('T')]
        [InlineData('M')]
        [InlineData('V')]
        [InlineData('N')]
        [InlineData('H')]
        [InlineData('R')]
        [InlineData('D')]
        [InlineData('W')]
        [InlineData('S')]
        [InlineData('B')]
        [InlineData('Y')]
        [InlineData('K')]
        public void V_候補数による判定と一致する(char p_塩基文字)
        {
            Assert.Equal(Util.Get_塩基ID候補(p_塩基文字).Count > 1, Util.Is曖昧塩基(p_塩基文字));
        }

        /// <summary>
        /// IUPAC の符号の相補が、手で書いた表と同じ (R と Y、K と M、B と V、D と H を入れ替え、S・W・N はそのまま)
        /// </summary>
        /// <param name="p_塩基文字">元の文字</param>
        /// <param name="p_相補">期待する相補</param>
        [Theory]
        [InlineData('A', 'T')]
        [InlineData('C', 'G')]
        [InlineData('G', 'C')]
        [InlineData('T', 'A')]
        [InlineData('R', 'Y')]
        [InlineData('Y', 'R')]
        [InlineData('K', 'M')]
        [InlineData('M', 'K')]
        [InlineData('B', 'V')]
        [InlineData('V', 'B')]
        [InlineData('D', 'H')]
        [InlineData('H', 'D')]
        [InlineData('S', 'S')]
        [InlineData('W', 'W')]
        [InlineData('N', 'N')]
        public void V_相補が表と同じ(char p_塩基文字, char p_相補)
        {
            Assert.Equal(p_相補, Util.Get_相補塩基(p_塩基文字));
        }

        /// <summary>
        /// 曖昧塩基を含む配列の逆相補が、手で書いた値と同じで、2 回で元に戻る
        /// </summary>
        [Fact]
        public void V_曖昧塩基ありの逆相補が手で書いた値と同じ()
        {
            Assert.Equal("WSNHVMYT", Util.V_逆相補_曖昧塩基あり(C_配列));
            Assert.Equal(C_配列, Util.V_逆相補_曖昧塩基あり(Util.V_逆相補_曖昧塩基あり(C_配列)));
        }

        /// <summary>
        /// 曖昧塩基の候補が、相補を取っても相補の候補と同じ集合になる
        /// </summary>
        /// <param name="p_塩基文字">元の文字</param>
        [Theory]
        [InlineData('R')]
        [InlineData('Y')]
        [InlineData('K')]
        [InlineData('M')]
        [InlineData('B')]
        [InlineData('V')]
        [InlineData('D')]
        [InlineData('H')]
        [InlineData('S')]
        [InlineData('W')]
        [InlineData('N')]
        public void V_相補の候補が候補の相補と同じ(char p_塩基文字)
        {
            var l_候補の相補 = Util.Get_塩基ID候補(p_塩基文字).Select(static x => (int)Util.Get_相補塩基ID((byte)x)).Order().ToList();
            var l_相補の候補 = Util.Get_塩基ID候補(Util.Get_相補塩基(p_塩基文字)).Order().ToList();
            Assert.Equal(l_候補の相補, l_相補の候補);
        }

        /// <summary>
        /// 不正な文字を黙って通さないこと
        /// </summary>
        /// <param name="p_文字"></param>
        [Theory]
        [InlineData('a')]
        [InlineData('Z')]
        [InlineData('-')]
        public void V_塩基でない文字を拒否する(char p_文字)
        {
            _ = Assert.Throws<ArgumentException>(() => Util.Is曖昧塩基(p_文字));
        }

        #endregion
    }
}
