using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 塩基の変換 の、1 塩基ずつの変換との一致
    /// </summary>
    public class 塩基の変換Tests
    {
        #region テスト

        /// <summary>
        /// 塩基でない文字や 1 バイトに収まらない文字が混じっても、どの長さでも 1 文字ずつの変換と同じ
        /// </summary>
        /// <param name="p_長さ">配列の長さ</param>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(15)]
        [InlineData(16)]
        [InlineData(17)]
        [InlineData(150)]
        [InlineData(5000)]
        public void 文字の並びを1文字ずつと同じ塩基IDにする(int p_長さ)
        {
            var l_乱数 = new Random(p_長さ);
            var l_配列 = string.Concat(Enumerable.Range(0, p_長さ).Select(_ => l_乱数.Next(8) == 0 ? (char)l_乱数.Next(0x10000) : l_乱数.Next(8) == 0 ? (char)l_乱数.Next(0x80) : "ACGT"[l_乱数.Next(4)]));

            var l_結果 = 塩基の変換.Get_塩基ID列(l_配列);

            Assert.Equal(l_配列.Select(Util.Get_塩基ID), l_結果);
        }

        /// <summary>
        /// 塩基でない ID が混じっても、どの長さでも 1 塩基ずつの変換と同じ
        /// </summary>
        /// <param name="p_長さ">列の長さ</param>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(15)]
        [InlineData(16)]
        [InlineData(17)]
        [InlineData(5000)]
        public void 塩基IDの列を1塩基ずつと同じ文字にする(int p_長さ)
        {
            var l_乱数 = new Random(p_長さ);
            var l_塩基ID列 = Enumerable.Range(0, p_長さ).Select(_ => (byte)(l_乱数.Next(8) == 0 ? l_乱数.Next(256) : l_乱数.Next(5))).ToArray();

            var l_結果 = 塩基の変換.Get_文字列(l_塩基ID列);

            Assert.Equal(string.Concat(l_塩基ID列.Select(Util.Get_塩基文字)), l_結果);
        }

        #endregion
    }
}
