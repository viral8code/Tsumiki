using Tsumiki.Cores.Preprocessing;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// SuperKmerCounter の、並べて置いた鍵の並べ方
    /// </summary>
    public class 鍵の順Tests
    {
        #region テスト

        /// <summary>
        /// 先頭の 8 バイトが同じ鍵が混じっても、全バイトで比べたときと同じ順になる
        /// </summary>
        [Fact]
        public void 全バイトで比べたときと同じ順になる()
        {
            const int C_鍵のバイト数 = 48;
            var l_乱数 = new Random(1);
            var l_鍵群 = Enumerable.Range(0, 3000).Select(_ => Enumerable.Range(0, C_鍵のバイト数).Select(x => x < 40 ? (byte)(x % 8 == 0 ? l_乱数.Next(2) * 255 : 0) : (byte)l_乱数.Next(256)).ToArray()).DistinctBy(Convert.ToHexString).ToArray();

            var l_順 = SuperKmerCounter.Get_鍵の順([.. l_鍵群.SelectMany(x => x)], C_鍵のバイト数);

            Assert.Equal(Enumerable.Range(0, l_鍵群.Length).OrderBy(x => Convert.ToHexString(l_鍵群[x]), StringComparer.Ordinal), l_順);
        }

        #endregion
    }
}
