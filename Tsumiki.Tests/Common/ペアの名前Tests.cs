using Tsumiki.Commons;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 2 つのリード ID が同じペアの名前かの判定の検証
    /// </summary>
    public class ペアの名前Tests
    {
        #region 公開メソッド

        /// <summary>
        /// よくある名前の付け方で、同じペアを同じとみなし、違うリードを違うとみなす
        /// </summary>
        /// <param name="p_順リードのID">順リードの ID</param>
        /// <param name="p_逆リードのID">逆リードの ID</param>
        /// <param name="p_Is同じ">同じペアとみなすはずか</param>
        [Theory]
        [InlineData("@r1", "@r1", true)]
        [InlineData("@r1/1", "@r1/2", true)]
        [InlineData("@M0:1:2:3 1:N:0:7", "@M0:1:2:3 2:N:0:7", true)]
        [InlineData("@SRR1.5 5 length=151", "@SRR1.5 5 length=140", true)]
        [InlineData("@SRR1.5.1 5 length=151", "@SRR1.5.2 5 length=140", true)]
        [InlineData("@SRR1.5.2", "@SRR1.5.1", true)]
        [InlineData("@r1/1", "@r2/2", false)]
        [InlineData("@SRR1.5 5 length=151", "@SRR1.6 6 length=151", false)]
        [InlineData("@SRR1.13", "@SRR1.12", false)]
        [InlineData("@SRR1.5.1", "@SRR1.6.2", false)]
        [InlineData("@M0:1:2:3 1:N:0:7", "@M0:1:2:4 2:N:0:7", false)]
        public void Isペアの名前_よくある名前の付け方を見分ける(string p_順リードのID, string p_逆リードのID, bool p_Is同じ)
        {
            Assert.Equal(p_Is同じ, Util.Isペアの名前(p_順リードのID, p_逆リードのID));
        }

        #endregion
    }
}
