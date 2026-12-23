using Tsumiki.Commons;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 分布の要約統計の値を、手で計算した値と比べる
    /// </summary>
    public class StatsUtilTests
    {
        #region 公開メソッド

        /// <summary>
        /// 整数の中央値は、奇数個なら真ん中、偶数個なら真ん中 2 つの平均 (切り捨て)、空なら 0
        /// </summary>
        [Fact]
        public void V_整数の中央値が手計算と同じ()
        {
            Assert.Equal(3, StatsUtil.Get_中央値([5, 1, 3]));
            Assert.Equal(2, StatsUtil.Get_中央値([4, 1, 3, 2]));
            Assert.Equal(7, StatsUtil.Get_中央値([7]));
            Assert.Equal(0, StatsUtil.Get_中央値(Array.Empty<int>()));
        }

        /// <summary>
        /// 実数の中央値は、偶数個なら真ん中 2 つの平均、空なら 0
        /// </summary>
        [Fact]
        public void V_実数の中央値が手計算と同じ()
        {
            Assert.Equal(2.5D, StatsUtil.Get_中央値([4D, 1D, 3D, 2D]));
            Assert.Equal(1.5D, StatsUtil.Get_中央値([1.5D]));
            Assert.Equal(0D, StatsUtil.Get_中央値(Array.Empty<double>()));
        }

        /// <summary>
        /// 同じ期待値で割って正規化した 4 対 1 の割合は、期待値がいくつでもちょうど 0.8 になる (double のまま割ると 0.8 をわずかに下回ることがある)
        /// </summary>
        [Fact]
        public void V_割合は計算の誤差で閾値を下回らない()
        {
            Assert.All(Enumerable.Range(1, 1000), static x =>
            {
                var l_期待値 = x / 7D;
                Assert.Equal(0.8M, StatsUtil.Get_割合(4D / l_期待値, (4D / l_期待値) + (1D / l_期待値)));
            });
        }

        #endregion
    }
}
