using Tsumiki.Commons;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 版を csproj の Version から読めることの検証
    /// </summary>
    public class バージョンTests
    {
        #region 公開メソッド

        /// <summary>
        /// 版は数 3 つの形で、csproj の Version が無いときの 0.0.0 ではない
        /// </summary>
        [Fact]
        public void V_版はcsprojのVersionから読む()
        {
            var l_版 = Util.Get_バージョン();

            Assert.Matches(@"^\d+\.\d+\.\d+$", l_版);
            Assert.NotEqual("0.0.0", l_版);
        }

        #endregion
    }
}
