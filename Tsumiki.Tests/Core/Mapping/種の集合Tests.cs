using Tsumiki.Cores.Mapping;

namespace Tsumiki.Tests.Core.Mapping
{
    /// <summary>
    /// 種の集合で、種を含むリードと値を選ぶことの検証
    /// </summary>
    public class 種の集合Tests
    {
        #region 定数

        /// <summary>
        /// 種の長さ
        /// </summary>
        private const int C_種長 = 21;

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種の集合は、種を含むリードだけを選ぶ (間隔をあけて見るときは、見た位置の種だけ)
        /// </summary>
        [Fact]
        public void Has種_種を含むリードだけを選ぶ()
        {
            var l_乱数 = new Random(5);
            var l_窓 = Get_乱数列(l_乱数, 60);
            List<ulong> l_種群 = [];
            種の集合.V_集める_種(l_窓, C_種長, l_種群);
            var l_集合 = new 種の集合(l_種群, C_種長);
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_前 = Get_乱数列(l_乱数, l_乱数.Next(100));
                var l_後 = Get_乱数列(l_乱数, l_乱数.Next(100));
                Assert.True(l_集合.Has種(l_前 + l_窓 + l_後));
                Assert.True(l_集合.Has種(l_前 + l_窓 + l_後, 40));
                Assert.True(l_集合.Has種(l_前 + l_窓[10..31] + l_後));
                Assert.False(l_集合.Has種(l_前 + "N" + l_窓[10..30] + "N" + l_後));
                Assert.False(l_集合.Has種(l_前 + "N" + l_後, 40));
            }
        }

        /// <summary>
        /// 入れた値だけがある (0 も 1 つの値として扱う)
        /// </summary>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(5_000)]
        public void Has値_入れた値だけがある(int p_数)
        {
            var l_乱数 = new Random(p_数);
            HashSet<ulong> l_値群 = [.. Enumerable.Range(0, p_数).Select(x => x == 0 ? 0UL : (ulong)l_乱数.NextInt64(1L << (C_種長 * 2)))];
            var l_集合 = new 種の集合(l_値群, C_種長);
            Assert.All(l_値群, x => Assert.True(l_集合.Has値(x)));
            for (var l_回 = 0; l_回 < 20_000; l_回++)
            {
                var l_値 = (ulong)l_乱数.NextInt64(1L << (l_回 % 2 == 0 ? C_種長 * 2 : 10));
                Assert.Equal(l_値群.Contains(l_値), l_集合.Has値(l_値));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <param name="p_長さ"></param>
        /// <returns></returns>
        private static string Get_乱数列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => C_塩基[p_乱数.Next(4)])]);
        }

        #endregion
    }
}
