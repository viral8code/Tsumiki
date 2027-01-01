using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 散らした値の集合 と HashSet の一致
    /// </summary>
    public class 散らした値の集合Tests
    {
        #region テスト

        /// <summary>
        /// 同じ値や 0、番地の重なる値を混ぜて入れても、HashSet と同じ答えになる
        /// </summary>
        [Fact]
        public void HashSetと同じ答えになる()
        {
            var l_乱数 = new Random(1);
            var l_値群 = Enumerable.Range(0, 60_000).Select(_ => l_乱数.Next(50) == 0 ? 0UL : l_乱数.Next(4) == 0 ? (ulong)l_乱数.Next(200) << 40 : (ulong)l_乱数.NextInt64(40_000) * 0x9E3779B97F4A7C15UL).ToArray();
            HashSet<ulong> l_期待 = [];
            var l_集合 = new 散らした値の集合();
            foreach (var l_値 in l_値群)
            {
                Assert.Equal(l_期待.Contains(l_値), l_集合.Has値(l_値));
                Assert.Equal(l_期待.Add(l_値), l_集合.Is成功_追加(l_値));
            }

            Assert.Equal(l_期待.Count, l_集合.A_件数);
            Assert.All(l_値群, x => Assert.True(l_集合.Has値(x)));
        }

        #endregion
    }
}
