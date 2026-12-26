using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 種のふるいを飛び飛びに引いても、k-mer が一致するリードを取りこぼさないことの検証
    /// </summary>
    public class LocalAssemblerSeedTests
    {
        #region 定数

        /// <summary>
        /// 曖昧な塩基の文字
        /// </summary>
        private const char C_曖昧な塩基 = 'N';

        /// <summary>
        /// 種の長さの上限
        /// </summary>
        private const int C_種長の上限 = 31;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードのどの位置に k-mer の一致があっても、逆向きでも、一致の外に N があっても、候補に残る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(15)]
        [InlineData(21)]
        [InlineData(29)]
        [InlineData(31)]
        [InlineData(32)]
        [InlineData(45)]
        [InlineData(61)]
        [InlineData(62)]
        [InlineData(135)]
        public void V_kmerが一致するリードを取りこぼさない(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_種長 = LocalAssembler.Get_種長(p_k長);
            var l_端 = Get_乱数配列(p_k長 + 40, l_乱数);
            var l_ふるい = Get_ふるい(l_端, l_種長);
            for (var l_前の長さ = 0; l_前の長さ <= p_k長 + 5; l_前の長さ++)
            {
                var l_一致 = l_端.Substring(l_乱数.Next(41), p_k長);
                var l_前 = l_前の長さ == 0 ? string.Empty : Get_乱数配列(l_前の長さ - 1, l_乱数) + C_曖昧な塩基;
                var l_後 = l_前の長さ % 3 == 0 ? string.Empty : C_曖昧な塩基 + Get_乱数配列(l_乱数.Next(50), l_乱数);

                Assert.True(LocalAssembler.Has種の候補(l_前 + l_一致 + l_後, l_ふるい, l_種長, p_k長));
                Assert.True(LocalAssembler.Has種の候補(l_前 + Util.V_逆相補(l_一致) + l_後, l_ふるい, l_種長, p_k長));
            }
        }

        /// <summary>
        /// 種の長さは k の半分で、17〜31 に収め、k を超えない
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_期待">種の長さ</param>
        [Theory]
        [InlineData(15, 15)]
        [InlineData(21, 17)]
        [InlineData(43, 21)]
        [InlineData(61, 30)]
        [InlineData(135, 31)]
        public void V_種の長さを決める(int p_k長, int p_期待)
        {
            Assert.Equal(p_期待, LocalAssembler.Get_種長(p_k長));
        }

        /// <summary>
        /// 種を共有しないリード、種より短いリード、空のリードは候補に残らない
        /// </summary>
        [Fact]
        public void V_種を共有しないリードは残らない()
        {
            var l_ふるい = Get_ふるい(new string('A', 60), C_種長の上限);

            Assert.False(LocalAssembler.Has種の候補(new string('C', 100), l_ふるい, C_種長の上限, 45));
            Assert.False(LocalAssembler.Has種の候補(new string('A', C_種長の上限 - 1), l_ふるい, C_種長の上限, C_種長の上限));
            Assert.False(LocalAssembler.Has種の候補(string.Empty, l_ふるい, C_種長の上限, 45));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の種をすべて入れたふるいを作る
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_種長">種の長さ</param>
        /// <returns>ふるい</returns>
        private static ブルームフィルタ Get_ふるい(string p_配列, int p_種長)
        {
            var l_ふるい = new ブルームフィルタ(1000);
            var l_窓 = new SmallRollingKmer(p_種長);
            foreach (var l_塩基 in p_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    l_ふるい.V_追加(ブルームフィルタ.Get_混合(l_キー));
                }
            }

            return l_ふるい;
        }

        /// <summary>
        /// 乱数の塩基配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns>A・C・G・T の配列</returns>
        private static string Get_乱数配列(int p_長さ, Random p_乱数)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        #endregion
    }
}
