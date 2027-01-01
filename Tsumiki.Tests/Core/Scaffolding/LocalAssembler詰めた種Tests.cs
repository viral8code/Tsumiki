using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.Scaffolding
{
    /// <summary>
    /// 塩基を詰めて種を取り出す調べ方が、1 塩基ずつ転がす調べ方と同じ答えになることの検証
    /// </summary>
    public class LocalAssembler詰めた種Tests
    {
        #region 公開メソッド

        /// <summary>
        /// 曖昧塩基の無いリードの答えが、末尾に曖昧塩基を足して 1 塩基ずつ転がす道へ回したときと同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(15)]
        [InlineData(21)]
        [InlineData(43)]
        [InlineData(61)]
        [InlineData(79)]
        [InlineData(135)]
        public void V_詰めても1塩基ずつ転がした答えと同じ(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_種長 = LocalAssembler.Get_種長(p_k長);
            var l_当たり = 0;
            var l_回数 = 0;
            for (var l_長さ = 0; l_長さ < 400; l_長さ += 1 + (l_長さ / 60))
            {
                for (var l_回 = 0; l_回 < 20; l_回++)
                {
                    var l_リード = Get_乱数配列(l_長さ, l_乱数);
                    var l_ふるい = new ブルームフィルタ(1000);
                    if (l_長さ >= l_種長)
                    {
                        var l_調べる位置 = p_k長 - l_種長;
                        var l_種 = l_リード.Substring(l_回 % 4 < 2 && l_調べる位置 + l_種長 <= l_長さ ? l_調べる位置 : l_乱数.Next(l_長さ - l_種長 + 1), l_種長);
                        var l_窓 = new RollingKmer(l_種長);
                        foreach (var l_塩基 in l_回 % 2 == 0 ? l_種 : Util.V_逆相補(l_種))
                        {
                            if (l_窓.Is成功_追加(l_塩基, out var l_鍵))
                            {
                                l_ふるい.V_追加(ブルームフィルタ.Get_混合((ulong)l_鍵.A_下位));
                            }
                        }
                    }

                    var l_答え = LocalAssembler.Has種の候補(l_リード, l_ふるい, l_種長, p_k長);
                    Assert.Equal(LocalAssembler.Has種の候補(l_リード + "N", l_ふるい, l_種長, p_k長), l_答え);
                    l_当たり += l_答え ? 1 : 0;
                    l_回数++;
                }
            }

            Assert.InRange(l_当たり, 20, l_回数 - 20);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_乱数"></param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, Random p_乱数)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        #endregion
    }
}
