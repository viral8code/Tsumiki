using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 並べた k-mer の表の出現数が、辞書で 1 つずつ数えた数と同じになることの検証
    /// </summary>
    public class 配列のkmer表Tests
    {
        #region 定数

        /// <summary>
        /// 並列の区切りを 2 回跨ぐ配列の長さ
        /// </summary>
        private const int C_区切りを跨ぐ長さ = 70_000;

        /// <summary>
        /// 並列度
        /// </summary>
        private const int C_スレッド数 = 4;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 反復・N・k より短い配列・逆相補を含む配列群で、出現数と、位置ごとの正規形が、1 つずつ詰めた結果と同じ
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(9)]
        [InlineData(19)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(63)]
        [InlineData(64)]
        public void V_出現数は1つずつ数えた数と同じ(int p_k長)
        {
            var l_長い = Get_乱数配列(C_区切りを跨ぐ長さ, p_k長);
            var l_片 = l_長い[1_000..1_400];
            string[] l_配列群 = [l_長い, l_片 + "N" + Util.V_逆相補(l_片) + "nNN" + l_片.ToLowerInvariant(), new string('A', 300), l_片[..(p_k長 - 1)], string.Empty];
            Dictionary<UInt128, int> l_期待 = [];
            foreach (var l_配列 in l_配列群)
            {
                List<(int, UInt128)> l_期待の列 = [];
                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    if (KmerPacking.Is成功_正規化パック(l_配列, l_位置, p_k長, out var l_鍵))
                    {
                        l_期待の列.Add((l_位置, l_鍵));
                        l_期待[l_鍵] = l_期待.GetValueOrDefault(l_鍵) + 1;
                    }
                }

                Assert.Equal(l_期待の列, 配列のkmer表.Get_正規形列(l_配列, p_k長));
            }

            var l_表 = new 配列のkmer表(l_配列群, p_k長, C_スレッド数);
            Assert.All(l_期待, x => Assert.Equal(x.Value, l_表.Get_出現数(x.Key)));
            Assert.All(l_期待.Keys, x => Assert.True(l_表.Has(x)));
            Assert.Equal(300 - p_k長 + 1, l_表.Get_出現数(UInt128.Zero));
            Assert.Contains(l_期待.Values, static x => x >= 4);
            foreach (var (_, l_鍵) in 配列のkmer表.Get_正規形列(Get_乱数配列(2_000, 7), p_k長))
            {
                Assert.Equal(l_期待.GetValueOrDefault(l_鍵), l_表.Get_出現数(l_鍵));
                Assert.Equal(l_期待.ContainsKey(l_鍵), l_表.Has(l_鍵));
            }
        }

        /// <summary>
        /// 配列が無くても、出現数は 0 になる
        /// </summary>
        [Fact]
        public void V_配列が無ければ出現数は0()
        {
            var l_表 = new 配列のkmer表([], 21, C_スレッド数);
            Assert.Equal(0, l_表.Get_出現数(UInt128.One));
            Assert.False(l_表.Has(UInt128.One));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion
    }
}
