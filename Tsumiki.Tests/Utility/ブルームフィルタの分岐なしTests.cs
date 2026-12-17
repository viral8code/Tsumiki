using System.Reflection;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// Bloom フィルタの判定を分岐なしにしても、ビットを 1 本ずつ見る判定と同じ答えを返すことの検証
    /// </summary>
    public class ブルームフィルタの分岐なしTests
    {
        #region 定数

        /// <summary>
        /// ビット列の欄の名前
        /// </summary>
        private const string C_ビット列の欄 = "_語";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 入れた値はすべて候補になり、ほかの値でもビットを 1 本ずつ見る判定と同じ
        /// </summary>
        /// <param name="p_件数">入れる件数</param>
        [Theory]
        [InlineData(10)]
        [InlineData(5_000)]
        [InlineData(200_000)]
        public void V_ビットを1本ずつ見る判定と同じ(int p_件数)
        {
            var l_乱数 = new Random(p_件数);
            var l_ふるい = new ブルームフィルタ(p_件数);
            var l_入れた値 = Enumerable.Range(0, p_件数).Select(_ => (ulong)l_乱数.NextInt64()).ToArray();
            foreach (var l_値 in l_入れた値)
            {
                l_ふるい.V_追加(l_値);
            }

            var l_語 = (ulong[])typeof(ブルームフィルタ).GetField(C_ビット列の欄, BindingFlags.NonPublic | BindingFlags.Instance)!.GetValue(l_ふるい)!;
            Assert.All(l_入れた値, x => Assert.True(l_ふるい.Has候補(x)));
            var l_候補の数 = 0;
            for (var l_インデックス = 0; l_インデックス < 300_000; l_インデックス++)
            {
                var l_値 = (ulong)l_乱数.NextInt64();
                var l_期待 = Has候補_1本ずつ(l_ふるい, l_語, l_値);
                Assert.Equal(l_期待, l_ふるい.Has候補(l_値));
                l_候補の数 += l_期待 ? 1 : 0;
            }

            Assert.True(l_候補の数 < 300_000);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ビットを 1 本ずつ見て、立っていないものがあればそこで偽を返す判定 (分岐なしにする前の形)
        /// </summary>
        /// <param name="p_ふるい">Bloom フィルタ</param>
        /// <param name="p_語">そのビット列</param>
        /// <param name="p_ハッシュ">調べる値のハッシュ</param>
        /// <returns>入っているかもしれなければ true</returns>
        private static bool Has候補_1本ずつ(ブルームフィルタ p_ふるい, ulong[] p_語, ulong p_ハッシュ)
        {
            var l_先頭 = p_ふるい.Get_ブロック先頭(p_ハッシュ);
            var l_ビット源 = ブルームフィルタ.Get_混合(p_ハッシュ);
            for (var l_インデックス = 0; l_インデックス < 6; l_インデックス++)
            {
                var l_ビット = (int)(l_ビット源 >> (9 * l_インデックス)) & 511;
                if ((p_語[l_先頭 + (l_ビット >> 6)] & (1UL << (l_ビット & 63))) == 0UL)
                {
                    return false;
                }
            }

            return true;
        }

        #endregion
    }
}
