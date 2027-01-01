using System.Runtime.CompilerServices;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 4 語に載る k-mer の鍵 (65 &lt;= k &lt;= 128)
    /// </summary>
    /// <param name="A_1">先頭の 32 塩基</param>
    /// <param name="A_2">33 塩基目からの 32 塩基</param>
    /// <param name="A_3">65 塩基目からの 32 塩基 (足りない所は 0)</param>
    /// <param name="A_4">97 塩基目からの 32 塩基 (足りない所は 0)</param>
    internal readonly record struct 束の鍵_長(ulong A_1, ulong A_2, ulong A_3, ulong A_4) : I束の鍵<束の鍵_長>
    {
        #region 公開メソッド

        /// <summary>
        /// 詰めた並びから鍵を取り出す
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_先頭の語"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static 束の鍵_長 Get_鍵(ReadOnlySpan<ulong> p_語, int p_位置, ulong p_先頭の語, int p_k長)
        {
            var l_2語目 = 詰めた塩基.Get_32塩基(p_語, p_位置 + 32);
            var l_3語目 = 詰めた塩基.Get_32塩基(p_語, p_位置 + 64);
            return p_k長 <= 96
                ? new 束の鍵_長(p_先頭の語, l_2語目, l_3語目 & (ulong.MaxValue << (192 - (2 * p_k長))), 0UL)
                : new 束の鍵_長(p_先頭の語, l_2語目, l_3語目, 詰めた塩基.Get_32塩基(p_語, p_位置 + 96) & (ulong.MaxValue << (256 - (2 * p_k長))));
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ulong Get_ハッシュ()
        {
            return 束の表_大.Get_ハッシュ([this.A_1, this.A_2, this.A_3, this.A_4]);
        }

        /// <summary>
        /// 右詰めの 128 bit 2 語に直した値
        /// </summary>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        public (UInt128 A_上位, UInt128 A_下位) Get_値(int p_k長)
        {
            var l_上位 = new UInt128(this.A_1, this.A_2);
            var l_下位 = new UInt128(this.A_3, this.A_4);
            var l_ずらし = 256 - (2 * p_k長);
            return l_ずらし == 0 ? (l_上位, l_下位) : (l_上位 >> l_ずらし, (l_下位 >> l_ずらし) | (l_上位 << (128 - l_ずらし)));
        }

        /// <summary>
        /// 塩基の並びの順で比べる
        /// </summary>
        /// <param name="p_相手"></param>
        /// <returns></returns>
        public int CompareTo(束の鍵_長 p_相手)
        {
            return this.A_1 != p_相手.A_1 ? this.A_1.CompareTo(p_相手.A_1)
                : this.A_2 != p_相手.A_2 ? this.A_2.CompareTo(p_相手.A_2)
                : this.A_3 != p_相手.A_3 ? this.A_3.CompareTo(p_相手.A_3)
                : this.A_4.CompareTo(p_相手.A_4);
        }

        #endregion
    }
}
