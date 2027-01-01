using System.Runtime.CompilerServices;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 2 語に載る k-mer の鍵 (33 &lt;= k &lt;= 64)
    /// </summary>
    /// <param name="A_1">先頭の 32 塩基</param>
    /// <param name="A_2">残りの塩基</param>
    internal readonly record struct 束の鍵_中(ulong A_1, ulong A_2) : I束の鍵<束の鍵_中>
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
        public static 束の鍵_中 Get_鍵(ReadOnlySpan<ulong> p_語, int p_位置, ulong p_先頭の語, int p_k長)
        {
            return new 束の鍵_中(p_先頭の語, 詰めた塩基.Get_32塩基(p_語, p_位置 + 32) & (ulong.MaxValue << (128 - (2 * p_k長))));
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ulong Get_ハッシュ()
        {
            return 束の表_大.Get_ハッシュ([this.A_1, this.A_2]);
        }

        /// <summary>
        /// 右詰めの 128 bit 2 語に直した値
        /// </summary>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        public (UInt128 A_上位, UInt128 A_下位) Get_値(int p_k長)
        {
            return (UInt128.Zero, new UInt128(this.A_1, this.A_2) >> (128 - (2 * p_k長)));
        }

        /// <summary>
        /// 塩基の並びの順で比べる
        /// </summary>
        /// <param name="p_相手"></param>
        /// <returns></returns>
        public int CompareTo(束の鍵_中 p_相手)
        {
            return this.A_1 != p_相手.A_1 ? this.A_1.CompareTo(p_相手.A_1) : this.A_2.CompareTo(p_相手.A_2);
        }

        #endregion
    }
}
