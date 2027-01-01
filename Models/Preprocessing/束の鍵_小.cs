using System.Runtime.CompilerServices;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 1 語に載る k-mer の鍵 (k &lt;= 32)
    /// </summary>
    /// <param name="A_語"></param>
    internal readonly record struct 束の鍵_小(ulong A_語) : I束の鍵<束の鍵_小>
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
        public static 束の鍵_小 Get_鍵(ReadOnlySpan<ulong> p_語, int p_位置, ulong p_先頭の語, int p_k長)
        {
            return new 束の鍵_小(p_先頭の語);
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ulong Get_ハッシュ()
        {
            return ブルームフィルタ.Get_混合(this.A_語);
        }

        /// <summary>
        /// 右詰めの 128 bit 2 語に直した値
        /// </summary>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        public (UInt128 A_上位, UInt128 A_下位) Get_値(int p_k長)
        {
            return (UInt128.Zero, this.A_語 >> (64 - (2 * p_k長)));
        }

        /// <summary>
        /// 塩基の並びの順で比べる
        /// </summary>
        /// <param name="p_相手"></param>
        /// <returns></returns>
        public int CompareTo(束の鍵_小 p_相手)
        {
            return this.A_語.CompareTo(p_相手.A_語);
        }

        #endregion
    }
}
