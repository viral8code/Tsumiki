using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 64 bit に詰めた k-mer を転がす (k &lt;= 32)
    /// </summary>
    internal struct 束のkmer転がし_小 : I束のkmer転がし<ulong>
    {
        #region 内部変数

        /// <summary>
        /// 今の k-mer
        /// </summary>
        private ulong _順;

        /// <summary>
        /// 今の k-mer の逆相補
        /// </summary>
        private ulong _逆;

        /// <summary>
        /// 使う桁
        /// </summary>
        private ulong _マスク;

        /// <summary>
        /// 先頭の塩基の桁
        /// </summary>
        private int _先頭の桁;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k に合わせて用意する
        /// </summary>
        /// <param name="p_k長">k 長</param>
        public void V_用意(int p_k長)
        {
            this._マスク = ulong.MaxValue >> (64 - (2 * p_k長));
            this._先頭の桁 = 2 * (p_k長 - 1);
        }

        /// <summary>
        /// 末尾に 1 塩基を足す
        /// </summary>
        /// <param name="p_値">塩基の 2 bit 値</param>
        public void V_追加(ulong p_値)
        {
            this._順 = ((this._順 << 2) | p_値) & this._マスク;
            this._逆 = (this._逆 >> 2) | ((p_値 ^ 3UL) << this._先頭の桁);
        }

        /// <summary>
        /// 今の k-mer と逆相補のうち、塩基の並びで小さい方
        /// </summary>
        /// <returns></returns>
        public readonly ulong Get_正規形()
        {
            return Math.Min(this._順, this._逆);
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        public static ulong Get_ハッシュ(ulong p_鍵)
        {
            return ブルームフィルタ.Get_混合(p_鍵);
        }

        /// <summary>
        /// 鍵を、右詰めの 128 bit 2 語に直す
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        public static (UInt128 A_上位, UInt128 A_下位) Get_値(ulong p_鍵)
        {
            return (UInt128.Zero, p_鍵);
        }

        #endregion
    }
}
