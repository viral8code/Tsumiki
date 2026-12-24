using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 128 bit 2 語に詰めた k-mer を転がす (65 &lt;= k &lt;= 128)
    /// </summary>
    internal struct 束のkmer転がし_長 : I束のkmer転がし<長いkmerの値>
    {
        #region 内部変数

        /// <summary>
        /// 今の k-mer
        /// </summary>
        private 長いkmerの値 _順;

        /// <summary>
        /// 今の k-mer の逆相補
        /// </summary>
        private 長いkmerの値 _逆;

        /// <summary>
        /// 上位の 128 bit で使う桁
        /// </summary>
        private UInt128 _上位マスク;

        /// <summary>
        /// 先頭の塩基の、上位の中での桁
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
            this._上位マスク = UInt128.MaxValue >> (256 - (2 * p_k長));
            this._先頭の桁 = (2 * (p_k長 - 1)) - 128;
        }

        /// <summary>
        /// 末尾に 1 塩基を足す
        /// </summary>
        /// <param name="p_値">塩基の 2 bit 値</param>
        public void V_追加(ulong p_値)
        {
            this._順 = new 長いkmerの値(((this._順.A_上位 << 2) | (this._順.A_下位 >> 126)) & this._上位マスク, (this._順.A_下位 << 2) | p_値);
            this._逆 = new 長いkmerの値((this._逆.A_上位 >> 2) | ((UInt128)(p_値 ^ 3UL) << this._先頭の桁), (this._逆.A_下位 >> 2) | (this._逆.A_上位 << 126));
        }

        /// <summary>
        /// 今の k-mer と逆相補のうち、塩基の並びで小さい方
        /// </summary>
        /// <returns></returns>
        public readonly 長いkmerの値 Get_正規形()
        {
            return this._順.CompareTo(this._逆) <= 0 ? this._順 : this._逆;
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        public static ulong Get_ハッシュ(長いkmerの値 p_鍵)
        {
            return ブルームフィルタ.Get_ハッシュ(p_鍵.A_下位 ^ ブルームフィルタ.Get_ハッシュ(p_鍵.A_上位));
        }

        /// <summary>
        /// 鍵を、右詰めの 128 bit 2 語に直す
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        public static (UInt128 A_上位, UInt128 A_下位) Get_値(長いkmerの値 p_鍵)
        {
            return (p_鍵.A_上位, p_鍵.A_下位);
        }

        #endregion
    }
}
