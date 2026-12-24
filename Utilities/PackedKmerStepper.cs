using Tsumiki.Models.UnitigBuilding;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 詰めた値の k-mer の前後に 1 塩基ずつ足す (k &lt;= 128)
    /// </summary>
    /// <param name="p_k長">k 長</param>
    internal sealed class PackedKmerStepper(int p_k長)
    {
        #region 内部変数

        /// <summary>
        /// 下位の 128 bit に残す桁
        /// </summary>
        private readonly UInt128 _下位マスク = p_k長 >= 64 ? UInt128.MaxValue : (UInt128.One << (2 * p_k長)) - UInt128.One;

        /// <summary>
        /// 上位の 128 bit に残す桁 (k &lt;= 64 なら 0)
        /// </summary>
        private readonly UInt128 _上位マスク = p_k長 <= 64 ? UInt128.Zero : p_k長 >= 128 ? UInt128.MaxValue : (UInt128.One << ((2 * p_k長) - 128)) - UInt128.One;

        /// <summary>
        /// 先頭の塩基が下位にあるか
        /// </summary>
        private readonly bool _Is先頭が下位 = p_k長 <= 64;

        /// <summary>
        /// 先頭の塩基の、下位か上位の中での桁
        /// </summary>
        private readonly int _先頭の桁 = p_k長 <= 64 ? 2 * (p_k長 - 1) : (2 * (p_k長 - 1)) - 128;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 詰めた値から、逆相補と組にした状態を作る
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns></returns>
        public 長状態 Get_状態(UInt128 p_上位, UInt128 p_下位)
        {
            if (this._Is先頭が下位)
            {
                return new 長状態(UInt128.Zero, p_下位, UInt128.Zero, TrustedKmerIndex.Get_逆相補_中(p_下位, p_k長));
            }

            var (l_逆上, l_逆下) = TrustedKmerIndex.Get_逆相補_長((p_上位, p_下位), p_k長);
            return new 長状態(p_上位, p_下位, l_逆上, l_逆下);
        }

        /// <summary>
        /// 塩基 ID 列から、逆相補と組にした状態を作る
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns></returns>
        public 長状態 Get_状態(ReadOnlySpan<byte> p_kmer)
        {
            var l_状態 = default(長状態);
            foreach (var l_塩基ID in p_kmer)
            {
                l_状態 = this.Get_後ろへ足した(l_状態, l_塩基ID - 1);
            }

            return l_状態;
        }

        /// <summary>
        /// 末尾に 1 塩基を足し、先頭の 1 塩基を捨てる
        /// </summary>
        /// <param name="p_状態"></param>
        /// <param name="p_値">足す塩基の 2 bit 値</param>
        /// <returns></returns>
        public 長状態 Get_後ろへ足した(長状態 p_状態, int p_値)
        {
            var (l_逆上, l_逆下) = this.Get_前へ足した値(p_状態.A_逆上, p_状態.A_逆下, 3 - p_値);
            return new 長状態(((p_状態.A_順上 << 2) | (p_状態.A_順下 >> 126)) & this._上位マスク, ((p_状態.A_順下 << 2) | (UInt128)p_値) & this._下位マスク, l_逆上, l_逆下);
        }

        /// <summary>
        /// 先頭に 1 塩基を足し、末尾の 1 塩基を捨てる
        /// </summary>
        /// <param name="p_状態"></param>
        /// <param name="p_値">足す塩基の 2 bit 値</param>
        /// <returns></returns>
        public 長状態 Get_前へ足した(長状態 p_状態, int p_値)
        {
            var (l_順上, l_順下) = this.Get_前へ足した値(p_状態.A_順上, p_状態.A_順下, p_値);
            return new 長状態(l_順上, l_順下, ((p_状態.A_逆上 << 2) | (p_状態.A_逆下 >> 126)) & this._上位マスク, ((p_状態.A_逆下 << 2) | (UInt128)(3 - p_値)) & this._下位マスク);
        }

        /// <summary>
        /// 先頭の塩基の 2 bit 値
        /// </summary>
        /// <param name="p_状態"></param>
        /// <returns></returns>
        public int Get_先頭の値(長状態 p_状態)
        {
            return (int)(uint)(((this._Is先頭が下位 ? p_状態.A_順下 : p_状態.A_順上) >> this._先頭の桁) & 3);
        }

        /// <summary>
        /// 末尾の塩基の 2 bit 値
        /// </summary>
        /// <param name="p_状態"></param>
        /// <returns></returns>
        public static int Get_末尾の値(長状態 p_状態)
        {
            return (int)(uint)(p_状態.A_順下 & 3);
        }

        /// <summary>
        /// 今の向きが正規形か (逆相補と同じときも true)
        /// </summary>
        /// <param name="p_状態"></param>
        /// <returns></returns>
        public static bool Is順が正規(長状態 p_状態)
        {
            return p_状態.A_順上 < p_状態.A_逆上 || (p_状態.A_順上 == p_状態.A_逆上 && p_状態.A_順下 <= p_状態.A_逆下);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 詰めた値の先頭に 1 塩基を足し、末尾の 1 塩基を捨てる
        /// </summary>
        /// <param name="p_上位"></param>
        /// <param name="p_下位"></param>
        /// <param name="p_値">足す塩基の 2 bit 値</param>
        /// <returns></returns>
        private (UInt128 A_上位, UInt128 A_下位) Get_前へ足した値(UInt128 p_上位, UInt128 p_下位, int p_値)
        {
            var l_先頭 = (UInt128)p_値 << this._先頭の桁;
            return this._Is先頭が下位 ? (UInt128.Zero, (p_下位 >> 2) | l_先頭) : ((p_上位 >> 2) | l_先頭, (p_下位 >> 2) | (p_上位 << 126));
        }

        #endregion
    }
}
