using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// k が 128 を超える k-mer の前後を、詰めた語の並びのまま辿るための作業域 (スレッドごとに 1 つ)
    /// </summary>
    internal sealed class 大きいkの作業域
    {
        #region 内部変数

        /// <summary>
        /// 塩基数
        /// </summary>
        private readonly int _長さ;

        /// <summary>
        /// 語数
        /// </summary>
        private readonly int _語数;

        /// <summary>
        /// 最後の語のうち、塩基の入る桁のマスク
        /// </summary>
        private readonly ulong _末尾マスク;

        #endregion

        #region プロパティ

        /// <summary>
        /// 読み込んだ k-mer の語の並び
        /// </summary>
        public ulong[] A_順 { get; }

        /// <summary>
        /// 読み込んだ k-mer の逆相補の語の並び
        /// </summary>
        public ulong[] A_逆 { get; }

        /// <summary>
        /// 調べる隣の k-mer の語の並び
        /// </summary>
        public ulong[] A_候補 { get; }

        /// <summary>
        /// 調べる隣の k-mer の逆相補の語の並び
        /// </summary>
        public ulong[] A_候補の逆 { get; }

        /// <summary>
        /// 唯一の予測元の語の並び
        /// </summary>
        public ulong[] A_予測元 { get; }

        /// <summary>
        /// 唯一の予測元の逆相補の語の並び
        /// </summary>
        public ulong[] A_予測元の逆 { get; }

        #endregion

        #region コンストラクタ

        /// <summary>
        /// k に見合う語の並びを用意する
        /// </summary>
        /// <param name="p_長さ">塩基数 (128 を超える)</param>
        public 大きいkの作業域(int p_長さ)
        {
            this._長さ = p_長さ;
            this._語数 = (p_長さ + 31) >> 5;
            var l_最後の語の塩基数 = p_長さ - ((this._語数 - 1) << 5);
            this._末尾マスク = l_最後の語の塩基数 == 32 ? ulong.MaxValue : ~(ulong.MaxValue >> (2 * l_最後の語の塩基数));
            this.A_順 = new ulong[this._語数];
            this.A_逆 = new ulong[this._語数];
            this.A_候補 = new ulong[this._語数];
            this.A_候補の逆 = new ulong[this._語数];
            this.A_予測元 = new ulong[this._語数];
            this.A_予測元の逆 = new ulong[this._語数];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer の語の並びと、その逆相補を読み込む
        /// </summary>
        /// <param name="p_キー">k-mer</param>
        public void V_読込(KmerKey p_キー)
        {
            for (var l_語 = 0; l_語 < this._語数; l_語++)
            {
                this.A_順[l_語] = p_キー.Get_語(l_語);
            }

            Array.Clear(this.A_逆);
            for (var l_内側の位置 = 0; l_内側の位置 < this._長さ; l_内側の位置++)
            {
                var l_塩基 = (this.A_順[l_内側の位置 >> 5] >> ((31 ^ (l_内側の位置 & 31)) << 1)) & 3UL;
                var l_位置 = this._長さ - 1 - l_内側の位置;
                this.A_逆[l_位置 >> 5] |= (3UL - l_塩基) << ((31 ^ (l_位置 & 31)) << 1);
            }
        }

        /// <summary>
        /// 先頭に 1 塩基を足し、末尾の 1 塩基を捨てた並びを書く
        /// </summary>
        /// <param name="p_元">元の語の並び</param>
        /// <param name="p_塩基">足す塩基の 2 bit 値</param>
        /// <param name="p_先">書く先 (元とは別の並び)</param>
        public void V_前へ足す(ulong[] p_元, int p_塩基, ulong[] p_先)
        {
            p_先[0] = (p_元[0] >> 2) | ((ulong)p_塩基 << 62);
            for (var l_語 = 1; l_語 < this._語数; l_語++)
            {
                p_先[l_語] = (p_元[l_語] >> 2) | (p_元[l_語 - 1] << 62);
            }

            p_先[this._語数 - 1] &= this._末尾マスク;
        }

        /// <summary>
        /// 先頭の 1 塩基を捨て、末尾に 1 塩基を足した並びを書く
        /// </summary>
        /// <param name="p_元">元の語の並び</param>
        /// <param name="p_塩基">足す塩基の 2 bit 値</param>
        /// <param name="p_先">書く先 (元とは別の並び)</param>
        public void V_後ろへ足す(ulong[] p_元, int p_塩基, ulong[] p_先)
        {
            for (var l_語 = 0; l_語 < this._語数 - 1; l_語++)
            {
                p_先[l_語] = (p_元[l_語] << 2) | (p_元[l_語 + 1] >> 62);
            }

            p_先[this._語数 - 1] = p_元[this._語数 - 1] << 2;
            var l_末尾 = this._長さ - 1;
            p_先[l_末尾 >> 5] |= (ulong)p_塩基 << ((31 ^ (l_末尾 & 31)) << 1);
        }

        /// <summary>
        /// 末尾に 1 塩基を足した k-mer とその逆相補を、候補に書く
        /// </summary>
        /// <param name="p_順">元の k-mer</param>
        /// <param name="p_逆">その逆相補</param>
        /// <param name="p_値">足す塩基の 2 bit 値</param>
        public void V_書く_後ろの候補(ulong[] p_順, ulong[] p_逆, int p_値)
        {
            this.V_後ろへ足す(p_順, p_値, this.A_候補);
            this.V_前へ足す(p_逆, 3 - p_値, this.A_候補の逆);
        }

        /// <summary>
        /// 先頭に 1 塩基を足した k-mer とその逆相補を、候補に書く
        /// </summary>
        /// <param name="p_順">元の k-mer</param>
        /// <param name="p_逆">その逆相補</param>
        /// <param name="p_値">足す塩基の 2 bit 値</param>
        public void V_書く_前の候補(ulong[] p_順, ulong[] p_逆, int p_値)
        {
            this.V_前へ足す(p_順, p_値, this.A_候補);
            this.V_後ろへ足す(p_逆, 3 - p_値, this.A_候補の逆);
        }

        /// <summary>
        /// 候補の正規形を、引くだけに使う鍵にする
        /// </summary>
        /// <returns>候補の並びを指す鍵 (次に候補を書くまで使える)</returns>
        public KmerKey Get_候補の鍵()
        {
            return this.Get_小さい方の鍵(this.A_候補, this.A_候補の逆);
        }

        /// <summary>
        /// 候補が正規形の向きか (逆相補と同じときも true)
        /// </summary>
        /// <returns></returns>
        public bool Is候補が正規()
        {
            return this.A_候補.AsSpan().SequenceCompareTo(this.A_候補の逆) <= 0;
        }

        /// <summary>
        /// 2 つの並びのうち塩基の並びで小さい方を、引くだけに使う鍵にする (KmerKey.Get_正規形 と同じ選び方、並びはそのまま使うので登録には使わない)
        /// </summary>
        /// <param name="p_順">比べる並び</param>
        /// <param name="p_逆">比べる並び</param>
        /// <returns>小さい方の並びを指す鍵</returns>
        public KmerKey Get_小さい方の鍵(ulong[] p_順, ulong[] p_逆)
        {
            for (var l_語 = 0; l_語 < this._語数; l_語++)
            {
                if (p_順[l_語] != p_逆[l_語])
                {
                    return new KmerKey(this._長さ, p_順[l_語] < p_逆[l_語] ? p_順 : p_逆);
                }
            }

            return new KmerKey(this._長さ, p_順);
        }

        #endregion
    }
}
