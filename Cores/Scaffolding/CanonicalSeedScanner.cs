namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列の A・C・G・T だけからなる種 (k-mer) の正準形を、先頭から順に取り出す
    /// </summary>
    /// <param name="p_配列">配列</param>
    /// <param name="p_種長">種の長さ (1 以上 31 以下)</param>
    internal ref struct CanonicalSeedScanner(ReadOnlySpan<char> p_配列, int p_種長)
    {
        #region 内部変数

        /// <summary>
        /// 配列
        /// </summary>
        private readonly ReadOnlySpan<char> _配列 = p_配列;

        /// <summary>
        /// 種の長さ
        /// </summary>
        private readonly int _種長 = p_種長;

        /// <summary>
        /// 種の値のマスク
        /// </summary>
        private readonly ulong _マスク = (1UL << (2 * p_種長)) - 1UL;

        /// <summary>
        /// 順向きの値
        /// </summary>
        private ulong _順;

        /// <summary>
        /// 逆相補の値
        /// </summary>
        private ulong _逆;

        /// <summary>
        /// 続いている塩基の数
        /// </summary>
        private int _連続;

        /// <summary>
        /// 次に読む位置
        /// </summary>
        private int _位置;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 次の種の正準形を取り出す
        /// </summary>
        /// <param name="p_正準">種の正準形</param>
        /// <returns>配列の終わりまで無ければ false</returns>
        public bool Is成功_次(out ulong p_正準)
        {
            while (this._位置 < this._配列.Length)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(this._配列[this._位置++]);
                if (l_値 < 0)
                {
                    this._連続 = 0;
                    continue;
                }

                this._順 = ((this._順 << 2) | (uint)l_値) & this._マスク;
                this._逆 = (this._逆 >> 2) | ((ulong)(3 - l_値) << (2 * (this._種長 - 1)));
                this._連続++;
                if (this._連続 >= this._種長)
                {
                    p_正準 = Math.Min(this._順, this._逆);
                    return true;
                }
            }

            p_正準 = 0UL;
            return false;
        }

        #endregion
    }
}
