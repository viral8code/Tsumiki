namespace Tsumiki.Models.ContigBuilding
{
    /// <summary>
    /// unitig の k-mer の表の 1 件 (引くときに続けて読む値を並べて置く)
    /// </summary>
    /// <param name="p_ハッシュ">k-mer のハッシュ</param>
    /// <param name="p_番号">符号付きの unitig 番号 (0 は空き)</param>
    /// <param name="p_位置">開始位置 (最上位のビットは曖昧の印)</param>
    internal readonly struct Unitigkmerの件(int p_ハッシュ, int p_番号, int p_位置)
    {
        #region 定数

        /// <summary>
        /// 曖昧の印 (位置の最上位のビット)
        /// </summary>
        private const int C_曖昧の印 = int.MinValue;

        #endregion

        #region 内部変数

        /// <summary>
        /// 開始位置と曖昧の印
        /// </summary>
        private readonly int _印付きの位置 = p_位置;

        #endregion

        #region プロパティ

        /// <summary>
        /// k-mer のハッシュ
        /// </summary>
        public int A_ハッシュ { get; } = p_ハッシュ;

        /// <summary>
        /// 符号付きの unitig 番号 (0 は空き)
        /// </summary>
        public int A_番号 { get; } = p_番号;

        /// <summary>
        /// 開始位置
        /// </summary>
        public int A_位置 => this._印付きの位置 & ~C_曖昧の印;

        /// <summary>
        /// 違う unitig にも同じ k-mer があるか
        /// </summary>
        public bool A_Is曖昧 => (this._印付きの位置 & C_曖昧の印) != 0;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 曖昧の印を付けた件
        /// </summary>
        /// <returns></returns>
        public Unitigkmerの件 Get_曖昧にした件()
        {
            return new Unitigkmerの件(this.A_ハッシュ, this.A_番号, this._印付きの位置 | C_曖昧の印);
        }

        #endregion
    }
}
