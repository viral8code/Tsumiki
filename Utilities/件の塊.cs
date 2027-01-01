namespace Tsumiki.Utilities
{
    /// <summary>
    /// 決まった語数の件を、広げ直さずに足していく入れ物
    /// </summary>
    /// <param name="p_幅">1 件の語数</param>
    internal sealed class 件の塊(int p_幅)
    {
        #region 定数

        /// <summary>
        /// 1 つの塊に入れる件数
        /// </summary>
        private const int C_塊の件数 = 1 << 13;

        #endregion

        #region 内部変数

        /// <summary>
        /// 使っている塊の語数
        /// </summary>
        private int _語数 = C_塊の件数 * p_幅;

        /// <summary>
        /// 塊の並び
        /// </summary>
        private readonly List<ulong[]> _塊群 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 足した件数
        /// </summary>
        public long A_件数 => this._塊群.Count == 0 ? 0L : ((this._塊群.Count - 1L) * C_塊の件数) + (this._語数 / p_幅);

        /// <summary>
        /// 足した順の塊と、それぞれの使っている語数
        /// </summary>
        public IEnumerable<(ulong[]? A_塊, int A_語数)> A_塊群 => this._塊群.Select((x, i) => ((ulong[]?)x, i == this._塊群.Count - 1 ? this._語数 : x.Length));

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 1 件を足し、その置き場所を返す
        /// </summary>
        /// <returns>0 で埋まった、1 件の語数の並び</returns>
        public Span<ulong> Get_次の件()
        {
            if (this._語数 == C_塊の件数 * p_幅)
            {
                this._塊群.Add(new ulong[C_塊の件数 * p_幅]);
                this._語数 = 0;
            }

            this._語数 += p_幅;
            return this._塊群[^1].AsSpan(this._語数 - p_幅, p_幅);
        }

        #endregion
    }
}
