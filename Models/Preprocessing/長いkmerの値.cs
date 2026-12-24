namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 128 bit 2 語に右詰めした k-mer (65 &lt;= k &lt;= 128)、塩基の並びの順に比べる
    /// </summary>
    /// <param name="A_上位"></param>
    /// <param name="A_下位"></param>
    internal readonly record struct 長いkmerの値(UInt128 A_上位, UInt128 A_下位) : IComparable<長いkmerの値>
    {
        #region 公開メソッド

        /// <summary>
        /// 塩基の並びの順に比べる
        /// </summary>
        /// <param name="p_相手"></param>
        /// <returns></returns>
        public int CompareTo(長いkmerの値 p_相手)
        {
            var l_上位の比較 = this.A_上位.CompareTo(p_相手.A_上位);
            return l_上位の比較 != 0 ? l_上位の比較 : this.A_下位.CompareTo(p_相手.A_下位);
        }

        #endregion
    }
}
