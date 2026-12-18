namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// FASTQ の 1 リード
    /// </summary>
    internal class リードデータ
    {
        #region プロパティ

        /// <summary>
        /// リード ID
        /// </summary>
        public required string A_ID { get; set; }

        /// <summary>
        /// 塩基 ID の列 (ACGT 以外は無効な塩基の値)
        /// </summary>
        public byte[]? A_塩基列 { get; set; }

        /// <summary>
        /// 生リード
        /// </summary>
        public required string A_生リード { get; set; }

        /// <summary>
        /// クオリティ
        /// </summary>
        public required string A_クオリティ { get; set; }

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) リードを FASTQ の 4 行として返す
        /// </summary>
        /// <returns></returns>
        public override string ToString()
        {
            return $"""

                ID      : {this.A_ID}
                read    : {this.A_生リード}
                quality : {this.A_クオリティ}

                """;
        }

        #endregion
    }
}
