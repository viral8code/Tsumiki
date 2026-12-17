namespace Tsumiki.Models.Reporting
{
    /// <summary>
    /// 繋がなかった端の組の区分
    /// </summary>
    internal enum 繋がなかった端の種類
    {
        /// <summary>
        /// 別の配列の端どうしが完全に重なる
        /// </summary>
        別の配列,

        /// <summary>
        /// 同じ配列の末尾と先頭が完全に重なる (閉じなかった環の候補)
        /// </summary>
        同じ配列,

        /// <summary>
        /// 1 つの端に、500 bp 以上の配列の端が 2 つ以上完全に重なる (相手が一意でない)
        /// </summary>
        分かれる端,
    }
}
