namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 1 つの N の列を両脇のリードの道で見た結果 (FlankReadPathFiller)
    /// </summary>
    internal enum 両脇の道の判定
    {
        /// <summary>
        /// ただ 1 本の道で丸ごと埋める
        /// </summary>
        埋めた,

        /// <summary>
        /// どの道にも共通の頭と尾だけを埋める
        /// </summary>
        一部を埋めた,

        /// <summary>
        /// 端の k-mer がリードに無いか、道が無い
        /// </summary>
        道が無い,

        /// <summary>
        /// 道が多すぎて数えきれないか、共通の所が無い
        /// </summary>
        道が多い,

        /// <summary>
        /// 埋めた形と食い違うリードのほうが多い
        /// </summary>
        食い違う
    }
}
