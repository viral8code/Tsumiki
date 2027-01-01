namespace Tsumiki.Models.Mapping
{
    /// <summary>
    /// 帯つきの整列をせずに分かったこと
    /// </summary>
    internal enum 整列の見分け
    {
        /// <summary>
        /// 整列しなければ分からない
        /// </summary>
        整列が要る,

        /// <summary>
        /// 候補の対角線の上の、挿入も欠失も無い形になる
        /// </summary>
        対角線のまま,

        /// <summary>
        /// 損失が上限を超える
        /// </summary>
        届かない,
    }
}
