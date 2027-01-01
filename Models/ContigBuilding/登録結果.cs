namespace Tsumiki.Models.ContigBuilding
{
    /// <summary>
    /// unitig の k-mer を表に 1 件入れた結果
    /// </summary>
    internal enum 登録結果
    {
        /// <summary>
        /// 同じ k-mer があり、何も変えなかった
        /// </summary>
        そのまま,

        /// <summary>
        /// 新しく入れた
        /// </summary>
        新しい,

        /// <summary>
        /// 違う unitig に同じ k-mer があり、曖昧の印を付けた
        /// </summary>
        曖昧にした,

        /// <summary>
        /// 見てよい範囲に入れる所が無かった
        /// </summary>
        あふれた,
    }
}
