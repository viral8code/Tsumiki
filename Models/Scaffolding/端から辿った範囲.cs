namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 配列の端からリードの k-mer を辿って届いた範囲 (TandemEndJoiner)
    /// </summary>
    /// <param name="A_届いた頂点">届いた、ただ 1 つのほかの頂点</param>
    /// <param name="Has輪">辿った範囲に輪があるか</param>
    /// <param name="A_kmer群">辿った向き付きの k-mer</param>
    internal sealed record 端から辿った範囲(int A_届いた頂点, bool Has輪, IReadOnlyCollection<string> A_kmer群);
}
