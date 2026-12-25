namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 残った N の列を、両脇のリードの道で埋めた結果の統計 (FlankReadPathFiller)、数はどれも N の列の数
    /// </summary>
    /// <param name="A_対象数">N の列の数</param>
    /// <param name="A_埋めた数">ただ 1 本の道で丸ごと埋めた数</param>
    /// <param name="A_一部を埋めた数">どの道にも共通の頭と尾だけを埋めた数</param>
    /// <param name="A_確かな塩基だけの数">1 回だけの k-mer も使って長さを合わせ、確かな塩基だけを書いた数</param>
    /// <param name="A_道が無い数">端の k-mer がリードに無いか、道が無い数</param>
    /// <param name="A_道が多い数">道が多すぎて数えきれないか、共通の所が無い数</param>
    /// <param name="A_食い違う数">埋めた形と食い違うリードのほうが多くて埋めなかった数</param>
    internal readonly record struct 両脇の道で埋めた統計(int A_対象数, int A_埋めた数, int A_一部を埋めた数, int A_確かな塩基だけの数, int A_道が無い数, int A_道が多い数, int A_食い違う数);
}
