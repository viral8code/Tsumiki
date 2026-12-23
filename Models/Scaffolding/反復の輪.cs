namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 1 本の配列の両端が同じ反復に入る形 (手前 → 反復 → 間 → 反復 → 先)<br/>
    /// 値はどれも向き付きの頂点の番号 (配列 i の順向きが 2i、逆相補が 2i+1)
    /// </summary>
    /// <param name="A_反復">2 回通る反復の頂点</param>
    /// <param name="A_手前">手前の配列の頂点</param>
    /// <param name="A_間">両端が反復に入る配列の頂点</param>
    /// <param name="A_先">先の配列の頂点</param>
    internal readonly record struct 反復の輪(int A_反復, int A_手前, int A_間, int A_先);
}
