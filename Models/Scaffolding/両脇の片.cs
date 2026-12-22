namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 1 つの N の列と、その両脇の片 (FlankReadPathFiller)
    /// </summary>
    /// <param name="A_配列番号">配列の番号</param>
    /// <param name="A_列番号">配列の中での N の列の番号</param>
    /// <param name="A_始め">N の列の始まり</param>
    /// <param name="A_終わり">N の列の終わり (含まない)</param>
    /// <param name="A_左">N の列の手前の片 (上限の長さまで)</param>
    /// <param name="A_右">N の列のあとの片 (上限の長さまで)</param>
    internal sealed record 両脇の片(int A_配列番号, int A_列番号, int A_始め, int A_終わり, string A_左, string A_右);
}
