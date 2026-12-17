namespace Tsumiki.Models.Reporting
{
    /// <summary>
    /// 端に完全に重なる、ほかの配列の端
    /// </summary>
    /// <param name="A_端">配列 ID と端 (例: SCAFFOLD2:head)</param>
    /// <param name="A_深さ">その配列の深さの、全体に対する比 (数えられなければ null)</param>
    internal readonly record struct 重なる相手(string A_端, double? A_深さ);
}
