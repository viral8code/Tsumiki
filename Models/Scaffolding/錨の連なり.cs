namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// ほかの k の配列と最終配列の両方で、1 塩基ずつ並んで続く錨
    /// </summary>
    /// <param name="A_位置">最初の錨の、最終配列と同じ向きにしたほかの k の配列での位置</param>
    /// <param name="A_配列番号">最終配列の番号</param>
    /// <param name="A_最終の位置">最初の錨の、最終配列での位置</param>
    /// <param name="A_数">並ぶ錨の数</param>
    internal readonly record struct 錨の連なり(int A_位置, int A_配列番号, int A_最終の位置, int A_数);
}
