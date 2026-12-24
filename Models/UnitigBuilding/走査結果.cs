namespace Tsumiki.Models.UnitigBuilding
{
    /// <summary>
    /// 開始 k-mer から walk して組み上げた unitig
    /// </summary>
    /// <param name="A_配列">組み上がった配列</param>
    /// <param name="A_平均カバレッジ">配列の k-mer の出現回数の平均</param>
    internal readonly record struct 走査結果(string A_配列, double A_平均カバレッジ);
}
