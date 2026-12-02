namespace Tsumiki.Models.Polishing
{
    /// <summary>
    /// ポリッシュが多数決で書き換えようとする 1 塩基
    /// </summary>
    /// <param name="A_配列番号">配列の番号</param>
    /// <param name="A_位置">配列上の位置 (0 始まり)</param>
    /// <param name="A_今の塩基">今の塩基</param>
    /// <param name="A_書き換える塩基">得票の最も多い塩基</param>
    /// <param name="A_深度">その位置に載ったリードの本数</param>
    /// <param name="A_得票">書き換える塩基の得票</param>
    /// <param name="A_Is票が割れた">書き換える塩基の得票が占有率の下限に届かない、票が割れた候補か (今の塩基のリードを別の写しとみたときだけ書き換える)</param>
    internal readonly record struct ポリッシュの書き換え候補(int A_配列番号, int A_位置, char A_今の塩基, char A_書き換える塩基, int A_深度, int A_得票, bool A_Is票が割れた = false);
}
