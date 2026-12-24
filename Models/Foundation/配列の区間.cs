namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// 配列の一覧の中の、1 本の配列の区間
    /// </summary>
    /// <param name="A_配列番号">一覧の中の番号</param>
    /// <param name="A_開始">区間の始まり</param>
    /// <param name="A_終了">区間の終わり (含まない)</param>
    internal readonly record struct 配列の区間(int A_配列番号, int A_開始, int A_終了);
}
