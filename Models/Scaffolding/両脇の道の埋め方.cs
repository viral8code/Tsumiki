namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 1 つの N の列の、両脇のリードの道による埋め方 (FlankReadPathFiller)<br/>
    /// 左の片の末尾を A_左の削り、右の片の先頭を A_右の削り だけ除き、間に A_頭・N の列・A_尾 を置く
    /// </summary>
    /// <param name="A_左の削り">左の片の末尾から除く長さ</param>
    /// <param name="A_頭">左の片に続ける配列</param>
    /// <param name="A_Nの数">残す N の数、丸ごと埋めるなら 0</param>
    /// <param name="A_尾">右の片の前に置く配列</param>
    /// <param name="A_右の削り">右の片の先頭から除く長さ</param>
    /// <param name="A_Is長さが決まる">残す N の数が、どの道でも同じ長さから決まったか</param>
    internal readonly record struct 両脇の道の埋め方(int A_左の削り, string A_頭, int A_Nの数, string A_尾, int A_右の削り, bool A_Is長さが決まる);
}
