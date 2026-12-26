namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 端と N の隣から G・C の連なりを外した結果
    /// </summary>
    /// <param name="A_所の数">外した所の数</param>
    /// <param name="A_長さ">外した長さの合計</param>
    internal readonly record struct 端の連なりを外した統計(int A_所の数, int A_長さ);
}
