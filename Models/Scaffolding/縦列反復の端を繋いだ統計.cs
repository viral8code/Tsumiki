namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 縦列反復で切れた両端を長さ不明のギャップで繋いだ結果の統計 (TandemEndJoiner)
    /// </summary>
    /// <param name="A_対象の端数">辿った端の数</param>
    /// <param name="A_候補の組数">互いに相手の端だけに届き、辿った範囲に輪がある組の数</param>
    /// <param name="A_繋いだ組数">繋いだ組の数</param>
    /// <param name="A_輪の無い組数">互いに相手の端だけに届くが、輪が無いので繋がなかった組の数</param>
    internal readonly record struct 縦列反復の端を繋いだ統計(int A_対象の端数, int A_候補の組数, int A_繋いだ組数, int A_輪の無い組数);
}
