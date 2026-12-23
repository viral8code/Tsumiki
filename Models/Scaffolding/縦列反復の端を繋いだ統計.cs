namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 縦列反復などで切れた両端を長さ不明のギャップで繋いだ結果の統計 (TandemEndJoiner)
    /// </summary>
    /// <param name="A_対象の端数">辿った端の数</param>
    /// <param name="A_候補の組数">互いに相手の端だけに届き、繋ぐと決めた組の数</param>
    /// <param name="A_繋いだ組数">繋いだ組の数</param>
    /// <param name="A_輪の無い組数">候補の組のうち、辿った範囲に輪が無い組の数</param>
    /// <param name="A_深い組数">どちらかの配列が反復ほど深いので繋がなかった組の数</param>
    /// <param name="A_食い違う組数">k-mer の長さによって端の相手が違うので繋がなかった組の数</param>
    /// <param name="A_辿ったk長群">辿った k-mer の長さ</param>
    internal readonly record struct 縦列反復の端を繋いだ統計(int A_対象の端数, int A_候補の組数, int A_繋いだ組数, int A_輪の無い組数, int A_深い組数, int A_食い違う組数, IReadOnlyList<int> A_辿ったk長群);
}
