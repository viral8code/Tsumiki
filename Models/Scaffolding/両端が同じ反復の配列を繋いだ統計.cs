namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 両端が同じ反復に入る配列を、反復の配列で前後と繋いだ結果の統計 (RepeatLoopJoiner)
    /// </summary>
    /// <param name="A_候補数">繋ぐと決めた反復の数</param>
    /// <param name="A_深い数">前後か間の配列が反復ほど深いので繋がなかった反復の数</param>
    /// <param name="A_浅い数">間の配列が周りより浅いので繋がなかった反復の数</param>
    /// <param name="A_繋いだ組数">繋いだ端の組の数 (反復 1 つにつき 2 組)</param>
    /// <param name="A_違う数">繋ぐと決めた反復のうち、2 コピーが違うので違う区間を N にした反復の数</param>
    internal readonly record struct 両端が同じ反復の配列を繋いだ統計(int A_候補数, int A_深い数, int A_浅い数, int A_繋いだ組数, int A_違う数);
}
