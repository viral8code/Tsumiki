namespace Tsumiki.Models.Evaluation
{
    /// <summary>
    /// 継ぎ目の候補に付けた、繋ぐ相手を誤っている確率
    /// </summary>
    /// <param name="A_候補"></param>
    /// <param name="A_組">較正に使った組</param>
    /// <param name="A_誤りの確率">水準を合わせた、出力する確率</param>
    /// <param name="A_水準を合わせる前の確率">組ごとの較正だけを当てた確率</param>
    internal readonly record struct 継ぎ目の評価(継ぎ目候補 A_候補, 継ぎ目の組 A_組, double A_誤りの確率, double A_水準を合わせる前の確率);
}
