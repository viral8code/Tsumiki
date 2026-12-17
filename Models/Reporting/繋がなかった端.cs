namespace Tsumiki.Models.Reporting
{
    /// <summary>
    /// 最終の配列で、端どうしが完全に重なるのに繋がなかった 1 組か、相手の分かれる 1 つの端の記録
    /// </summary>
    /// <param name="A_種類">別の配列どうしか、同じ配列の末尾と先頭か、相手の分かれる端か</param>
    /// <param name="A_端a">末尾の側の端 (例: SCAFFOLD4:tail)。a の末尾の先に b の先頭が続く向き。分かれる端では、その端</param>
    /// <param name="A_端b">先頭の側の端 (例: SCAFFOLD5:head。分かれる端では null)</param>
    /// <param name="A_重なり">完全に一致する重なりの長さ (bp。分かれる端では null)</param>
    /// <param name="A_理由">繋がなかった理由</param>
    /// <param name="A_続く数">重なりを越えて b のとおりに続くリードの本数 (確かめなければ null)</param>
    /// <param name="A_別へ続く数">重なりを越えて別の続きへ行くリードの本数 (確かめなければ null)</param>
    /// <param name="A_深さa">a の配列の深さの、全体に対する比 (数えられなければ null)</param>
    /// <param name="A_深さb">b の配列の深さの、全体に対する比 (数えられなければ null)</param>
    /// <param name="A_ほかの相手">a か b の端に完全に重なる、ほかの配列の端 (分かれる端では、その端に重なるすべての端)</param>
    internal readonly record struct 繋がなかった端(繋がなかった端の種類 A_種類, string A_端a, string? A_端b, int? A_重なり, 繋がなかった理由 A_理由, int? A_続く数, int? A_別へ続く数, double? A_深さa, double? A_深さb, IReadOnlyList<重なる相手> A_ほかの相手);
}
