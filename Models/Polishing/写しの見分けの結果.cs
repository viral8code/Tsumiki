namespace Tsumiki.Models.Polishing
{
    /// <summary>
    /// ポリッシュの書き換えの候補 1 つについて、別の写しのリードとみて書き換えを止めるかの結果
    /// </summary>
    /// <param name="A_Is止める">書き換えを止めるか</param>
    /// <param name="A_揃わない候補の位置">止める条件を満たしたが、今の塩基のリードに連れた違いがあって止めなかった連れた候補の位置。無ければ -1</param>
    internal readonly record struct 写しの見分けの結果(bool A_Is止める, int A_揃わない候補の位置);
}
