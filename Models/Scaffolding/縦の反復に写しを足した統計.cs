namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 最終配列の縦の反復に写しを足した結果の統計 (TandemCopyAdder)<br/>
    /// 数はどれも反復の数 (足した長さだけ bp)
    /// </summary>
    /// <param name="A_反復の数">見つけた縦の反復の数 (周期の約数の周期で見つかったものを除いたあと)</param>
    /// <param name="A_写しが少ない数">写しが 2 つに満たないので候補にしなかった数</param>
    /// <param name="A_位相がそろう数">長さが窓長 + 周期 − 1 以上で、写しを足した形にしか無い窓が無いので候補にしなかった数</param>
    /// <param name="A_単純な配列の数">周期 10 bp 以下の繰り返しが 9 割以上一致するので候補にしなかった数</param>
    /// <param name="A_片が短い数">両脇の片のどちらかが窓長 − 1 より短いので候補にしなかった数</param>
    /// <param name="A_候補の数">写しを足すかを確かめた数</param>
    /// <param name="A_足した数">写しを足した数</param>
    /// <param name="A_足した長さ">足した写しの長さの合計 (bp)</param>
    /// <param name="A_決まらない数">決め手の窓はあったが、それをすべて含む足し方が無いので足さなかった数</param>
    /// <param name="A_近すぎる数">足す反復の片が、前にある足す反復の片と重なるので足さなかった数</param>
    internal readonly record struct 縦の反復に写しを足した統計(int A_反復の数, int A_写しが少ない数, int A_位相がそろう数, int A_単純な配列の数, int A_片が短い数, int A_候補の数, int A_足した数, int A_足した長さ, int A_決まらない数, int A_近すぎる数);
}
