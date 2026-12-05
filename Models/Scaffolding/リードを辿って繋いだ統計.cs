namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 配列の端どうしを、リードの k-mer を 1 塩基ずつ辿った道で繋いだ結果の統計 (ReadWalkJoiner)<br/>
    /// 理由ごとの数は、どれも端 (向き付きの頂点) の数
    /// </summary>
    /// <param name="A_対象の端数">辿った端の数</param>
    /// <param name="A_着いた端数">ほかの端にただ 1 本の道で着いた端の数</param>
    /// <param name="A_繋いだ組数">逆から辿っても同じ形で戻り、繋いだ組の数</param>
    /// <param name="A_Nにした塩基数">繋いだ道のうち、含む k-mer がどれもリードに 1 本しかないので N にした塩基の数</param>
    /// <param name="A_端がリードに無い数">端の k-mer がリードに 2 本以上ない端の数</param>
    /// <param name="A_道が無い数">ほかの端に着く道が無い端の数</param>
    /// <param name="A_道が2本以上の数">ほかの端に着く道が 2 本以上ある端の数</param>
    /// <param name="A_ある配列に入った数">辿った k-mer が配列群のほかの所に出た端の数</param>
    /// <param name="A_作り物の連なりの数">同じ塩基が長く続く k-mer に入った端の数</param>
    /// <param name="A_打ち切りの数">進めた回数が上限を超えた端の数</param>
    /// <param name="A_戻らない数">着いた端から逆に辿ると同じ形で戻らない端の数</param>
    /// <param name="A_外した短い配列数">繋いだ道に k-mer がすべて入ったので外した、対象の最短長未満の配列の数</param>
    internal readonly record struct リードを辿って繋いだ統計(int A_対象の端数, int A_着いた端数, int A_繋いだ組数, int A_Nにした塩基数, int A_端がリードに無い数, int A_道が無い数, int A_道が2本以上の数, int A_ある配列に入った数, int A_作り物の連なりの数, int A_打ち切りの数, int A_戻らない数, int A_外した短い配列数);
}
