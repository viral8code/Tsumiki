namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 最終配列の端の、リードに無い形を削った結果の統計 (UnsupportedEndTrimmer)
    /// </summary>
    /// <param name="A_調べた端の数">調べた端の数 (環状の配列と窓より短い配列を除く配列ごとに 2)</param>
    /// <param name="A_削った端の数">削った端の数 (配列ごと除いた配列の端を含む)</param>
    /// <param name="A_削った長さ">削った長さの合計 (配列ごと除いた配列は長さ全部、bp)</param>
    /// <param name="A_除いた数">残りがリード長未満になるので配列ごと除いた数</param>
    /// <param name="A_Nで削らなかった数">削る所に A・C・G・T のほかがあるので削らなかった端の数</param>
    internal readonly record struct 端を削った統計(int A_調べた端の数, int A_削った端の数, int A_削った長さ, int A_除いた数, int A_Nで削らなかった数);
}
