namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// ペア前処理 (オーバーラップ解析による アダプタ除去・相互訂正) 1 ファイル分の集計
    /// </summary>
    /// <param name="A_総ペア数"></param>
    /// <param name="A_アダプタ検出ペア数"></param>
    /// <param name="A_訂正塩基数"></param>
    /// <param name="A_総塩基数"></param>
    /// <param name="A_品質トリム塩基数"></param>
    /// <param name="A_品質トリム閾値"></param>
    /// <param name="A_polyGを削ったリード数">3' 末端の poly-G を削ったリードの数</param>
    /// <param name="A_polyGで削った塩基数">3' 末端の poly-G で削った塩基の数</param>
    /// <param name="A_アダプタの頭1">読み抜けの尾から学んだ、リード 1 のアダプタの頭、学べなければ null</param>
    /// <param name="A_アダプタの頭2">読み抜けの尾から学んだ、リード 2 のアダプタの頭、学べなければ null</param>
    /// <param name="A_アダプタで切ったリード数">学んだアダプタの頭で切ったリードの数</param>
    internal readonly record struct 前処理統計(int A_総ペア数, int A_アダプタ検出ペア数, int A_訂正塩基数, long A_総塩基数 = 0L, long A_品質トリム塩基数 = 0L, int A_品質トリム閾値 = 0, int A_polyGを削ったリード数 = 0, long A_polyGで削った塩基数 = 0L, string? A_アダプタの頭1 = null, string? A_アダプタの頭2 = null, int A_アダプタで切ったリード数 = 0);
}
