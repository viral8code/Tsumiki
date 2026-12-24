namespace Tsumiki.Utilities
{
    /// <summary>
    /// 件の番号の鍵を書き、出現回数を返す処理
    /// </summary>
    /// <param name="p_番号">件の番号</param>
    /// <param name="p_書く先">鍵のバイト列</param>
    /// <returns>出現回数</returns>
    internal delegate uint 件を書く処理(int p_番号, Span<byte> p_書く先);
}
