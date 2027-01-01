namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 束ごとの表で数える k-mer の鍵 (正規形を左詰めにした語の並び、大きさの順は塩基の並びの順)
    /// </summary>
    /// <typeparam name="T">鍵</typeparam>
    internal interface I束の鍵<T> : IEquatable<T>, IComparable<T>
        where T : unmanaged
    {
        /// <summary>
        /// 詰めた並びから鍵を取り出す
        /// </summary>
        /// <param name="p_語">正規形の向きの並び</param>
        /// <param name="p_位置">k-mer の最初の塩基</param>
        /// <param name="p_先頭の語">最初の 32 塩基 (k が 32 より短ければ、あとは 0)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns></returns>
        static abstract T Get_鍵(ReadOnlySpan<ulong> p_語, int p_位置, ulong p_先頭の語, int p_k長);

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <returns></returns>
        ulong Get_ハッシュ();

        /// <summary>
        /// 右詰めの 128 bit 2 語に直した値
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns></returns>
        (UInt128 A_上位, UInt128 A_下位) Get_値(int p_k長);
    }
}
