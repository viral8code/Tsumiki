namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 並びの塩基を 1 つずつ足して、k-mer の正規形を求める
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    internal interface I束のkmer転がし<T>
        where T : unmanaged
    {
        /// <summary>
        /// k に合わせて用意する
        /// </summary>
        /// <param name="p_k長">k 長</param>
        void V_用意(int p_k長);

        /// <summary>
        /// 末尾に 1 塩基を足す
        /// </summary>
        /// <param name="p_値">塩基の 2 bit 値</param>
        void V_追加(ulong p_値);

        /// <summary>
        /// 今の k-mer と逆相補のうち、塩基の並びで小さい方
        /// </summary>
        /// <returns></returns>
        T Get_正規形();

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        static abstract ulong Get_ハッシュ(T p_鍵);

        /// <summary>
        /// 鍵を、右詰めの 128 bit 2 語に直す
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        static abstract (UInt128 A_上位, UInt128 A_下位) Get_値(T p_鍵);
    }
}
