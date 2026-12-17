namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer と出現回数の 1 件の書き方 (パック済みの k-mer のあとに、出現回数を 7 ビットずつの可変長で置く)
    /// </summary>
    internal static class エントリ書式
    {
        #region 定数

        /// <summary>
        /// 出現回数の最大のバイト数 (64 ビットを 7 ビットずつ置く)
        /// </summary>
        public const int C_回数の最大バイト数 = 10;

        /// <summary>
        /// 1 バイトに置く値のビット数
        /// </summary>
        private const int C_1バイトのビット数 = 7;

        /// <summary>
        /// 続きのバイトがあることを示すビット
        /// </summary>
        private const byte C_続きのビット = 0x80;

        /// <summary>
        /// 1 バイトに置く値の部分
        /// </summary>
        private const byte C_値の部分 = 0x7F;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer と出現回数の 1 件を書く
        /// </summary>
        /// <param name="p_書き込み">書き込み先</param>
        /// <param name="p_キー">パック済みの k-mer</param>
        /// <param name="p_出現回数">出現回数</param>
        public static void V_書込(Stream p_書き込み, ReadOnlySpan<byte> p_キー, ulong p_出現回数)
        {
            Span<byte> l_件 = stackalloc byte[p_キー.Length + C_回数の最大バイト数];
            p_キー.CopyTo(l_件);
            var l_長さ = p_キー.Length;
            var l_残り = p_出現回数;
            while (l_残り > C_値の部分)
            {
                l_件[l_長さ++] = (byte)((l_残り & C_値の部分) | C_続きのビット);
                l_残り >>= C_1バイトのビット数;
            }

            l_件[l_長さ++] = (byte)l_残り;
            p_書き込み.Write(l_件[..l_長さ]);
        }

        /// <summary>
        /// 出現回数を先頭から読む
        /// </summary>
        /// <param name="p_バイト列">出現回数から始まるバイト列</param>
        /// <param name="p_出現回数">読んだ出現回数 (読めなければ 0)</param>
        /// <returns>読んだバイト数 (バイト列の中で終わらなければ 0)</returns>
        public static int Get_回数の長さ(ReadOnlySpan<byte> p_バイト列, out ulong p_出現回数)
        {
            p_出現回数 = 0UL;
            var l_上限 = Math.Min(p_バイト列.Length, C_回数の最大バイト数);
            for (var l_インデックス = 0; l_インデックス < l_上限; l_インデックス++)
            {
                p_出現回数 |= (ulong)(p_バイト列[l_インデックス] & C_値の部分) << (C_1バイトのビット数 * l_インデックス);
                if ((p_バイト列[l_インデックス] & C_続きのビット) == 0)
                {
                    return l_インデックス + 1;
                }
            }

            p_出現回数 = 0UL;
            return 0;
        }

        #endregion
    }
}
