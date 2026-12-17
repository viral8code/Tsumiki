using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer を 2 bit へパックし、逆相補と比べて小さいほう (正規形) へ寄せる
    /// </summary>
    internal static class KmerPacking
    {
        #region 公開メソッド

        /// <summary>
        /// 配列の位置から k 塩基を 2 bit パックし、正規形を返す
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_開始位置">パックを始める位置</param>
        /// <param name="p_k長">パックする長さ</param>
        /// <param name="p_正規形">パックした正規形</param>
        /// <returns>曖昧塩基 (N など) を含む場合は false</returns>
        public static bool Is成功_正規化パック(string p_配列, int p_開始位置, int p_k長, out UInt128 p_正規形)
        {
            UInt128 l_順鎖 = 0;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[p_開始位置 + l_位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    p_正規形 = 0;
                    return false;
                }

                l_順鎖 = (l_順鎖 << 2) | (UInt128)(l_塩基ID - 1);
            }

            p_正規形 = Get_小さいほう(l_順鎖, p_k長);
            return true;
        }

        /// <summary>
        /// 塩基 ID 列を 2 bit パックし、正規形を返す
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列 (A = 1 .. T = 4)</param>
        /// <returns>パックした正規形</returns>
        public static UInt128 Get_正規化パック(ReadOnlySpan<byte> p_kmer)
        {
            UInt128 l_順鎖 = 0;
            foreach (var l_塩基ID in p_kmer)
            {
                l_順鎖 = (l_順鎖 << 2) | (UInt128)(l_塩基ID - 1);
            }

            return Get_小さいほう(l_順鎖, p_kmer.Length);
        }

        /// <summary>
        /// 長さに縛られない集計キー
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列 (A = 1 .. T = 4)</param>
        /// <returns>k &lt;= 64 ならパック済みの正規形そのもの、それを超えるなら正規形の 128 bit ハッシュ</returns>
        public static UInt128 Get_正規化キー(ReadOnlySpan<byte> p_kmer)
        {
            return p_kmer.Length <= 64 ? Get_正規化パック(p_kmer) : Get_正規化ハッシュ(p_kmer);
        }

        /// <summary>
        /// 配列の位置から k 塩基ぶんの集計キーを作る
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_開始位置">キーを作り始める位置</param>
        /// <param name="p_k長">キーにする長さ</param>
        /// <param name="p_キー">作った集計キー</param>
        /// <returns>曖昧塩基を含む場合は false</returns>
        public static bool Is成功_正規化キー(string p_配列, int p_開始位置, int p_k長, out UInt128 p_キー)
        {
            if (p_k長 <= 64)
            {
                return Is成功_正規化パック(p_配列, p_開始位置, p_k長, out p_キー);
            }

            var l_塩基列 = new byte[p_k長];
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[p_開始位置 + l_位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    p_キー = 0;
                    return false;
                }

                l_塩基列[l_位置] = l_塩基ID;
            }

            p_キー = Get_正規化ハッシュ(l_塩基列);
            return true;
        }

        /// <summary>
        /// 配列の位置から k 塩基を、正規化せず順鎖のまま 2 bit パックする
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_開始位置">パックを始める位置</param>
        /// <param name="p_k長">パックする長さ</param>
        /// <param name="p_順鎖">パックした順鎖の値</param>
        /// <returns>曖昧塩基を含む場合は false</returns>
        public static bool Is成功_パック(string p_配列, int p_開始位置, int p_k長, out UInt128 p_順鎖)
        {
            UInt128 l_順鎖 = 0;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[p_開始位置 + l_位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    p_順鎖 = 0;
                    return false;
                }

                l_順鎖 = (l_順鎖 << 2) | (UInt128)(l_塩基ID - 1);
            }

            p_順鎖 = l_順鎖;
            return true;
        }

        /// <summary>
        /// パック済みの値の逆相補を返す
        /// </summary>
        /// <param name="p_パック済み">パック済みの値</param>
        /// <param name="p_長さ">パックした塩基の数</param>
        /// <returns>逆相補をパックした値</returns>
        public static UInt128 Get_逆相補(UInt128 p_パック済み, int p_長さ)
        {
            var l_残り = p_パック済み;
            UInt128 l_逆相補 = 0;
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_コドン = l_残り & 3;
                l_逆相補 = (l_逆相補 << 2) | (l_コドン ^ 3);
                l_残り >>= 2;
            }

            return l_逆相補;
        }

        /// <summary>
        /// パック済みの値とその逆相補のうち小さいほうを返す
        /// </summary>
        /// <param name="p_パック済み">パック済みの値</param>
        /// <param name="p_長さ">パックした塩基の数</param>
        /// <returns>正規形</returns>
        public static UInt128 Get_小さいほう(UInt128 p_パック済み, int p_長さ)
        {
            var l_逆相補 = Get_逆相補(p_パック済み, p_長さ);
            return p_パック済み < l_逆相補 ? p_パック済み : l_逆相補;
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 正規形 (順鎖と逆相補のうち辞書順で小さいほう) を 64 bit へ畳む
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列 (A = 1 .. T = 4)</param>
        /// <returns>畳んだ値</returns>
        public static ulong Get_正規化ハッシュ_64(ReadOnlySpan<byte> p_kmer)
        {
            return p_kmer.Length <= 32 ? (ulong)Get_正規化パック(p_kmer) : (ulong)Get_正規化ハッシュ(p_kmer);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 正規形のバイト列を 128 bit へ畳む
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列 (A = 1 .. T = 4)</param>
        /// <returns>畳んだ値</returns>
        private static UInt128 Get_正規化ハッシュ(ReadOnlySpan<byte> p_kmer)
        {
            var l_Is順鎖最小 = Is順鎖最小(p_kmer);
            var l_上位 = 14_695_981_039_346_656_037UL;
            var l_下位 = 1_099_511_628_211UL;
            for (var l_kmerの位置 = 0; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                var l_塩基 = l_Is順鎖最小 ? p_kmer[l_kmerの位置] : (byte)(5 - p_kmer[p_kmer.Length - 1 - l_kmerの位置]);
                l_上位 = (l_上位 ^ l_塩基) * 1_099_511_628_211UL;
                l_下位 = (l_下位 ^ l_塩基) * 14_695_981_039_346_656_037UL;
            }

            return ((UInt128)l_上位 << 64) | l_下位;
        }

        /// <summary>
        /// 順鎖と逆相補を辞書順で比べる
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列 (A = 1 .. T = 4)</param>
        /// <returns>順鎖のほうが小さいか等しければ true</returns>
        private static bool Is順鎖最小(ReadOnlySpan<byte> p_kmer)
        {
            for (var l_kmerの位置 = 0; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                var l_逆 = (byte)(5 - p_kmer[p_kmer.Length - 1 - l_kmerの位置]);
                if (p_kmer[l_kmerの位置] != l_逆)
                {
                    return p_kmer[l_kmerの位置] < l_逆;
                }
            }

            return true;
        }

        #endregion
    }
}
