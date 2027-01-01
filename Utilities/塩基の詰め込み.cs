using System.Buffers;
using System.Runtime.InteropServices;
using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// A・C・G・T だけの配列を、先頭の塩基を上位にして 1 塩基 2 bit で語に詰め、好きな位置から語を取り出す
    /// </summary>
    internal static class 塩基の詰め込み
    {
        #region 定数

        /// <summary>
        /// 1 語に詰める塩基の数
        /// </summary>
        public const int C_語の塩基数 = 32;

        /// <summary>
        /// 並べて置いた 4 文字のそれぞれから、下の 2 bit を取り出す桁
        /// </summary>
        private const ulong C_四文字の2bit = 0x0003_0003_0003_0003UL;

        /// <summary>
        /// 並べて置いた 4 文字のそれぞれから、いちばん下の 1 bit を取り出す桁
        /// </summary>
        private const ulong C_四文字の1bit = 0x0001_0001_0001_0001UL;

        /// <summary>
        /// 16 bit おきの 2 bit 4 つを、先頭の文字を上位にして 48 bit 目から並べる乗数
        /// </summary>
        private const ulong C_四文字を寄せる乗数 = (1UL << 54) | (1UL << 36) | (1UL << 18) | 1UL;

        #endregion

        #region プライベート変数

        /// <summary>
        /// 詰められる文字
        /// </summary>
        private static readonly SearchValues<char> _塩基の文字 = SearchValues.Create("ACGT");

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 詰められる配列か (A・C・G・T だけか)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns></returns>
        public static bool Is詰められる(ReadOnlySpan<char> p_配列)
        {
            return !p_配列.ContainsAnyExcept(_塩基の文字);
        }

        /// <summary>
        /// 位置から先で、詰められる文字が初めて続く範囲
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">探し始める位置</param>
        /// <returns>範囲の始まりと長さ (無ければ長さ 0)</returns>
        public static (int A_開始, int A_長さ) Get_詰められる範囲(ReadOnlySpan<char> p_配列, int p_位置)
        {
            var l_手前 = p_配列[p_位置..].IndexOfAny(_塩基の文字);
            if (l_手前 < 0)
            {
                return (p_配列.Length, 0);
            }

            var l_長さ = p_配列[(p_位置 + l_手前)..].IndexOfAnyExcept(_塩基の文字);
            return (p_位置 + l_手前, l_長さ < 0 ? p_配列.Length - p_位置 - l_手前 : l_長さ);
        }

        /// <summary>
        /// 詰めた語を置くのに要る語数 (どの位置からも語を取り出せるように、後ろに余りを 1 語置く)
        /// </summary>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns></returns>
        public static int Get_語数(int p_長さ)
        {
            return (p_長さ / C_語の塩基数) + 2;
        }

        /// <summary>
        /// 配列を詰める
        /// </summary>
        /// <param name="p_配列">A・C・G・T だけの配列</param>
        /// <param name="p_書く先">詰めた語の書く先 (余りの桁と語は 0 にする)</param>
        public static void V_詰める(ReadOnlySpan<char> p_配列, Span<ulong> p_書く先)
        {
            p_書く先.Clear();
            var l_四文字群 = MemoryMarshal.Cast<char, ulong>(p_配列);
            for (var l_番号 = 0; l_番号 < l_四文字群.Length; l_番号++)
            {
                p_書く先[l_番号 >> 3] |= Get_詰めた四文字(l_四文字群[l_番号]) << (56 - ((l_番号 & 7) << 3));
            }

            for (var l_位置 = l_四文字群.Length << 2; l_位置 < p_配列.Length; l_位置++)
            {
                p_書く先[l_位置 >> 5] |= (Util.Get_塩基ID(p_配列[l_位置]) - 1UL) << ((31 ^ (l_位置 & 31)) << 1);
            }
        }

        /// <summary>
        /// 位置から始まる 32 塩基を 1 語で取り出す (配列の終わりを越えた桁は 0)
        /// </summary>
        /// <param name="p_詰めた語群">V_詰める で詰めた語</param>
        /// <param name="p_位置">始まりの位置</param>
        /// <returns>先頭の塩基を上位にした語</returns>
        public static ulong Get_語(ReadOnlySpan<ulong> p_詰めた語群, int p_位置)
        {
            var l_ずれ = (p_位置 & 31) << 1;
            return (p_詰めた語群[p_位置 >> 5] << l_ずれ) | (p_詰めた語群[(p_位置 >> 5) + 1] >> 1 >> (63 - l_ずれ));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 並べて置いた A・C・G・T の 4 文字を、先頭を上位にして 8 bit に詰める
        /// </summary>
        /// <param name="p_四文字">4 文字をそのまま読んだ値</param>
        /// <returns>1 塩基 2 bit の値</returns>
        private static ulong Get_詰めた四文字(ulong p_四文字)
        {
            var l_値 = (p_四文字 >> 1) & C_四文字の2bit;
            l_値 ^= (l_値 >> 1) & C_四文字の1bit;
            return (l_値 * C_四文字を寄せる乗数) >> 48;
        }

        #endregion
    }
}
