using System.Buffers.Binary;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 2 bit / 塩基で語に詰めた並び (先頭の塩基が語の上位) と、塩基ごとの印 (先頭の塩基が語の上位) の読み書き
    /// </summary>
    internal static class 詰めた塩基
    {
        #region 定数

        /// <summary>
        /// 4 文字の 16 bit ごとの 1
        /// </summary>
        private const ulong C_文字ごとの1 = 0x0001_0001_0001_0001UL;

        /// <summary>
        /// 4 文字の 16 bit ごとの最上位
        /// </summary>
        private const ulong C_文字ごとの最上位 = 0x8000_8000_8000_8000UL;

        /// <summary>
        /// 16 bit ごとの 2 bit の値を、初めの文字が上位の 8 bit に集める乗数 (積の 48 桁目から読む)
        /// </summary>
        private const ulong C_集める乗数 = (1UL << 54) | (1UL << 36) | (1UL << 18) | 1UL;

        /// <summary>
        /// 一度に見る文字の数
        /// </summary>
        private const int C_一度に見る文字数 = 4;

        /// <summary>
        /// 2 bit の下の桁が立つ塩基の、A との文字の差
        /// </summary>
        private const ulong C_下の桁の差 = 'C' - 'A';

        /// <summary>
        /// 2 bit の上の桁が立つ塩基の、A との文字の差
        /// </summary>
        private const ulong C_上の桁の差 = 'G' - 'A';

        /// <summary>
        /// 両方の桁が立つ塩基の、2 つの差の和との差
        /// </summary>
        private const ulong C_両方の桁の差 = 'T' - 'A' - C_下の桁の差 - C_上の桁の差;

        /// <summary>
        /// 並びの後ろに余分に置く語の数
        /// </summary>
        private const int C_余分の語数 = 4;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 並びを詰めるのに要る語の数 (終わりから 64 塩基先まで読める)
        /// </summary>
        /// <param name="p_塩基数"></param>
        /// <returns></returns>
        public static int Get_語数(int p_塩基数)
        {
            return (p_塩基数 >> 5) + C_余分の語数;
        }

        /// <summary>
        /// 塩基 ID 列を詰める
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_語">並びの書き込み先 (曖昧塩基は 0)、Get_語数 の長さ</param>
        /// <param name="p_曖昧">曖昧塩基の印の書き込み先 (終わりより後ろにも印を付ける)、Get_語数 の長さ</param>
        public static void V_詰める(ReadOnlySpan<byte> p_塩基列, Span<ulong> p_語, Span<ulong> p_曖昧)
        {
            V_用意_印(p_塩基列.Length, p_曖昧);
            var l_語 = 0UL;
            for (var l_位置 = 0; l_位置 < p_塩基列.Length; l_位置++)
            {
                var l_値 = p_塩基列[l_位置] - 1U;
                if (l_値 > 3U)
                {
                    l_値 = 0U;
                    V_付ける_印(p_曖昧, l_位置);
                }

                l_語 = (l_語 << 2) | l_値;
                if ((l_位置 & 31) == 31)
                {
                    p_語[l_位置 >> 5] = l_語;
                }
            }

            V_書く_終わり(p_塩基列.Length, l_語, p_語);
        }

        /// <summary>
        /// 塩基の文字と品質の並びを詰める
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ">品質の文字、空なら品質を見ない</param>
        /// <param name="p_品質下限">これより低い品質の塩基は、曖昧塩基と同じに扱う</param>
        /// <param name="p_語">並びの書き込み先 (曖昧塩基の所は決まらない)、Get_語数 の長さ</param>
        /// <param name="p_曖昧">曖昧塩基の印の書き込み先 (終わりより後ろにも印を付ける)、Get_語数 の長さ</param>
        /// <returns>曖昧塩基があれば true</returns>
        public static bool Has曖昧_詰める(ReadOnlySpan<char> p_配列, ReadOnlySpan<char> p_クオリティ, int p_品質下限, Span<ulong> p_語, Span<ulong> p_曖昧)
        {
            V_用意_印(p_配列.Length, p_曖昧);
            var l_Is品質も = !p_クオリティ.IsEmpty && p_品質下限 > 0;
            var l_下限 = (ulong)Math.Min(p_品質下限, short.MaxValue) * C_文字ごとの1;
            var l_四文字群 = MemoryMarshal.Cast<char, ulong>(p_配列);
            var l_四品質群 = l_Is品質も ? MemoryMarshal.Cast<char, ulong>(p_クオリティ) : [];
            var l_Has曖昧 = false;
            var l_語 = 0UL;
            for (var l_番号 = 0; l_番号 < l_四文字群.Length; l_番号++)
            {
                var l_文字 = l_四文字群[l_番号];
                var l_下の桁 = ((l_文字 >> 1) ^ (l_文字 >> 2)) & C_文字ごとの1;
                var l_上の桁 = (l_文字 >> 2) & C_文字ごとの1;
                var l_正しい文字 = ('A' * C_文字ごとの1) + (l_下の桁 * C_下の桁の差) + (l_上の桁 * C_上の桁の差) + ((l_下の桁 & l_上の桁) * C_両方の桁の差);
                l_語 = (l_語 << 8) | ((((l_上の桁 << 1) | l_下の桁) * C_集める乗数) >> 48 & 0xFFUL);
                if (l_文字 != l_正しい文字 || (l_Is品質も && ((((l_四品質群[l_番号] | C_文字ごとの最上位) - l_下限) & C_文字ごとの最上位) != C_文字ごとの最上位)))
                {
                    l_Has曖昧 |= Has曖昧_付ける_印(p_配列, l_Is品質も ? p_クオリティ : [], p_品質下限, l_番号 * C_一度に見る文字数, (l_番号 + 1) * C_一度に見る文字数, p_曖昧);
                }

                if ((l_番号 & 7) == 7)
                {
                    p_語[l_番号 >> 3] = l_語;
                }
            }

            var l_残りの始まり = l_四文字群.Length * C_一度に見る文字数;
            for (var l_位置 = l_残りの始まり; l_位置 < p_配列.Length; l_位置++)
            {
                l_語 = (l_語 << 2) | ((Util.Get_塩基ID(p_配列[l_位置]) - 1UL) & 3UL);
            }

            l_Has曖昧 |= Has曖昧_付ける_印(p_配列, l_Is品質も ? p_クオリティ : [], p_品質下限, l_残りの始まり, p_配列.Length, p_曖昧);
            V_書く_終わり(p_配列.Length, l_語, p_語);
            return l_Has曖昧;
        }

        /// <summary>
        /// 並びの逆相補を作る
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_塩基数"></param>
        /// <param name="p_逆相補">書き込み先、Get_語数 の長さ (終わりより後ろは決まらない)</param>
        public static void V_逆相補(ReadOnlySpan<ulong> p_語, int p_塩基数, Span<ulong> p_逆相補)
        {
            var l_残り = p_塩基数;
            for (var l_語番号 = 0; l_残り > 0; l_語番号++, l_残り -= 32)
            {
                p_逆相補[l_語番号] = Get_逆相補_32塩基(l_残り >= 32 ? Get_32塩基(p_語, l_残り - 32) : p_語[0] >> (64 - (2 * l_残り)));
            }
        }

        /// <summary>
        /// 並びの一部を、先頭の塩基が上位のバイト列に写す
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_開始">写す最初の塩基</param>
        /// <param name="p_塩基数"></param>
        /// <param name="p_書く先">p_塩基数 を 4 で割って切り上げた長さ (終わりの余った桁は決まらない)</param>
        public static void V_写す_バイト列(ReadOnlySpan<ulong> p_語, int p_開始, int p_塩基数, Span<byte> p_書く先)
        {
            for (; p_塩基数 > 32 - C_一度に見る文字数; p_塩基数 -= 32)
            {
                BinaryPrimitives.WriteUInt64BigEndian(p_書く先, Get_32塩基(p_語, p_開始));
                p_書く先 = p_書く先[sizeof(ulong)..];
                p_開始 += 32;
            }

            if (p_塩基数 <= 0)
            {
                return;
            }

            var l_残り = Get_32塩基(p_語, p_開始);
            for (var l_番号 = 0; l_番号 < p_書く先.Length; l_番号++)
            {
                p_書く先[l_番号] = (byte)(l_残り >> (56 - (8 * l_番号)));
            }
        }

        /// <summary>
        /// 先頭の塩基が上位のバイト列から並びを読む
        /// </summary>
        /// <param name="p_バイト列"></param>
        /// <param name="p_語">書き込み先 (バイト列の終わる語まで書く)</param>
        public static void V_読む_バイト列(ReadOnlySpan<byte> p_バイト列, Span<ulong> p_語)
        {
            var l_語番号 = 0;
            for (; p_バイト列.Length >= sizeof(ulong); p_バイト列 = p_バイト列[sizeof(ulong)..])
            {
                p_語[l_語番号++] = BinaryPrimitives.ReadUInt64BigEndian(p_バイト列);
            }

            var l_残り = 0UL;
            for (var l_番号 = 0; l_番号 < p_バイト列.Length; l_番号++)
            {
                l_残り |= (ulong)p_バイト列[l_番号] << (56 - (8 * l_番号));
            }

            p_語[l_語番号] = l_残り;
        }

        /// <summary>
        /// 1 塩基を置き換える
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_値">塩基の 2 bit 値</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static void V_置き換える(Span<ulong> p_語, int p_位置, ulong p_値)
        {
            var l_ずらし = 62 - ((p_位置 & 31) << 1);
            ref var l_r_語 = ref p_語[p_位置 >> 5];
            l_r_語 = (l_r_語 & ~(3UL << l_ずらし)) | (p_値 << l_ずらし);
        }

        /// <summary>
        /// 64 塩基ぶんの印
        /// </summary>
        /// <param name="p_印"></param>
        /// <param name="p_位置">最初の塩基</param>
        /// <returns>最初の塩基が最上位</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_64個の印(ReadOnlySpan<ulong> p_印, int p_位置)
        {
            var l_ずらし = p_位置 & 63;
            return (p_印[p_位置 >> 6] << l_ずらし) | ((p_印[(p_位置 >> 6) + 1] >> 1) >> (63 - l_ずらし));
        }

        /// <summary>
        /// 32 塩基ぶんの並び
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置">最初の塩基</param>
        /// <returns>最初の塩基が最上位</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_32塩基(ReadOnlySpan<ulong> p_語, int p_位置)
        {
            var l_ずらし = (p_位置 & 31) << 1;
            return (p_語[p_位置 >> 5] << l_ずらし) | ((p_語[(p_位置 >> 5) + 1] >> 1) >> (63 - l_ずらし));
        }

        /// <summary>
        /// 32 塩基の逆相補
        /// </summary>
        /// <param name="p_値"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_逆相補_32塩基(ulong p_値)
        {
            var l_値 = BinaryPrimitives.ReverseEndianness(~p_値);
            l_値 = ((l_値 >> 4) & 0x0F0F_0F0F_0F0F_0F0FUL) | ((l_値 & 0x0F0F_0F0F_0F0F_0F0FUL) << 4);
            return ((l_値 >> 2) & 0x3333_3333_3333_3333UL) | ((l_値 & 0x3333_3333_3333_3333UL) << 2);
        }

        /// <summary>
        /// 印の付いた次の塩基
        /// </summary>
        /// <param name="p_印">終わりより後ろにも印が付いた並び</param>
        /// <param name="p_位置">探し始める塩基</param>
        /// <param name="p_Is付いていない">印の付いていない塩基を探すか</param>
        /// <param name="p_終わり">並びの塩基数</param>
        /// <returns>無ければ p_終わり</returns>
        public static int Get_次の印(ReadOnlySpan<ulong> p_印, int p_位置, bool p_Is付いていない, int p_終わり)
        {
            while (p_位置 < p_終わり)
            {
                var l_印 = Get_64個の印(p_印, p_位置);
                var l_数 = BitOperations.LeadingZeroCount(p_Is付いていない ? ~l_印 : l_印);
                p_位置 += l_数;
                if (l_数 < 64)
                {
                    break;
                }
            }

            return Math.Min(p_位置, p_終わり);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 印を消し、終わりより後ろにだけ付ける
        /// </summary>
        /// <param name="p_塩基数"></param>
        /// <param name="p_印"></param>
        private static void V_用意_印(int p_塩基数, Span<ulong> p_印)
        {
            var l_終わりの語 = p_塩基数 >> 6;
            p_印[..l_終わりの語].Clear();
            p_印[l_終わりの語] = ulong.MaxValue >> (p_塩基数 & 63);
            p_印[(l_終わりの語 + 1)..].Fill(ulong.MaxValue);
        }

        /// <summary>
        /// 印を付ける
        /// </summary>
        /// <param name="p_印"></param>
        /// <param name="p_位置"></param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static void V_付ける_印(Span<ulong> p_印, int p_位置)
        {
            p_印[p_位置 >> 6] |= 1UL << (63 - (p_位置 & 63));
        }

        /// <summary>
        /// 範囲の塩基を 1 つずつ見て、曖昧塩基と品質の低い塩基に印を付ける
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ">空なら品質を見ない</param>
        /// <param name="p_品質下限"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">範囲の終わり (含まない)</param>
        /// <param name="p_印"></param>
        /// <returns>付けた印があれば true</returns>
        private static bool Has曖昧_付ける_印(ReadOnlySpan<char> p_配列, ReadOnlySpan<char> p_クオリティ, int p_品質下限, int p_開始, int p_終了, Span<ulong> p_印)
        {
            var l_Has曖昧 = false;
            for (var l_位置 = p_開始; l_位置 < p_終了; l_位置++)
            {
                if (Util.Get_塩基ID(p_配列[l_位置]) == Consts.無効な塩基 || (!p_クオリティ.IsEmpty && p_クオリティ[l_位置] < p_品質下限))
                {
                    V_付ける_印(p_印, l_位置);
                    l_Has曖昧 = true;
                }
            }

            return l_Has曖昧;
        }

        /// <summary>
        /// 32 塩基に満たない終わりの語を書き、後ろを 0 で埋める
        /// </summary>
        /// <param name="p_塩基数"></param>
        /// <param name="p_終わりの語">終わりの塩基が最下位</param>
        /// <param name="p_語"></param>
        private static void V_書く_終わり(int p_塩基数, ulong p_終わりの語, Span<ulong> p_語)
        {
            p_語[(p_塩基数 >> 5)..].Clear();
            if ((p_塩基数 & 31) != 0)
            {
                p_語[p_塩基数 >> 5] = p_終わりの語 << (64 - ((p_塩基数 & 31) << 1));
            }
        }

        #endregion
    }
}
