using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 塩基の文字と塩基 ID を、16 塩基ずつまとめて変換する (1 塩基ずつの Util と同じ値を返す)
    /// </summary>
    internal static class 塩基の変換
    {
        #region 定数

        /// <summary>
        /// 16 bit の文字ごとに 1 を置いた値
        /// </summary>
        private const ulong C_文字ごとの1 = 0x0001_0001_0001_0001UL;

        /// <summary>
        /// 4 文字それぞれの 2 bit を、先の文字ほど上の桁にして 1 バイトに集める乗数
        /// </summary>
        private const ulong C_集める乗数 = (1UL << 54) | (1UL << 36) | (1UL << 18) | 1UL;

        /// <summary>
        /// 1 バイトに詰める塩基数
        /// </summary>
        private const int C_一度に詰める塩基数 = 4;

        /// <summary>
        /// 大文字の ACGT を互いに分ける下の桁
        /// </summary>
        private const byte C_下の4桁 = 0x0F;

        /// <summary>
        /// 文字の下 4 桁から、その桁になる塩基の文字を引く表 (塩基にならない桁は、その桁を持たない値)
        /// </summary>
        private static readonly Vector128<byte> C_桁ごとの文字 = Vector128.Create(byte.MaxValue, (byte)'A', byte.MaxValue, (byte)'C', (byte)'T', byte.MaxValue, byte.MaxValue, (byte)'G', byte.MaxValue, byte.MaxValue, byte.MaxValue, byte.MaxValue, byte.MaxValue, byte.MaxValue, byte.MaxValue, 0);

        /// <summary>
        /// 文字の下 4 桁から塩基 ID を引く表
        /// </summary>
        private static readonly Vector128<byte> C_桁ごとのID = Vector128.Create(0, Consts.塩基ID.A, 0, Consts.塩基ID.C, Consts.塩基ID.T, 0, 0, Consts.塩基ID.G, 0, 0, 0, 0, 0, 0, 0, 0);

        /// <summary>
        /// 塩基 ID から文字を引く表 (塩基でない ID は N)
        /// </summary>
        private static readonly Vector128<byte> C_IDごとの文字 = Vector128.Create((byte)'N', (byte)'A', (byte)'C', (byte)'G', (byte)'T', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N', (byte)'N');

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 塩基の文字の並びを、新しい塩基 ID の列にして返す
        /// </summary>
        /// <param name="p_配列">塩基の文字の並び</param>
        /// <returns>塩基 ID の列、大文字の ACGT でない文字は無効な塩基</returns>
        public static byte[] Get_塩基ID列(ReadOnlySpan<char> p_配列)
        {
            var l_結果 = GC.AllocateUninitializedArray<byte>(p_配列.Length);
            V_変換_塩基ID列(p_配列, l_結果);
            return l_結果;
        }

        /// <summary>
        /// 塩基の文字の並びを塩基 ID の列に変換する
        /// </summary>
        /// <param name="p_配列">塩基の文字の並び</param>
        /// <param name="p_塩基ID列">書く先 (文字と同じ長さ)</param>
        public static void V_変換_塩基ID列(ReadOnlySpan<char> p_配列, Span<byte> p_塩基ID列)
        {
            var l_位置 = 0;
            if (Vector128.IsHardwareAccelerated)
            {
                ref var l_r_文字 = ref Unsafe.As<char, ushort>(ref MemoryMarshal.GetReference(p_配列));
                ref var l_r_ID = ref MemoryMarshal.GetReference(p_塩基ID列);
                for (; l_位置 <= p_配列.Length - Vector128<byte>.Count; l_位置 += Vector128<byte>.Count)
                {
                    var l_文字 = Vector128.NarrowWithSaturation(Vector128.LoadUnsafe(ref l_r_文字, (nuint)l_位置), Vector128.LoadUnsafe(ref l_r_文字, (nuint)(l_位置 + Vector128<ushort>.Count)));
                    var l_桁 = l_文字 & Vector128.Create(C_下の4桁);
                    Vector128.ConditionalSelect(Vector128.Equals(Vector128.Shuffle(C_桁ごとの文字, l_桁), l_文字), Vector128.Shuffle(C_桁ごとのID, l_桁), Vector128.Create(Consts.無効な塩基)).StoreUnsafe(ref l_r_ID, (nuint)l_位置);
                }
            }

            for (; l_位置 < p_配列.Length; l_位置++)
            {
                p_塩基ID列[l_位置] = Util.Get_塩基ID(p_配列[l_位置]);
            }
        }

        /// <summary>
        /// 大文字の ACGT だけの並びを、1 バイトに 4 塩基ずつ先の塩基を上の桁にして詰める
        /// </summary>
        /// <param name="p_配列">大文字の ACGT だけの並び</param>
        /// <param name="p_詰め">書く先 (塩基数を 4 で割って切り上げた長さ)、余る桁は 0</param>
        public static void V_詰める_バイト列(ReadOnlySpan<char> p_配列, Span<byte> p_詰め)
        {
            var l_四文字群 = MemoryMarshal.Cast<char, ulong>(p_配列);
            for (var l_番号 = 0; l_番号 < l_四文字群.Length; l_番号++)
            {
                p_詰め[l_番号] = Get_詰めた4塩基(l_四文字群[l_番号]);
            }

            var l_端数 = p_配列[(l_四文字群.Length * C_一度に詰める塩基数)..];
            if (l_端数.Length > 0)
            {
                Span<char> l_四文字 = ['A', 'A', 'A', 'A'];
                l_端数.CopyTo(l_四文字);
                p_詰め[l_四文字群.Length] = Get_詰めた4塩基(MemoryMarshal.Cast<char, ulong>(l_四文字)[0]);
            }
        }

        /// <summary>
        /// 塩基 ID の列を塩基の文字列にして返す
        /// </summary>
        /// <param name="p_塩基ID列">塩基 ID の列</param>
        /// <returns>塩基の文字列、塩基でない ID は N</returns>
        public static string Get_文字列(byte[] p_塩基ID列)
        {
            return string.Create(p_塩基ID列.Length, p_塩基ID列, static (l_文字列, l_ID列) =>
            {
                var l_位置 = 0;
                if (Vector128.IsHardwareAccelerated)
                {
                    ref var l_r_文字 = ref Unsafe.As<char, ushort>(ref MemoryMarshal.GetReference(l_文字列));
                    ref var l_r_ID = ref MemoryMarshal.GetArrayDataReference(l_ID列);
                    for (; l_位置 <= l_文字列.Length - Vector128<byte>.Count; l_位置 += Vector128<byte>.Count)
                    {
                        var l_ID = Vector128.LoadUnsafe(ref l_r_ID, (nuint)l_位置);
                        var (l_前, l_後) = Vector128.Widen(Vector128.Shuffle(C_IDごとの文字, Vector128.Min(l_ID, Vector128.Create(C_下の4桁))));
                        l_前.StoreUnsafe(ref l_r_文字, (nuint)l_位置);
                        l_後.StoreUnsafe(ref l_r_文字, (nuint)(l_位置 + Vector128<ushort>.Count));
                    }
                }

                for (; l_位置 < l_文字列.Length; l_位置++)
                {
                    l_文字列[l_位置] = Util.Get_塩基文字(l_ID列[l_位置]);
                }
            });
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 並べて置いた 4 文字を 1 バイトに詰める
        /// </summary>
        /// <param name="p_四文字">大文字の ACGT の 4 文字</param>
        /// <returns>先の文字を上の桁にした 4 塩基</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static byte Get_詰めた4塩基(ulong p_四文字)
        {
            var l_下の桁 = ((p_四文字 >> 1) ^ (p_四文字 >> 2)) & C_文字ごとの1;
            var l_上の桁 = (p_四文字 >> 2) & C_文字ごとの1;
            return (byte)((((l_上の桁 << 1) | l_下の桁) * C_集める乗数) >> 48);
        }

        #endregion
    }
}
