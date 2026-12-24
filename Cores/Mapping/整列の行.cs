using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 帯つきの整列の 1 行を、複数のマスずつまとめて埋める
    /// </summary>
    /// <typeparam name="T">得点の型</typeparam>
    internal static class 整列の行<T>
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
    {
        #region 定数

        /// <summary>
        /// 経路の種別: リードと参照が対になる
        /// </summary>
        public const byte C_経路_対 = 0;

        /// <summary>
        /// 経路の種別: リードだけが進む
        /// </summary>
        public const byte C_経路_挿入 = 1;

        /// <summary>
        /// 経路の種別: 参照だけが進む
        /// </summary>
        public const byte C_経路_削除 = 2;

        /// <summary>
        /// 使わないマスの得点
        /// </summary>
        public static readonly T C_最小値 = T.MinValue / T.CreateTruncating(2);

        /// <summary>
        /// 後ろへ 1・2・4 マスずらす並べ替え
        /// </summary>
        private static readonly Vector128<byte>[] C_ずらす並べ替え = [.. new[] { 1, 2, 4 }.Select(Get_ずらす並べ替え)];

        /// <summary>
        /// 後ろへ 1・2・4 マスずらして空いたマスに置く、使わないマスの得点
        /// </summary>
        private static readonly Vector128<T>[] C_空いたマスの得点 = [.. new[] { 1, 2, 4 }.Select(Get_空いたマスの得点)];

        /// <summary>
        /// まとめたマスの前のマスから、削除を延ばして来るときの罰点
        /// </summary>
        private static readonly Vector128<T> C_前から延ばす罰点 = Get_前から延ばす罰点();

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 帯の中の 1 行の得点と経路を埋める
        /// </summary>
        /// <param name="p_塩基">この行のリードの塩基</param>
        /// <param name="p_参照">帯の各マスの参照の塩基</param>
        /// <param name="p_前の得点">前の行の得点、帯の 1 つ左のマスから</param>
        /// <param name="p_前の挿入得点">前の行の、挿入で終わる得点</param>
        /// <param name="p_今の得点">この行の得点、帯の 1 つ左のマスから (左のマスは埋めてある)</param>
        /// <param name="p_今の挿入得点">この行の、挿入で終わる得点</param>
        /// <param name="p_経路">マスへ来た向き</param>
        public static void V_埋める(T p_塩基, ReadOnlySpan<T> p_参照, ReadOnlySpan<T> p_前の得点, ReadOnlySpan<T> p_前の挿入得点, Span<T> p_今の得点, Span<T> p_今の挿入得点, Span<byte> p_経路)
        {
            var l_開始罰点 = T.CreateTruncating(ReadMapper.C_ギャップ開始罰点);
            var l_延長罰点 = T.CreateTruncating(ReadMapper.C_ギャップ延長罰点);
            var l_一致得点 = T.CreateTruncating(ReadMapper.C_一致得点);
            var l_不一致罰点 = T.CreateTruncating(ReadMapper.C_不一致罰点);
            var l_左の削除得点 = C_最小値;
            var (l_ずらす1, l_ずらす2, l_ずらす4) = (C_ずらす並べ替え[0], C_ずらす並べ替え[1], C_ずらす並べ替え[2]);
            var (l_空き1, l_空き2, l_空き4) = (C_空いたマスの得点[0], C_空いたマスの得点[1], C_空いたマスの得点[2]);
            var l_前から延ばす罰点 = C_前から延ばす罰点;
            ref var l_r_参照 = ref MemoryMarshal.GetReference(p_参照);
            ref var l_r_前の得点 = ref MemoryMarshal.GetReference(p_前の得点);
            ref var l_r_前の挿入得点 = ref MemoryMarshal.GetReference(p_前の挿入得点);
            ref var l_r_今の得点 = ref MemoryMarshal.GetReference(p_今の得点);
            ref var l_r_今の挿入得点 = ref MemoryMarshal.GetReference(p_今の挿入得点);
            var l_列 = 0;
            for (; l_列 <= p_参照.Length - Vector128<T>.Count; l_列 += Vector128<T>.Count)
            {
                var l_位置 = (nuint)l_列;
                var l_対角 = Vector128.LoadUnsafe(ref l_r_前の得点, l_位置) + Vector128.ConditionalSelect(Vector128.Equals(Vector128.LoadUnsafe(ref l_r_参照, l_位置), Vector128.Create(p_塩基)), Vector128.Create(l_一致得点), Vector128.Create(l_不一致罰点));
                var l_挿入 = Vector128.Max(Vector128.LoadUnsafe(ref l_r_前の得点, l_位置 + 1) + Vector128.Create(l_開始罰点), Vector128.LoadUnsafe(ref l_r_前の挿入得点, l_位置) + Vector128.Create(l_延長罰点));
                var l_削除を除く得点 = Vector128.Max(l_対角, l_挿入);
                var l_削除 = Get_後ろへずらした値(l_削除を除く得点, l_ずらす1, Vector128<T>.Zero).WithElement(0, Unsafe.Add(ref l_r_今の得点, l_列)) + Vector128.Create(l_開始罰点);
                l_削除 = Vector128.Max(l_削除, Get_後ろへずらした値(l_削除, l_ずらす1, l_空き1) + Vector128.Create(l_延長罰点));
                l_削除 = Vector128.Max(l_削除, Get_後ろへずらした値(l_削除, l_ずらす2, l_空き2) + Vector128.Create(T.CreateTruncating(2 * ReadMapper.C_ギャップ延長罰点)));
                if (Vector128<T>.Count > 4)
                {
                    l_削除 = Vector128.Max(l_削除, Get_後ろへずらした値(l_削除, l_ずらす4, l_空き4) + Vector128.Create(T.CreateTruncating(4 * ReadMapper.C_ギャップ延長罰点)));
                }

                l_削除 = Vector128.Max(l_削除, Vector128.Create(l_左の削除得点) + l_前から延ばす罰点);
                var l_得点 = Vector128.Max(l_削除を除く得点, l_削除);
                l_得点.StoreUnsafe(ref l_r_今の得点, l_位置 + 1);
                l_挿入.StoreUnsafe(ref l_r_今の挿入得点, l_位置);
                V_書く_経路(Vector128.ConditionalSelect(Vector128.Equals(l_得点, l_対角), Vector128<T>.Zero, Vector128.ConditionalSelect(Vector128.Equals(l_得点, l_挿入), Vector128<T>.One, Vector128.Create(T.CreateTruncating(C_経路_削除)))), p_経路[l_列..]);
                l_左の削除得点 = l_削除[Vector128<T>.Count - 1];
            }

            for (; l_列 < p_参照.Length; l_列++)
            {
                var l_対角 = p_前の得点[l_列] + (p_参照[l_列] == p_塩基 ? l_一致得点 : l_不一致罰点);
                var l_挿入 = T.Max(p_前の得点[l_列 + 1] + l_開始罰点, p_前の挿入得点[l_列] + l_延長罰点);
                var l_削除 = T.Max(p_今の得点[l_列] + l_開始罰点, l_左の削除得点 + l_延長罰点);
                var l_得点 = T.Max(l_対角, T.Max(l_挿入, l_削除));
                p_今の得点[l_列 + 1] = l_得点;
                p_今の挿入得点[l_列] = l_挿入;
                p_経路[l_列] = l_得点 == l_対角 ? C_経路_対 : l_得点 == l_挿入 ? C_経路_挿入 : C_経路_削除;
                l_左の削除得点 = l_削除;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 値を後ろのマスへずらし、空いたマスに別の値を置く
        /// </summary>
        /// <param name="p_値"></param>
        /// <param name="p_並べ替え">ずらすバイト単位の並べ替え</param>
        /// <param name="p_空いたマス">空いたマスに置く値、残りのマスは 0</param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<T> Get_後ろへずらした値(Vector128<T> p_値, Vector128<byte> p_並べ替え, Vector128<T> p_空いたマス)
        {
            return Vector128.ShuffleNative(p_値.AsByte(), p_並べ替え).As<byte, T>() | p_空いたマス;
        }

        /// <summary>
        /// マスごとの経路の種別を 1 バイトずつ書く
        /// </summary>
        /// <param name="p_種別"></param>
        /// <param name="p_書く先"></param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static void V_書く_経路(Vector128<T> p_種別, Span<byte> p_書く先)
        {
            if (Vector128<T>.Count == Vector128<short>.Count)
            {
                MemoryMarshal.Write(p_書く先, Vector128.Narrow(p_種別.AsUInt16(), Vector128<ushort>.Zero).AsUInt64()[0]);
                return;
            }

            for (var l_マス = 0; l_マス < Vector128<T>.Count; l_マス++)
            {
                p_書く先[l_マス] = byte.CreateTruncating(p_種別[l_マス]);
            }
        }

        /// <summary>
        /// 後ろへずらすバイト単位の並べ替えを作る (空いたバイトは 0 になる)
        /// </summary>
        /// <param name="p_マス数">ずらすマスの数</param>
        /// <returns></returns>
        private static Vector128<byte> Get_ずらす並べ替え(int p_マス数)
        {
            var l_ずれ = p_マス数 * Unsafe.SizeOf<T>();
            return Vector128.Create([.. Enumerable.Range(0, Vector128<byte>.Count).Select(x => x < l_ずれ ? byte.MaxValue : (byte)(x - l_ずれ))]);
        }

        /// <summary>
        /// 先頭のマスに使わないマスの得点、残りに 0 を置いた値を作る
        /// </summary>
        /// <param name="p_マス数">先頭から置くマスの数</param>
        /// <returns></returns>
        private static Vector128<T> Get_空いたマスの得点(int p_マス数)
        {
            return Vector128.Create([.. Enumerable.Range(0, Vector128<T>.Count).Select(x => x < p_マス数 ? T.MinValue / T.CreateTruncating(2) : T.Zero)]);
        }

        /// <summary>
        /// 先頭のマスから順に、延長の罰点を 1 回、2 回と重ねた値を作る
        /// </summary>
        /// <returns></returns>
        private static Vector128<T> Get_前から延ばす罰点()
        {
            return Vector128.Create([.. Enumerable.Range(1, Vector128<T>.Count).Select(static x => T.CreateTruncating(x * ReadMapper.C_ギャップ延長罰点))]);
        }

        #endregion
    }
}
