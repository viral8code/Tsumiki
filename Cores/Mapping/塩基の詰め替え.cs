using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using Tsumiki.Commons;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 塩基の文字から、種に詰める値と、逆相補の文字列を速く作る
    /// </summary>
    internal static class 塩基の詰め替え
    {
        #region 定数

        /// <summary>
        /// A・C・G・T でない文字の値
        /// </summary>
        public const byte C_無効な値 = 4;

        /// <summary>
        /// 文字コードごとの、種に詰める 2 bit の値 (A・C・G・T でなければ <see cref="C_無効な値"/>)
        /// </summary>
        private static readonly byte[] C_値の表 = [.. Enumerable.Range(0, 128).Select(static x => Util.Get_塩基ID((char)x) is >= Consts.塩基ID.A and <= Consts.塩基ID.T ? (byte)(Util.Get_塩基ID((char)x) - 1) : C_無効な値)];

        /// <summary>
        /// 8 文字を後ろから並べ直す順
        /// </summary>
        private static readonly Vector128<ushort> C_逆順 = Vector128.Create((ushort)7, 6, 5, 4, 3, 2, 1, 0);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種に詰める 2 bit の値
        /// </summary>
        /// <param name="p_塩基"></param>
        /// <returns>A・C・G・T でなければ <see cref="C_無効な値"/></returns>
        public static byte Get_値(char p_塩基)
        {
            return p_塩基 < (uint)C_値の表.Length ? C_値の表[p_塩基] : C_無効な値;
        }

        /// <summary>
        /// 逆相補の文字列 (<see cref="Util.V_逆相補_曖昧塩基あり"/> と同じ結果)
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        public static string Get_逆相補(string p_配列)
        {
            return string.Create(p_配列.Length, p_配列, static (p_書く先, p_元) => V_書く_逆相補(p_元, p_書く先));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 逆相補を後ろから書く
        /// </summary>
        /// <param name="p_元"></param>
        /// <param name="p_書く先">p_元 と同じ長さ</param>
        private static void V_書く_逆相補(ReadOnlySpan<char> p_元, Span<char> p_書く先)
        {
            var l_元 = MemoryMarshal.Cast<char, ushort>(p_元);
            var l_書く先 = MemoryMarshal.Cast<char, ushort>(p_書く先);
            var l_位置 = 0;
            for (; l_位置 <= p_元.Length - Vector128<ushort>.Count; l_位置 += Vector128<ushort>.Count)
            {
                var l_塩基 = Vector128.Create(l_元.Slice(l_位置, Vector128<ushort>.Count));
                var l_IsAかT = Vector128.Equals(l_塩基, Vector128.Create((ushort)Consts.塩基コード.A)) | Vector128.Equals(l_塩基, Vector128.Create((ushort)Consts.塩基コード.T));
                var l_IsCかG = Vector128.Equals(l_塩基, Vector128.Create((ushort)Consts.塩基コード.C)) | Vector128.Equals(l_塩基, Vector128.Create((ushort)Consts.塩基コード.G));
                if ((l_IsAかT | l_IsCかG) != Vector128<ushort>.AllBitsSet)
                {
                    V_書く_1_文字ずつ(p_元, p_書く先, l_位置, l_位置 + Vector128<ushort>.Count);
                    continue;
                }

                var l_相補 = l_塩基 ^ (l_IsAかT & Vector128.Create((ushort)(Consts.塩基コード.A ^ Consts.塩基コード.T))) ^ (l_IsCかG & Vector128.Create((ushort)(Consts.塩基コード.C ^ Consts.塩基コード.G)));
                Vector128.Shuffle(l_相補, C_逆順).CopyTo(l_書く先[(p_元.Length - l_位置 - Vector128<ushort>.Count)..]);
            }

            V_書く_1_文字ずつ(p_元, p_書く先, l_位置, p_元.Length);
        }

        /// <summary>
        /// 範囲の塩基の相補を 1 文字ずつ書く
        /// </summary>
        /// <param name="p_元"></param>
        /// <param name="p_書く先"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">含まない</param>
        private static void V_書く_1_文字ずつ(ReadOnlySpan<char> p_元, Span<char> p_書く先, int p_開始, int p_終了)
        {
            for (var l_位置 = p_開始; l_位置 < p_終了; l_位置++)
            {
                p_書く先[p_元.Length - 1 - l_位置] = Util.Get_相補塩基(p_元[l_位置]);
            }
        }

        #endregion
    }
}
