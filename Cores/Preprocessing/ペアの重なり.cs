using System.Buffers;
using System.Numerics;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// ペアの 2 本を 2 bit に詰めたまま、断片の上での重なりを探す
    /// </summary>
    internal static class ペアの重なり
    {
        #region 定数

        /// <summary>
        /// 2 bit ごとの下の桁
        /// </summary>
        private const ulong C_塩基ごとの1 = 0x5555_5555_5555_5555UL;

        /// <summary>
        /// 塩基の文字
        /// </summary>
        private static readonly SearchValues<char> C_塩基の文字 = SearchValues.Create("ACGT");

        /// <summary>
        /// 1 語に入る塩基数
        /// </summary>
        private const int C_語の塩基数 = 32;

        /// <summary>
        /// スタックに置く語数の上限
        /// </summary>
        private const int C_スタックに置く語数の上限 = 96;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リード 1 と、逆相補にしたリード 2 の最も長い重なりを返す (同じ長さなら不一致の少ない方、それも同じなら先のずれ)<br/>
        /// 塩基でない文字どうしは一致、塩基でない文字と塩基は不一致と数える
        /// </summary>
        /// <param name="p_配列1">リード 1</param>
        /// <param name="p_配列2">リード 2 (逆相補にする前)</param>
        /// <param name="p_最小重なり長">重なりとみなす最小の長さ</param>
        /// <param name="p_許容不一致率">重なりの中で許す不一致の割合</param>
        /// <param name="p_Has対抗馬">条件を満たす重なりが 2 つ以上あったか</param>
        /// <param name="p_最小オフセット">探すずれの下限、無ければ null</param>
        /// <param name="p_最大オフセット">探すずれの上限、無ければ null</param>
        /// <returns>重なり、無ければ null</returns>
        public static オーバーラップ結果? Get_重なり(string p_配列1, string p_配列2, int p_最小重なり長, double p_許容不一致率, out bool p_Has対抗馬, int? p_最小オフセット = null, int? p_最大オフセット = null)
        {
            var l_語数1 = 詰めた塩基.Get_語数(p_配列1.Length);
            var l_語数2 = 詰めた塩基.Get_語数(p_配列2.Length);
            var l_語数 = (2 * l_語数1) + (3 * l_語数2);
            var l_語群 = l_語数 <= C_スタックに置く語数の上限 ? stackalloc ulong[l_語数] : new ulong[l_語数];
            var l_語1 = l_語群[..l_語数1];
            var l_曖昧1 = l_語群.Slice(l_語数1, l_語数1);
            var l_語2RC = l_語群.Slice(2 * l_語数1, l_語数2);
            var l_曖昧2RC = l_語群.Slice((2 * l_語数1) + l_語数2, l_語数2);
            var l_作業語 = l_語群[((2 * l_語数1) + (2 * l_語数2))..];
            var l_Has曖昧1 = 詰めた塩基.Has曖昧_詰める(p_配列1, [], 0, l_語1, l_曖昧1);
            var l_Has曖昧2 = 詰めた塩基.Has曖昧_詰める(p_配列2, [], 0, l_作業語, l_曖昧2RC);
            l_語2RC.Clear();
            詰めた塩基.V_逆相補(l_作業語, p_配列2.Length, l_語2RC);
            if (l_Has曖昧1 || l_Has曖昧2)
            {
                V_書く_曖昧(p_配列1, false, l_曖昧1);
                V_書く_曖昧(p_配列2, true, l_曖昧2RC);
            }
            else
            {
                l_曖昧1 = [];
                l_曖昧2RC = [];
            }

            p_Has対抗馬 = false;
            オーバーラップ結果? l_最良 = null;
            var l_下限 = Math.Max(-(p_配列2.Length - p_最小重なり長), p_最小オフセット ?? int.MinValue);
            var l_上限 = Math.Min(p_配列1.Length - p_最小重なり長, p_最大オフセット ?? int.MaxValue);
            for (var l_offset = l_下限; l_offset <= l_上限; l_offset++)
            {
                var l_重なり長 = l_offset >= 0 ? Math.Min(p_配列1.Length - l_offset, p_配列2.Length) : Math.Min(p_配列1.Length, p_配列2.Length + l_offset);
                if (l_重なり長 < p_最小重なり長)
                {
                    continue;
                }

                var l_許容不一致数 = (int)(l_重なり長 * p_許容不一致率);
                var l_不一致数 = Get_不一致数(l_語1, l_曖昧1, l_語2RC, l_曖昧2RC, Math.Max(0, l_offset), Math.Max(0, -l_offset), l_重なり長, l_許容不一致数);
                if (l_不一致数 > l_許容不一致数)
                {
                    continue;
                }

                p_Has対抗馬 = l_最良 is not null;
                if (l_最良 is not { } l_現在最良 || l_重なり長 > l_現在最良.A_重なり長 || (l_重なり長 == l_現在最良.A_重なり長 && l_不一致数 < l_現在最良.A_不一致数))
                {
                    l_最良 = new オーバーラップ結果(l_offset, l_重なり長, l_不一致数);
                }
            }

            return l_最良;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基でない文字の位置に 1 を置いた、2 bit ずつの並びを書く
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is逆順">配列を逆から並べるか</param>
        /// <param name="p_書く先">書く先の語の並び</param>
        private static void V_書く_曖昧(string p_配列, bool p_Is逆順, Span<ulong> p_書く先)
        {
            p_書く先.Clear();
            for (var l_位置 = 0; p_配列.AsSpan(l_位置).IndexOfAnyExcept(C_塩基の文字) is var l_進む数 and >= 0; l_位置++)
            {
                l_位置 += l_進む数;
                詰めた塩基.V_置き換える(p_書く先, p_Is逆順 ? p_配列.Length - 1 - l_位置 : l_位置, 1UL);
            }
        }

        /// <summary>
        /// 重ねた範囲の不一致の数を、許容を超えるまで数える
        /// </summary>
        /// <param name="p_語1">詰めた配列 1</param>
        /// <param name="p_曖昧1">配列 1 の塩基でない位置に 1 を置いた 2 bit ずつの並び、どちらの配列にも無ければ空</param>
        /// <param name="p_語2">詰めた配列 2</param>
        /// <param name="p_曖昧2">配列 2 の塩基でない位置の並び</param>
        /// <param name="p_開始1">配列 1 で重なりが始まる位置</param>
        /// <param name="p_開始2">配列 2 で重なりが始まる位置</param>
        /// <param name="p_重なり長">重なりの塩基数</param>
        /// <param name="p_許容不一致数">許す不一致の数</param>
        /// <returns>不一致の数 (許容を超えたら、超えた所までの数)</returns>
        private static int Get_不一致数(ReadOnlySpan<ulong> p_語1, ReadOnlySpan<ulong> p_曖昧1, ReadOnlySpan<ulong> p_語2, ReadOnlySpan<ulong> p_曖昧2, int p_開始1, int p_開始2, int p_重なり長, int p_許容不一致数)
        {
            var l_不一致数 = 0;
            for (var l_位置 = 0; l_位置 < p_重なり長 && l_不一致数 <= p_許容不一致数; l_位置 += C_語の塩基数)
            {
                var l_差 = 詰めた塩基.Get_32塩基(p_語1, p_開始1 + l_位置) ^ 詰めた塩基.Get_32塩基(p_語2, p_開始2 + l_位置);
                var l_残り = p_重なり長 - l_位置;
                l_差 = (l_差 | (l_差 >> 1)) & C_塩基ごとの1;
                if (!p_曖昧1.IsEmpty)
                {
                    var l_曖昧1 = 詰めた塩基.Get_32塩基(p_曖昧1, p_開始1 + l_位置);
                    var l_曖昧2 = 詰めた塩基.Get_32塩基(p_曖昧2, p_開始2 + l_位置);
                    l_差 = (l_差 & ~(l_曖昧1 | l_曖昧2)) | (l_曖昧1 ^ l_曖昧2);
                }

                l_不一致数 += BitOperations.PopCount(l_残り < C_語の塩基数 ? l_差 >> (64 - (2 * l_残り)) : l_差);
            }

            return l_不一致数;
        }

        #endregion
    }
}
