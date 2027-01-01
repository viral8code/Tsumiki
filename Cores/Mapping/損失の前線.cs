using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Tsumiki.Models.Mapping;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 全部が一致したときの得点から失う点 (損失) の小さい順に、各対角線でリードのどこまで届くかを進めて、帯つきの整列の結果を見分ける (スレッドごとに使い回す)
    /// </summary>
    internal sealed class 損失の前線
    {
        #region 定数

        /// <summary>
        /// 不一致 1 つの損失
        /// </summary>
        public const int C_不一致の損失 = ReadMapper.C_一致得点 - ReadMapper.C_不一致罰点;

        /// <summary>
        /// 挿入を開く損失 (1 塩基目)
        /// </summary>
        private const int C_挿入を開く損失 = ReadMapper.C_一致得点 - ReadMapper.C_ギャップ開始罰点;

        /// <summary>
        /// 挿入を 1 塩基延ばす損失
        /// </summary>
        private const int C_挿入を延ばす損失 = ReadMapper.C_一致得点 - ReadMapper.C_ギャップ延長罰点;

        /// <summary>
        /// 欠失を開く損失 (1 塩基目)
        /// </summary>
        private const int C_欠失を開く損失 = -ReadMapper.C_ギャップ開始罰点;

        /// <summary>
        /// 欠失を 1 塩基延ばす損失
        /// </summary>
        private const int C_欠失を延ばす損失 = -ReadMapper.C_ギャップ延長罰点;

        /// <summary>
        /// 0 でない損失の最小
        /// </summary>
        private const int C_最小の損失 = C_欠失を開く損失;

        /// <summary>
        /// 整列の帯の左端の対角線 (帯の最初の列とリードの先頭が対になる対角線が 0)
        /// </summary>
        private const int C_左端の対角線 = -ReadMapper.C_帯域幅;

        /// <summary>
        /// 帯の対角線の数
        /// </summary>
        private const int C_対角線の数 = (4 * ReadMapper.C_帯域幅) + 1;

        /// <summary>
        /// 1 行の要素の数 (両側に届かない対角線を 1 つずつ置く)
        /// </summary>
        private const int C_行の要素数 = C_対角線の数 + 2;

        /// <summary>
        /// 覚えておく損失の数 (2 の累乗で、さかのぼる損失より大きい)
        /// </summary>
        private const int C_覚える行数 = 8;

        /// <summary>
        /// 届いていない対角線の値
        /// </summary>
        private const int C_届かない = int.MinValue / 2;

        /// <summary>
        /// 1 回に比べる文字の数
        /// </summary>
        private const int C_1_回の文字数 = 4;

        #endregion

        #region 内部変数

        /// <summary>
        /// 損失ごとの、対角線でリードの何塩基目まで届くか
        /// </summary>
        private readonly int[] _届く位置 = new int[C_覚える行数 * C_行の要素数];

        /// <summary>
        /// 損失ごとの、挿入で終わる形で届く所
        /// </summary>
        private readonly int[] _挿入 = new int[C_覚える行数 * C_行の要素数];

        /// <summary>
        /// 損失ごとの、欠失で終わる形で届く所
        /// </summary>
        private readonly int[] _欠失 = new int[C_覚える行数 * C_行の要素数];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 候補の帯つきの整列が、挿入も欠失も無い形になるか、得点が足りないかを、整列せずに見分ける
        /// </summary>
        /// <param name="p_照合リード">候補の向きに合わせたリード</param>
        /// <param name="p_参照"></param>
        /// <param name="p_対角線">候補の対角線</param>
        /// <param name="p_損失の上限">見分ける損失の上限、これより大きい損失は 届かない とする</param>
        /// <param name="p_食い違いの数">候補の対角線に置いたときの食い違いの数、対角線が参照からはみ出すなら負</param>
        /// <returns></returns>
        public 整列の見分け Get_見分け(string p_照合リード, string p_参照, int p_対角線, int p_損失の上限, int p_食い違いの数)
        {
            var l_開始 = Math.Max(0, p_対角線 - ReadMapper.C_帯域幅);
            var l_幅 = Math.Min(p_参照.Length, p_対角線 + p_照合リード.Length + ReadMapper.C_帯域幅) - l_開始;
            if (l_幅 < ReadMapper.C_種長)
            {
                return 整列の見分け.整列が要る;
            }

            var l_対角線の損失 = p_食い違いの数 < 0 ? int.MaxValue : p_食い違いの数 * C_不一致の損失;
            var l_上限 = Math.Min(p_損失の上限, l_対角線の損失);
            var l_候補の要素 = p_対角線 - l_開始 - C_左端の対角線 + 1;
            var l_参照帯 = p_参照.AsSpan(l_開始, l_幅);
            this.V_初期化();
            for (var l_損失 = 0; l_損失 <= l_上限; l_損失 = Math.Max(C_最小の損失, l_損失 + 1))
            {
                var l_終わりに届いた要素 = this.Get_終わりに届いた要素(l_損失, p_照合リード, l_参照帯);
                if (l_終わりに届いた要素 >= 0)
                {
                    return l_損失 == l_対角線の損失 && l_終わりに届いた要素 == l_候補の要素 ? 整列の見分け.対角線のまま : 整列の見分け.整列が要る;
                }
            }

            return 整列の見分け.届かない;
        }

        /// <summary>
        /// 同じ長さの 2 つの塩基列の、違う文字の数
        /// </summary>
        /// <param name="p_前"></param>
        /// <param name="p_後"></param>
        /// <param name="p_上限">これを超えたら数えるのをやめる</param>
        /// <returns>違う数、上限を超えたら上限より大きい値</returns>
        public static int Get_食い違いの数(ReadOnlySpan<char> p_前, ReadOnlySpan<char> p_後, int p_上限)
        {
            var l_数 = 0;
            var l_位置 = 0;
            while (l_数 <= p_上限)
            {
                l_位置 += p_前[l_位置..].CommonPrefixLength(p_後[l_位置..]);
                if (l_位置 >= p_前.Length)
                {
                    return l_数;
                }

                l_数++;
                l_位置++;
            }

            return l_数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どの損失でもどこにも届いていない形にする
        /// </summary>
        private void V_初期化()
        {
            this._届く位置.AsSpan().Fill(C_届かない);
            this._挿入.AsSpan().Fill(C_届かない);
            this._欠失.AsSpan().Fill(C_届かない);
        }

        /// <summary>
        /// 1 つの損失で届く所を、すべての対角線で求める
        /// </summary>
        /// <param name="p_損失"></param>
        /// <param name="p_照合リード"></param>
        /// <param name="p_参照帯"></param>
        /// <returns>リードの終わりに届いた最も左の要素の番号、無ければ -1</returns>
        private int Get_終わりに届いた要素(int p_損失, string p_照合リード, ReadOnlySpan<char> p_参照帯)
        {
            ref var l_r_今 = ref Get_行(this._届く位置, p_損失);
            ref var l_r_今の挿入 = ref Get_行(this._挿入, p_損失);
            ref var l_r_今の欠失 = ref Get_行(this._欠失, p_損失);
            ref var l_r_不一致の元 = ref Get_行(this._届く位置, p_損失 - C_不一致の損失);
            ref var l_r_挿入の元 = ref Get_行(this._届く位置, p_損失 - C_挿入を開く損失);
            ref var l_r_延ばす挿入の元 = ref Get_行(this._挿入, p_損失 - C_挿入を延ばす損失);
            ref var l_r_欠失の元 = ref Get_行(this._届く位置, p_損失 - C_欠失を開く損失);
            ref var l_r_延ばす欠失の元 = ref Get_行(this._欠失, p_損失 - C_欠失を延ばす損失);
            ref var l_r_リード = ref MemoryMarshal.GetReference(p_照合リード.AsSpan());
            ref var l_r_参照 = ref MemoryMarshal.GetReference(p_参照帯);
            var l_終わり = -1;
            for (var l_要素 = 1; l_要素 <= C_対角線の数; l_要素++)
            {
                var l_対角線 = l_要素 - 1 + C_左端の対角線;
                var l_挿入 = Math.Max(Unsafe.Add(ref l_r_挿入の元, l_要素 + 1), Unsafe.Add(ref l_r_延ばす挿入の元, l_要素 + 1)) + 1;
                var l_欠失 = Math.Max(Unsafe.Add(ref l_r_欠失の元, l_要素 - 1), Unsafe.Add(ref l_r_延ばす欠失の元, l_要素 - 1));
                var l_位置 = Math.Max(Unsafe.Add(ref l_r_不一致の元, l_要素) + 1, Math.Max(l_挿入, l_欠失));
                if (p_損失 == 0 && l_対角線 >= 0)
                {
                    l_位置 = 0;
                }

                Unsafe.Add(ref l_r_今の挿入, l_要素) = l_挿入;
                Unsafe.Add(ref l_r_今の欠失, l_要素) = l_欠失;
                var l_限り = Math.Min(p_照合リード.Length, p_参照帯.Length - l_対角線);
                if (l_位置 < 0 || l_位置 > l_限り)
                {
                    Unsafe.Add(ref l_r_今, l_要素) = C_届かない;
                    continue;
                }

                l_位置 = Get_一致の終わり(ref l_r_リード, ref Unsafe.Add(ref l_r_参照, l_対角線), l_位置, l_限り);
                Unsafe.Add(ref l_r_今, l_要素) = l_位置;
                if (l_位置 == p_照合リード.Length && l_終わり < 0)
                {
                    l_終わり = l_要素;
                }
            }

            return l_終わり;
        }

        /// <summary>
        /// 損失の行の先頭
        /// </summary>
        /// <param name="p_表"></param>
        /// <param name="p_損失">負なら、まだ書いていない行になる</param>
        /// <returns></returns>
        private static ref int Get_行(int[] p_表, int p_損失)
        {
            return ref p_表[(p_損失 & (C_覚える行数 - 1)) * C_行の要素数];
        }

        /// <summary>
        /// 同じ対角線の上で、文字が一致する間進む
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_参照">リードの先頭と対になる参照の位置</param>
        /// <param name="p_位置"></param>
        /// <param name="p_限り">進める位置の上限</param>
        /// <returns>一致しなくなった位置</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static int Get_一致の終わり(ref char p_リード, ref char p_参照, int p_位置, int p_限り)
        {
            for (; p_位置 <= p_限り - C_1_回の文字数; p_位置 += C_1_回の文字数)
            {
                var l_違い = Unsafe.ReadUnaligned<ulong>(ref Unsafe.As<char, byte>(ref Unsafe.Add(ref p_リード, p_位置))) ^ Unsafe.ReadUnaligned<ulong>(ref Unsafe.As<char, byte>(ref Unsafe.Add(ref p_参照, p_位置)));
                if (l_違い != 0UL)
                {
                    return p_位置 + (BitOperations.TrailingZeroCount(l_違い) / (sizeof(char) * 8));
                }
            }

            while (p_位置 < p_限り && Unsafe.Add(ref p_リード, p_位置) == Unsafe.Add(ref p_参照, p_位置))
            {
                p_位置++;
            }

            return p_位置;
        }

        #endregion
    }
}
