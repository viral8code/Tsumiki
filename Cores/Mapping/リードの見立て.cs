using System.Numerics;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// リードを 1 本の対角線に置いたときの食い違いと、その対角線にしか当たらない種の並びを調べる (スレッドごとに使い回す)
    /// </summary>
    internal sealed class リードの見立て
    {
        #region 定数

        /// <summary>
        /// 1 語に入る桁の数
        /// </summary>
        private const int C_語の桁 = 64;

        /// <summary>
        /// 1 回に比べる文字の数
        /// </summary>
        private const int C_1_回の文字数 = 16;

        /// <summary>
        /// 種を取る間隔ごとに 1 桁が立った語
        /// </summary>
        private const ulong C_間隔ごとの桁 = ulong.MaxValue / ((1UL << ReadMapper.C_種間隔) - 1UL);

        /// <summary>
        /// 組が覆う塩基の数 (続く 種間隔 個の種が覆う範囲)
        /// </summary>
        private const int C_組の長さ = ReadMapper.C_種長 + ReadMapper.C_種間隔 - 1;

        #endregion

        #region 内部変数

        /// <summary>
        /// 照合リードの位置ごとの、参照と違えば 1 の桁
        /// </summary>
        private ulong[] _食い違い = [];

        /// <summary>
        /// 照合リードの位置ごとの、そこからの種が参照と同じで、ほかの場所に当たらなければ 1 の桁
        /// </summary>
        private ulong[] _一意 = [];

        /// <summary>
        /// 照合リードの長さ
        /// </summary>
        private int _長さ;

        #endregion

        #region プロパティ

        /// <summary>
        /// 参照と違う塩基の数
        /// </summary>
        public int A_食い違いの数 { get; private set; }

        /// <summary>
        /// 重ならずに取った、ほかのどの対角線でも食い違いが 1 つ以上ある組の数
        /// </summary>
        public int A_組の数 { get; private set; }

        /// <summary>
        /// 組と組の間、両端と組の間のどこにも、食い違いが 1 つまでしか無いか
        /// </summary>
        public bool A_Is散らばる { get; private set; }

        /// <summary>
        /// リードの全長が参照の中に収まるか
        /// </summary>
        public bool A_Is参照の中 { get; private set; }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 対角線に置いたリードを調べる
        /// </summary>
        /// <param name="p_照合リード">参照の向きに合わせたリード (種長以上)</param>
        /// <param name="p_参照"></param>
        /// <param name="p_配列番号">参照の番号</param>
        /// <param name="p_対角線">照合リードの先頭に当たる参照の位置</param>
        /// <param name="p_印"></param>
        public void V_調べる(string p_照合リード, string p_参照, int p_配列番号, int p_対角線, 一意な種の印 p_印)
        {
            this._長さ = p_照合リード.Length;
            this.A_Is参照の中 = p_対角線 >= 0 && p_対角線 + this._長さ <= p_参照.Length;
            var l_語数 = (this._長さ + C_語の桁 - 1) / C_語の桁;
            if (this._食い違い.Length <= l_語数)
            {
                this._食い違い = new ulong[l_語数 + 1];
                this._一意 = new ulong[l_語数 + 1];
            }

            this.V_比べる(p_照合リード, p_参照, p_対角線, l_語数);
            this.A_食い違いの数 = 0;
            for (var l_語 = 0; l_語 < l_語数; l_語++)
            {
                this.A_食い違いの数 += BitOperations.PopCount(this._食い違い[l_語]);
            }

            var l_種の数 = this._長さ - ReadMapper.C_種長 + 1;
            var l_前の違い = ulong.MaxValue;
            for (var l_語 = l_語数 - 1; l_語 >= 0; l_語--)
            {
                var l_違い = Get_種に掛かる違い(this._食い違い[l_語], l_前の違い);
                l_前の違い = this._食い違い[l_語];
                var l_印 = ~l_違い & p_印.Get_続く印(p_配列番号, p_対角線 + (l_語 * C_語の桁));
                var l_残り = l_種の数 - (l_語 * C_語の桁);
                this._一意[l_語] = l_残り >= C_語の桁 ? l_印 : l_残り <= 0 ? 0UL : l_印 & ((1UL << l_残り) - 1UL);
            }

            this._一意[l_語数] = 0UL;
            this.V_数える_組();
        }

        /// <summary>
        /// 一意な種のうち、参照で種を取った位置にあるものの数
        /// </summary>
        /// <param name="p_対角線">調べたときの対角線</param>
        /// <returns></returns>
        public int Get_取った種の数(int p_対角線)
        {
            var l_ずれ = ((-p_対角線 % ReadMapper.C_種間隔) + ReadMapper.C_種間隔) % ReadMapper.C_種間隔;
            var l_数 = 0;
            for (var l_語 = 0; l_語 * C_語の桁 < this._長さ; l_語++)
            {
                l_数 += BitOperations.PopCount(this._一意[l_語] & (C_間隔ごとの桁 << l_ずれ));
            }

            return l_数;
        }

        /// <summary>
        /// 照合リードの位置からの種が、この対角線にしか当たらないと分かっているか
        /// </summary>
        /// <param name="p_位置"></param>
        /// <returns></returns>
        public bool Is一意(int p_位置)
        {
            return ((this._一意[p_位置 / C_語の桁] >> (p_位置 % C_語の桁)) & 1UL) != 0UL;
        }

        /// <summary>
        /// p_位置 から後ろで、一意かどうかが p_Is一意 と同じになる最初の位置
        /// </summary>
        /// <param name="p_位置"></param>
        /// <param name="p_Is一意"></param>
        /// <returns>無ければ照合リードの長さ以上の値</returns>
        public int Get_後ろの位置(int p_位置, bool p_Is一意)
        {
            var l_反転 = p_Is一意 ? 0UL : ulong.MaxValue;
            for (var l_語 = p_位置 / C_語の桁; l_語 * C_語の桁 < this._長さ; l_語++)
            {
                var l_桁 = this._一意[l_語] ^ l_反転;
                l_桁 = l_語 == p_位置 / C_語の桁 ? l_桁 & (ulong.MaxValue << (p_位置 % C_語の桁)) : l_桁;
                if (l_桁 != 0UL)
                {
                    return (l_語 * C_語の桁) + BitOperations.TrailingZeroCount(l_桁);
                }
            }

            return this._長さ;
        }

        /// <summary>
        /// p_位置 から前で、一意かどうかが p_Is一意 と同じになる最初の位置
        /// </summary>
        /// <param name="p_位置"></param>
        /// <param name="p_Is一意"></param>
        /// <returns>無ければ -1</returns>
        public int Get_前の位置(int p_位置, bool p_Is一意)
        {
            if (p_位置 < 0)
            {
                return -1;
            }

            var l_反転 = p_Is一意 ? 0UL : ulong.MaxValue;
            for (var l_語 = p_位置 / C_語の桁; l_語 >= 0; l_語--)
            {
                var l_桁 = this._一意[l_語] ^ l_反転;
                l_桁 = l_語 == p_位置 / C_語の桁 ? l_桁 & (ulong.MaxValue >> (C_語の桁 - 1 - (p_位置 % C_語の桁))) : l_桁;
                if (l_桁 != 0UL)
                {
                    return (l_語 * C_語の桁) + C_語の桁 - 1 - BitOperations.LeadingZeroCount(l_桁);
                }
            }

            return -1;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 照合リードと参照を 1 文字ずつ比べ、違う桁を立てる (参照の外は違うとみる)
        /// </summary>
        /// <param name="p_照合リード"></param>
        /// <param name="p_参照"></param>
        /// <param name="p_対角線"></param>
        /// <param name="p_語数"></param>
        private void V_比べる(string p_照合リード, string p_参照, int p_対角線, int p_語数)
        {
            var l_違い = this._食い違い.AsSpan(0, p_語数);
            l_違い.Clear();
            var l_開始 = Math.Clamp(-p_対角線, 0, p_照合リード.Length);
            var l_終了 = Math.Clamp(p_参照.Length - p_対角線, l_開始, p_照合リード.Length);
            for (var l_外 = 0; l_外 < l_開始; l_外++)
            {
                l_違い[l_外 / C_語の桁] |= 1UL << (l_外 % C_語の桁);
            }

            for (var l_外 = l_終了; l_外 < p_照合リード.Length; l_外++)
            {
                l_違い[l_外 / C_語の桁] |= 1UL << (l_外 % C_語の桁);
            }

            var l_リード = MemoryMarshal.Cast<char, ushort>(p_照合リード.AsSpan());
            var l_参照 = MemoryMarshal.Cast<char, ushort>(p_参照.AsSpan(p_対角線 + l_開始, l_終了 - l_開始));
            var l_位置 = l_開始;
            for (; l_位置 % C_1_回の文字数 == 0 && l_位置 + C_1_回の文字数 <= l_終了; l_位置 += C_1_回の文字数)
            {
                var l_前半 = Vector128.Equals(Vector128.Create(l_リード.Slice(l_位置, Vector128<ushort>.Count)), Vector128.Create(l_参照.Slice(l_位置 - l_開始, Vector128<ushort>.Count)));
                var l_後半 = Vector128.Equals(Vector128.Create(l_リード.Slice(l_位置 + Vector128<ushort>.Count, Vector128<ushort>.Count)), Vector128.Create(l_参照.Slice(l_位置 - l_開始 + Vector128<ushort>.Count, Vector128<ushort>.Count)));
                l_違い[l_位置 / C_語の桁] |= (ulong)(~Vector128.Narrow(l_前半, l_後半).ExtractMostSignificantBits() & ushort.MaxValue) << (l_位置 % C_語の桁);
            }

            for (; l_位置 < l_終了; l_位置++)
            {
                if (l_リード[l_位置] != l_参照[l_位置 - l_開始])
                {
                    l_違い[l_位置 / C_語の桁] |= 1UL << (l_位置 % C_語の桁);
                }
            }
        }

        /// <summary>
        /// 各位置から種長の範囲に違いが 1 つでもあれば立つ桁
        /// </summary>
        /// <param name="p_違い">この語の違い</param>
        /// <param name="p_次の違い">次の語の違い</param>
        /// <returns></returns>
        private static ulong Get_種に掛かる違い(ulong p_違い, ulong p_次の違い)
        {
            var l_値 = ((UInt128)p_次の違い << C_語の桁) | p_違い;
            l_値 |= l_値 >> 1;
            l_値 |= l_値 >> 2;
            l_値 |= l_値 >> 4;
            l_値 |= l_値 >> 8;
            l_値 |= l_値 >> (ReadMapper.C_種長 - 16);
            return (ulong)l_値;
        }

        /// <summary>
        /// 一意な種の続く所から組を前から順に取り、組の数と、組の間の食い違いの散らばりを求める
        /// </summary>
        private void V_数える_組()
        {
            this.A_組の数 = 0;
            this.A_Is散らばる = true;
            var l_前の終わり = 0;
            var l_位置 = this.Get_後ろの位置(0, true);
            while (l_位置 < this._長さ)
            {
                var l_終わり = this.Get_後ろの位置(l_位置, false);
                var l_数 = (l_終わり - l_位置 + ReadMapper.C_種長 - 1) / C_組の長さ;
                if (l_数 > 0)
                {
                    this.A_Is散らばる &= this.Get_食い違いの数(l_前の終わり, l_位置) <= 1;
                    this.A_組の数 += l_数;
                    l_前の終わり = l_位置 + (l_数 * C_組の長さ);
                }

                l_位置 = this.Get_後ろの位置(l_終わり, true);
            }

            this.A_Is散らばる &= this.Get_食い違いの数(l_前の終わり, this._長さ) <= 1;
        }

        /// <summary>
        /// 照合リードの範囲の食い違いの数
        /// </summary>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">含まない</param>
        /// <returns></returns>
        private int Get_食い違いの数(int p_開始, int p_終了)
        {
            var l_数 = 0;
            for (var l_語 = p_開始 / C_語の桁; l_語 * C_語の桁 < p_終了; l_語++)
            {
                var l_桁 = this._食い違い[l_語];
                l_桁 = l_語 * C_語の桁 < p_開始 ? l_桁 & (ulong.MaxValue << (p_開始 % C_語の桁)) : l_桁;
                l_桁 = (l_語 + 1) * C_語の桁 > p_終了 ? l_桁 & ((1UL << (p_終了 % C_語の桁)) - 1UL) : l_桁;
                l_数 += BitOperations.PopCount(l_桁);
            }

            return l_数;
        }

        #endregion
    }
}
