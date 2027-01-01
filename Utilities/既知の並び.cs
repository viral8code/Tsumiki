using System.Buffers.Binary;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 窓ごとの答えが分かっている配列群を 2 bit に詰めて持ち、よく似た配列の窓の答えを、1 つずつ引かずにまとめて写す<br/>
    /// 配列の中の一致は 32 塩基ずつ比べ、見つからない窓は「分からない」と答える (呼び手が引き直す)
    /// </summary>
    internal sealed class 既知の並び
    {
        #region 定数

        /// <summary>
        /// 目印の k-mer の長さ、扱える窓の長さの下限でもある
        /// </summary>
        public const int C_目印の長さ = 31;

        /// <summary>
        /// 目印を置く間隔
        /// </summary>
        private const int C_目印の間隔 = 16;

        /// <summary>
        /// 1 塊の塩基数 (印 1 語ぶん)
        /// </summary>
        private const int C_塊の塩基数 = 64;

        /// <summary>
        /// 前後に置く、どの配列とも一致しない塊の数
        /// </summary>
        private const int C_端の塊数 = 2;

        /// <summary>
        /// 扱う塩基数の上限
        /// </summary>
        private const long C_塩基数の上限 = 1L << 30;

        #endregion

        #region 内部変数

        /// <summary>
        /// 並べた配列の塩基
        /// </summary>
        private readonly ulong[] _語;

        /// <summary>
        /// 塩基でない文字と、配列の切れ目の印
        /// </summary>
        private readonly ulong[] _曖昧;

        /// <summary>
        /// 窓の始まりごとの答え
        /// </summary>
        private readonly ulong[] _答え;

        /// <summary>
        /// 目印の番号 (始まりを間隔で割った値) を引く表、空きは 0
        /// </summary>
        private readonly int[] _表;

        #endregion

        #region プロパティ

        /// <summary>
        /// 窓の長さ
        /// </summary>
        public int A_窓の長さ { get; }

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 配列群を並べて、目印の表を作る
        /// </summary>
        /// <param name="p_配列群">配列と、窓の始まりごとの答え (先の窓を上の桁にした印)</param>
        /// <param name="p_窓の長さ">窓の長さ</param>
        /// <param name="p_塊の数">並べたときの塊の数</param>
        private 既知の並び(IReadOnlyList<(string A_配列, ulong[] A_答え)> p_配列群, int p_窓の長さ, int p_塊の数)
        {
            this.A_窓の長さ = p_窓の長さ;
            this._語 = new ulong[2 * p_塊の数];
            this._曖昧 = new ulong[p_塊の数];
            this._答え = new ulong[p_塊の数];
            this._曖昧.AsSpan().Fill(ulong.MaxValue);
            this._表 = new int[BitOperations.RoundUpToPowerOf2((uint)(p_塊の数 * (2 * C_塊の塩基数 / C_目印の間隔)))];
            var l_塊 = C_端の塊数;
            foreach (var (l_配列, l_答え) in p_配列群)
            {
                var l_塊数 = Get_塊数(l_配列.Length);
                _ = 詰めた塩基.Has曖昧_詰める(l_配列, [], 0, this._語.AsSpan(2 * l_塊, 2 * l_塊数), this._曖昧.AsSpan(l_塊, l_塊数));
                l_答え.CopyTo(this._答え, l_塊);
                this.V_登録_目印(l_塊 * C_塊の塩基数, l_配列.Length);
                l_塊 += l_塊数;
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群から作る
        /// </summary>
        /// <param name="p_配列群">配列と、窓の始まりごとの答え (Get_答えの語数 の長さ、先の窓を上の桁にした印)</param>
        /// <param name="p_窓の長さ">窓の長さ</param>
        /// <returns>窓が短すぎるか、配列が無いか長すぎれば null</returns>
        public static 既知の並び? Get_作成(IReadOnlyList<(string A_配列, ulong[] A_答え)> p_配列群, int p_窓の長さ)
        {
            var l_塊の数 = (2L * C_端の塊数) + p_配列群.Sum(static x => (long)Get_塊数(x.A_配列.Length));
            return p_窓の長さ < C_目印の長さ || p_配列群.Count == 0 || l_塊の数 * C_塊の塩基数 > C_塩基数の上限 ? null : new 既知の並び(p_配列群, p_窓の長さ, (int)l_塊の数);
        }

        /// <summary>
        /// 1 本の配列の答えを入れる語数
        /// </summary>
        /// <param name="p_塩基数">配列の長さ</param>
        /// <returns>語数</returns>
        public static int Get_答えの語数(int p_塩基数)
        {
            return Get_塊数(p_塩基数);
        }

        /// <summary>
        /// 答えの印を 1 つ付ける
        /// </summary>
        /// <param name="p_答え">印を入れる語の並び</param>
        /// <param name="p_窓">窓の始まり</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static void V_付ける_答え(ulong[] p_答え, int p_窓)
        {
            p_答え[p_窓 >> 6] |= 1UL << (63 - (p_窓 & 63));
        }

        /// <summary>
        /// 問い合わせる配列を詰めて、窓の答えを順に調べるための読み手を作る
        /// </summary>
        /// <param name="p_配列">問い合わせる配列</param>
        /// <param name="p_作業域">詰めた塩基を置く場所 (足りなければ取り直す)</param>
        /// <returns>読み手</returns>
        public 読み手 Get_読み手(string p_配列, ref ulong[] p_作業域)
        {
            var l_語数 = 詰めた塩基.Get_語数(p_配列.Length);
            if (p_作業域.Length < 2 * l_語数)
            {
                p_作業域 = new ulong[2 * l_語数];
            }

            var l_語 = p_作業域.AsSpan(0, l_語数);
            var l_曖昧 = p_作業域.AsSpan(l_語数, l_語数);
            _ = 詰めた塩基.Has曖昧_詰める(p_配列, [], 0, l_語, l_曖昧);
            return new 読み手(this, l_語, l_曖昧, p_配列.Length);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 本の配列に使う塊の数 (終わりに切れ目の印が必ず入る)
        /// </summary>
        /// <param name="p_塩基数">配列の長さ</param>
        /// <returns>塊の数</returns>
        private static int Get_塊数(int p_塩基数)
        {
            return (p_塩基数 / C_塊の塩基数) + 1;
        }

        /// <summary>
        /// 1 本の配列の目印を、間隔ごとに表へ入れる (同じ目印は先のものを残す)
        /// </summary>
        /// <param name="p_開始">並びの上での配列の始まり</param>
        /// <param name="p_塩基数">配列の長さ</param>
        private void V_登録_目印(int p_開始, int p_塩基数)
        {
            for (var l_位置 = p_開始; l_位置 + C_目印の長さ <= p_開始 + p_塩基数; l_位置 += C_目印の間隔)
            {
                if (詰めた塩基.Get_64個の印(this._曖昧, l_位置) >> (64 - C_目印の長さ) != 0UL)
                {
                    continue;
                }

                var l_目印 = Get_正規形(詰めた塩基.Get_32塩基(this._語, l_位置), out _);
                for (var l_番地 = this.Get_番地(l_目印); ; l_番地 = (l_番地 + 1) & (this._表.Length - 1))
                {
                    if (this._表[l_番地] == 0)
                    {
                        this._表[l_番地] = l_位置 / C_目印の間隔;
                        break;
                    }

                    if (Get_正規形(詰めた塩基.Get_32塩基(this._語, this._表[l_番地] * C_目印の間隔), out _) == l_目印)
                    {
                        break;
                    }
                }
            }
        }

        /// <summary>
        /// 目印と同じ k-mer の並びの上での始まりを引く
        /// </summary>
        /// <param name="p_32塩基">目印の長さぶんを先頭に含む 32 塩基</param>
        /// <param name="p_Is逆向き">並びの上では逆相補の向きか</param>
        /// <returns>並びの上での始まり、無ければ 0</returns>
        private int Get_目印の位置(ulong p_32塩基, out bool p_Is逆向き)
        {
            var l_目印 = Get_正規形(p_32塩基, out var l_Is逆);
            for (var l_番地 = this.Get_番地(l_目印); this._表[l_番地] != 0; l_番地 = (l_番地 + 1) & (this._表.Length - 1))
            {
                var l_位置 = this._表[l_番地] * C_目印の間隔;
                if (Get_正規形(詰めた塩基.Get_32塩基(this._語, l_位置), out var l_Is並びで逆) == l_目印)
                {
                    p_Is逆向き = l_Is逆 != l_Is並びで逆;
                    return l_位置;
                }
            }

            p_Is逆向き = false;
            return 0;
        }

        /// <summary>
        /// 表の番地
        /// </summary>
        /// <param name="p_目印">目印の正規形</param>
        /// <returns>番地</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int Get_番地(ulong p_目印)
        {
            return (int)(ブルームフィルタ.Get_混合(p_目印) & (ulong)(this._表.Length - 1));
        }

        /// <summary>
        /// 32 塩基の先頭から、目印の正規形を取り出す
        /// </summary>
        /// <param name="p_32塩基">目印の長さぶんを先頭に含む 32 塩基</param>
        /// <param name="p_Is逆">逆相補の方を採ったか</param>
        /// <returns>正規形</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_正規形(ulong p_32塩基, out bool p_Is逆)
        {
            var l_順 = p_32塩基 >> (64 - (2 * C_目印の長さ));
            var l_逆 = 詰めた塩基.Get_逆相補_32塩基(p_32塩基) & (ulong.MaxValue >> (64 - (2 * C_目印の長さ)));
            p_Is逆 = l_逆 < l_順;
            return p_Is逆 ? l_逆 : l_順;
        }

        /// <summary>
        /// 32 個の印の前後を入れ替える
        /// </summary>
        /// <param name="p_印">上の 32 桁に置いた印</param>
        /// <returns>前後を入れ替えて、上の 32 桁に置いた印</returns>
        private static ulong Get_前後を入れ替えた印(ulong p_印)
        {
            var l_印 = p_印 >> 32;
            l_印 = ((l_印 >> 1) & 0x5555_5555UL) | ((l_印 & 0x5555_5555UL) << 1);
            l_印 = ((l_印 >> 2) & 0x3333_3333UL) | ((l_印 & 0x3333_3333UL) << 2);
            l_印 = ((l_印 >> 4) & 0x0F0F_0F0FUL) | ((l_印 & 0x0F0F_0F0FUL) << 4);
            return (ulong)BinaryPrimitives.ReverseEndianness((uint)l_印) << 32;
        }

        /// <summary>
        /// 答えの印を読む
        /// </summary>
        /// <param name="p_位置">並びの上での窓の始まり</param>
        /// <returns>印が付いていれば true</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private bool Has答え(int p_位置)
        {
            return ((this._答え[p_位置 >> 6] >> (63 - (p_位置 & 63))) & 1UL) != 0UL;
        }

        #endregion

        #region 内部クラス

        /// <summary>
        /// 1 本の配列の窓の答えを、先頭から順に調べる読み手
        /// </summary>
        /// <param name="p_並び">答えの分かっている並び</param>
        /// <param name="p_語">問い合わせる配列の塩基</param>
        /// <param name="p_曖昧">問い合わせる配列の塩基でない文字の印</param>
        /// <param name="p_塩基数">問い合わせる配列の長さ</param>
        public readonly ref struct 読み手(既知の並び p_並び, ReadOnlySpan<ulong> p_語, ReadOnlySpan<ulong> p_曖昧, int p_塩基数)
        {
            #region 内部変数

            /// <summary>
            /// 問い合わせる配列の塩基
            /// </summary>
            private readonly ReadOnlySpan<ulong> _問いの語 = p_語;

            /// <summary>
            /// 問い合わせる配列の塩基でない文字の印
            /// </summary>
            private readonly ReadOnlySpan<ulong> _問いの曖昧 = p_曖昧;

            #endregion

            #region 公開メソッド

            /// <summary>
            /// p_窓 から、同じ答えが続く窓の終わりを返す
            /// </summary>
            /// <param name="p_窓">調べ始める窓の始まり</param>
            /// <param name="p_答え">印が付いていれば true、付いていなければ false、分からなければ null</param>
            /// <returns>続く窓の終わり (この窓は含まない)</returns>
            public int Get_続く窓の終わり(int p_窓, out bool? p_答え)
            {
                var l_窓の終わり = p_塩基数 - p_並び.A_窓の長さ + 1;
                var l_探す終わり = Math.Min(p_窓 + C_目印の間隔, p_塩基数 - C_目印の長さ + 1);
                p_答え = null;
                for (var l_位置 = p_窓; l_位置 < l_探す終わり; l_位置++)
                {
                    if (詰めた塩基.Get_64個の印(this._問いの曖昧, l_位置) >> (64 - C_目印の長さ) != 0UL)
                    {
                        continue;
                    }

                    var l_並びの位置 = p_並び.Get_目印の位置(詰めた塩基.Get_32塩基(this._問いの語, l_位置), out var l_Is逆向き);
                    if (l_並びの位置 == 0)
                    {
                        continue;
                    }

                    var l_前 = l_位置 - p_窓;
                    var l_一致長 = l_Is逆向き ? this.Get_一致長_逆向き(p_窓, l_並びの位置 + C_目印の長さ + l_前) : this.Get_一致長(p_窓, l_並びの位置 - l_前);
                    if (l_一致長 < p_並び.A_窓の長さ)
                    {
                        return Math.Min(p_窓 + l_一致長 + 1, l_窓の終わり);
                    }

                    var l_一致した窓の終わり = p_窓 + l_一致長 - p_並び.A_窓の長さ + 1;
                    var l_並びの窓 = l_Is逆向き ? l_並びの位置 + C_目印の長さ + l_前 - p_並び.A_窓の長さ : l_並びの位置 - l_前;
                    var l_向き = l_Is逆向き ? -1 : 1;
                    var l_答え = p_並び.Has答え(l_並びの窓);
                    var l_終わり = p_窓 + 1;
                    while (l_終わり < l_一致した窓の終わり && p_並び.Has答え(l_並びの窓 + (l_向き * (l_終わり - p_窓))) == l_答え)
                    {
                        l_終わり++;
                    }

                    p_答え = l_答え;
                    return l_終わり;
                }

                return Math.Min(p_窓 + C_目印の間隔, l_窓の終わり);
            }

            #endregion

            #region 内部メソッド

            /// <summary>
            /// 同じ向きに重ねて、続けて一致する塩基数を返す
            /// </summary>
            /// <param name="p_開始">問い合わせる配列での始まり</param>
            /// <param name="p_並びの開始">並びの上での始まり</param>
            /// <returns>一致する塩基数</returns>
            private int Get_一致長(int p_開始, int p_並びの開始)
            {
                for (var l_長さ = 0; ; l_長さ += 32)
                {
                    var l_違い = 詰めた塩基.Get_32塩基(this._問いの語, p_開始 + l_長さ) ^ 詰めた塩基.Get_32塩基(p_並び._語, p_並びの開始 + l_長さ);
                    var l_印 = (詰めた塩基.Get_64個の印(this._問いの曖昧, p_開始 + l_長さ) | 詰めた塩基.Get_64個の印(p_並び._曖昧, p_並びの開始 + l_長さ)) >> 32;
                    if ((l_違い | l_印) != 0UL)
                    {
                        return l_長さ + Math.Min(BitOperations.LeadingZeroCount(l_違い) >> 1, BitOperations.LeadingZeroCount((uint)l_印));
                    }
                }
            }

            /// <summary>
            /// 逆相補の向きに重ねて、続けて一致する塩基数を返す
            /// </summary>
            /// <param name="p_開始">問い合わせる配列での始まり</param>
            /// <param name="p_並びの終わり">並びの上で、始まりの塩基と重なる塩基の次の位置</param>
            /// <returns>一致する塩基数</returns>
            private int Get_一致長_逆向き(int p_開始, int p_並びの終わり)
            {
                for (var l_長さ = 0; ; l_長さ += 32)
                {
                    var l_並びの開始 = p_並びの終わり - l_長さ - 32;
                    var l_違い = 詰めた塩基.Get_32塩基(this._問いの語, p_開始 + l_長さ) ^ 詰めた塩基.Get_逆相補_32塩基(詰めた塩基.Get_32塩基(p_並び._語, l_並びの開始));
                    var l_印 = (詰めた塩基.Get_64個の印(this._問いの曖昧, p_開始 + l_長さ) | Get_前後を入れ替えた印(詰めた塩基.Get_64個の印(p_並び._曖昧, l_並びの開始))) >> 32;
                    if ((l_違い | l_印) != 0UL)
                    {
                        return l_長さ + Math.Min(BitOperations.LeadingZeroCount(l_違い) >> 1, BitOperations.LeadingZeroCount((uint)l_印));
                    }
                }
            }

            #endregion
        }

        #endregion
    }
}
