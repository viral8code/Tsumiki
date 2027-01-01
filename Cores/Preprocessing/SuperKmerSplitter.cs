using System.Buffers.Binary;
using System.Runtime.InteropServices;
using Tsumiki.Commons;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// リードを、同じ束に入る k-mer が続く並びに切り、束ごとに 2 bit / 塩基で溜める (ワーカーごとに 1 つ使う)
    /// </summary>
    /// <param name="p_k長">k 長</param>
    /// <param name="p_組の数">束を分ける組の数</param>
    /// <param name="p_組番号">溜める組の番号、ほかの組の束は捨てる</param>
    internal sealed class SuperKmerSplitter(int p_k長, int p_組の数, int p_組番号)
    {
        #region 定数

        /// <summary>
        /// 束の数 (2 の冪)
        /// </summary>
        public const int C_束の数 = 1_024;

        /// <summary>
        /// 並びの塩基数を書くバイト数
        /// </summary>
        public const int C_塩基数のバイト数 = 2;

        /// <summary>
        /// k-mer 1 つの重みを書くバイト数
        /// </summary>
        public const int C_重みのバイト数 = 4;

        /// <summary>
        /// 束を選ぶ部分配列の長さの上限
        /// </summary>
        private const int C_部分配列の長さの上限 = 10;

        /// <summary>
        /// 1 つの束に一度に割り当てるバイト数
        /// </summary>
        private const int C_塊のバイト数 = 1_024;

        /// <summary>
        /// まとめて確保するバイト数
        /// </summary>
        private const int C_まとめて確保するバイト数 = 1 << 20;

        /// <summary>
        /// 1 本の並びの塩基数の上限
        /// </summary>
        private const int C_並びの塩基数の上限 = 60_000;

        /// <summary>
        /// 部分配列の順を決める前に混ぜる値 (同じ塩基の連なりを、いつも最小にしない)
        /// </summary>
        private const uint C_順に混ぜる値 = 0x5_A3C7U;

        /// <summary>
        /// 部分配列の順を決める乗数 (奇数)
        /// </summary>
        private const uint C_順の乗数 = 0x9E37_79B1U;

        #endregion

        #region 内部変数

        /// <summary>
        /// 束を選ぶ部分配列の長さ
        /// </summary>
        private readonly int _部分配列の長さ = Math.Min(p_k長, C_部分配列の長さの上限);

        /// <summary>
        /// 束ごとの、書き終えた塊
        /// </summary>
        private readonly List<束の塊>[] _塊群 = [.. Enumerable.Range(0, C_束の数).Select(static _ => new List<束の塊>())];

        /// <summary>
        /// 束ごとの、書いている塊 (長さは書いた分)
        /// </summary>
        private readonly 束の塊[] _今の塊 = new 束の塊[C_束の数];

        /// <summary>
        /// まとめて確保したバイト列
        /// </summary>
        private byte[] _確保した分 = [];

        /// <summary>
        /// まとめて確保したバイト列のうち、割り当て済みのバイト数
        /// </summary>
        private int _割り当て済み;

        /// <summary>
        /// 読んでいるリードを 2 bit に詰めた並び
        /// </summary>
        private ulong[] _語 = [];

        /// <summary>
        /// 読んでいるリードの曖昧塩基の印
        /// </summary>
        private ulong[] _曖昧 = [];

        /// <summary>
        /// 読んでいるリードの、位置ごとの部分配列の順 (小さいものが束を選ぶ、部分配列が違えば順も違う)
        /// </summary>
        private uint[] _順 = [];

        /// <summary>
        /// 読んでいる配列の k-mer ごとの重み、重みを付けないなら null
        /// </summary>
        private int[]? _重み群;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列 1 本を切り、k-mer ごとの重みを並びのあとに付けて溜める (重みが 0 の k-mer は溜めない)
        /// </summary>
        /// <param name="p_配列">曖昧塩基を含まない配列</param>
        /// <param name="p_重み群">k-mer ごとの重み</param>
        public void V_分ける_重み付き(string p_配列, int[] p_重み群)
        {
            this._重み群 = p_重み群;
            this.V_分ける(p_配列, null, 0);
            this._重み群 = null;
        }

        /// <summary>
        /// リード 1 本を切って溜める
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ">品質の文字、null なら品質を見ない</param>
        /// <param name="p_品質下限">これより低い品質の塩基は、曖昧塩基と同じに扱う</param>
        public void V_分ける(string p_配列, string? p_クオリティ, int p_品質下限)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            if (this._順.Length < p_配列.Length)
            {
                this._語 = new ulong[詰めた塩基.Get_語数(p_配列.Length)];
                this._曖昧 = new ulong[this._語.Length];
                this._順 = new uint[p_配列.Length];
            }

            if (!詰めた塩基.Has曖昧_詰める(p_配列, p_クオリティ, p_品質下限, this._語, this._曖昧))
            {
                this.V_分ける_区間(0, p_配列.Length);
                return;
            }

            for (var l_開始 = 詰めた塩基.Get_次の印(this._曖昧, 0, p_Is付いていない: true, p_配列.Length); l_開始 < p_配列.Length;)
            {
                var l_終了 = 詰めた塩基.Get_次の印(this._曖昧, l_開始, p_Is付いていない: false, p_配列.Length);
                if (l_終了 - l_開始 >= p_k長)
                {
                    this.V_分ける_区間(l_開始, l_終了);
                }

                l_開始 = 詰めた塩基.Get_次の印(this._曖昧, l_終了, p_Is付いていない: true, p_配列.Length);
            }
        }

        /// <summary>
        /// 束に溜めた塊を渡し、こちらからは手放す
        /// </summary>
        /// <param name="p_束"></param>
        /// <returns></returns>
        public List<束の塊> Get_渡す塊群(int p_束)
        {
            var l_塊群 = this._塊群[p_束];
            if (this._今の塊[p_束].A_長さ > 0)
            {
                l_塊群.Add(this._今の塊[p_束]);
            }

            this._今の塊[p_束] = default;
            this._塊群[p_束] = [];
            this._確保した分 = [];
            this._割り当て済み = 0;
            return l_塊群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 曖昧塩基を含まない区間を、同じ束に入る k-mer が続く並びに切って溜める
        /// </summary>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">区間の終わり (含まない)</param>
        private void V_分ける_区間(int p_開始, int p_終了)
        {
            this.V_計算_順(p_開始, p_終了);
            var l_窓の部分配列数 = p_k長 - this._部分配列の長さ + 1;
            var l_重み群 = this._重み群;
            var l_順群 = this._順;
            var (l_最小の位置, l_最小の順) = (-1, 0U);
            var l_最小の束 = 0;
            var (l_今の束, l_並びの開始) = (-1, 0);
            for (var l_kmerの開始 = p_開始; l_kmerの開始 <= p_終了 - p_k長; l_kmerの開始++)
            {
                var l_最後の部分配列 = l_kmerの開始 + l_窓の部分配列数 - 1;
                if (l_最小の位置 < l_kmerの開始)
                {
                    var l_範囲 = l_順群.AsSpan(l_kmerの開始, l_窓の部分配列数);
                    l_最小の順 = l_範囲[0];
                    foreach (var l_順 in l_範囲)
                    {
                        l_最小の順 = Math.Min(l_最小の順, l_順);
                    }

                    l_最小の位置 = l_kmerの開始 + l_範囲.LastIndexOf(l_最小の順);
                    l_最小の束 = Get_束(l_最小の順);
                }
                else if (l_順群[l_最後の部分配列] <= l_最小の順)
                {
                    (l_最小の位置, l_最小の順) = (l_最後の部分配列, l_順群[l_最後の部分配列]);
                    l_最小の束 = Get_束(l_最小の順);
                }

                var l_束 = l_重み群 is not null && l_重み群[l_kmerの開始] == 0 ? -1 : l_最小の束;
                var l_位置 = l_kmerの開始 + p_k長 - 1;
                if (l_束 != l_今の束 || l_位置 - l_並びの開始 >= C_並びの塩基数の上限)
                {
                    this.V_書く(l_今の束, l_並びの開始, l_位置);
                    (l_今の束, l_並びの開始) = (l_束, l_kmerの開始);
                }
            }

            this.V_書く(l_今の束, l_並びの開始, p_終了);
        }

        /// <summary>
        /// 区間の部分配列 (両鎖で小さい方) ごとの順を求める
        /// </summary>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">区間の終わり (含まない)</param>
        private void V_計算_順(int p_開始, int p_終了)
        {
            var l_マスク = (1U << (2 * this._部分配列の長さ)) - 1U;
            var l_先頭の桁 = 2 * (this._部分配列の長さ - 1);
            var (l_順, l_逆) = (0U, 0U);
            var l_語 = 0UL;
            var l_順群 = this._順.AsSpan(p_開始, p_終了 - p_開始);
            for (var l_位置 = 0; l_位置 < l_順群.Length; l_位置++)
            {
                if ((l_位置 & 31) == 0)
                {
                    l_語 = 詰めた塩基.Get_32塩基(this._語, p_開始 + l_位置);
                }

                var l_値 = (uint)(l_語 >> 62);
                l_語 <<= 2;
                l_順 = ((l_順 << 2) | l_値) & l_マスク;
                l_逆 = (l_逆 >> 2) | ((l_値 ^ 3U) << l_先頭の桁);
                if (l_位置 >= this._部分配列の長さ - 1)
                {
                    l_順群[l_位置 - this._部分配列の長さ + 1] = (Math.Min(l_順, l_逆) ^ C_順に混ぜる値) * C_順の乗数;
                }
            }
        }

        /// <summary>
        /// 部分配列の順から決まる束
        /// </summary>
        /// <param name="p_順"></param>
        /// <returns></returns>
        private static int Get_束(uint p_順)
        {
            return (int)(ブルームフィルタ.Get_混合(p_順) & (C_束の数 - 1));
        }

        /// <summary>
        /// 読んでいるリードの範囲を、1 本の並びとして束に書く
        /// </summary>
        /// <param name="p_束">書く束、負なら書かない</param>
        /// <param name="p_開始">範囲の始まり</param>
        /// <param name="p_終了">範囲の終わり (含まない)</param>
        private void V_書く(int p_束, int p_開始, int p_終了)
        {
            if (p_束 < 0 || p_束 % p_組の数 != p_組番号)
            {
                return;
            }

            var l_塩基数 = p_終了 - p_開始;
            var l_重みの位置 = C_塩基数のバイト数 + ((l_塩基数 + 3) >> 2);
            var l_書く先 = this.Get_書く先(p_束, l_重みの位置 + (this._重み群 is null ? 0 : (l_塩基数 - p_k長 + 1) * C_重みのバイト数));
            BinaryPrimitives.WriteUInt16LittleEndian(l_書く先, (ushort)l_塩基数);
            詰めた塩基.V_写す_バイト列(this._語, p_開始, l_塩基数, l_書く先[C_塩基数のバイト数..l_重みの位置]);

            if (this._重み群 is not null)
            {
                MemoryMarshal.AsBytes(this._重み群.AsSpan(p_開始, l_塩基数 - p_k長 + 1)).CopyTo(l_書く先[l_重みの位置..]);
            }
        }

        /// <summary>
        /// 束の塊に場所を取る、足りなければ新しい塊に替える
        /// </summary>
        /// <param name="p_束"></param>
        /// <param name="p_バイト数"></param>
        /// <returns></returns>
        private Span<byte> Get_書く先(int p_束, int p_バイト数)
        {
            ref var l_塊 = ref this._今の塊[p_束];
            if (l_塊.A_バイト列 is null || l_塊.A_長さ + p_バイト数 > C_塊のバイト数)
            {
                if (l_塊.A_長さ > 0)
                {
                    this._塊群[p_束].Add(l_塊);
                }

                var l_大きさ = Math.Max(C_塊のバイト数, p_バイト数);
                if (this._割り当て済み + l_大きさ > this._確保した分.Length)
                {
                    this._確保した分 = GC.AllocateUninitializedArray<byte>(C_まとめて確保するバイト数);
                    this._割り当て済み = 0;
                }

                l_塊 = new 束の塊(this._確保した分, this._割り当て済み, 0);
                this._割り当て済み += l_大きさ;
            }

            var l_書く先 = l_塊.A_バイト列.AsSpan(l_塊.A_開始 + l_塊.A_長さ, p_バイト数);
            l_塊 = l_塊 with
            {
                A_長さ = l_塊.A_長さ + p_バイト数
            };
            return l_書く先;
        }

        #endregion
    }
}
