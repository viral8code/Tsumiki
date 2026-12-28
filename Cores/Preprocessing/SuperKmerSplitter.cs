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
        /// 読んでいるリードの塩基の 2 bit 値
        /// </summary>
        private byte[] _塩基の値 = [];

        /// <summary>
        /// 読んでいるリードの、位置ごとの部分配列を混ぜた値
        /// </summary>
        private ulong[] _混ぜた値 = [];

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

            if (this._塩基の値.Length < p_配列.Length)
            {
                this._塩基の値 = new byte[p_配列.Length];
                this._混ぜた値 = new ulong[p_配列.Length];
            }

            var l_マスク = (1UL << (2 * this._部分配列の長さ)) - 1UL;
            var l_先頭の桁 = 2 * (this._部分配列の長さ - 1);
            var (l_順, l_逆) = (0UL, 0UL);
            var l_有効数 = 0;
            var (l_最小の位置, l_最小の値) = (-1, 0UL);
            var (l_今の束, l_並びの開始) = (-1, 0);
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_塩基ID = p_クオリティ is not null && p_クオリティ[l_位置] < p_品質下限 ? Consts.無効な塩基 : Util.Get_塩基ID(p_配列[l_位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    this.V_書く(l_今の束, l_並びの開始, l_位置);
                    l_今の束 = -1;
                    l_有効数 = 0;
                    continue;
                }

                var l_値 = l_塩基ID - 1UL;
                this._塩基の値[l_位置] = (byte)l_値;
                l_順 = ((l_順 << 2) | l_値) & l_マスク;
                l_逆 = (l_逆 >> 2) | ((l_値 ^ 3UL) << l_先頭の桁);
                if (++l_有効数 < this._部分配列の長さ)
                {
                    continue;
                }

                var l_部分配列の位置 = l_位置 - this._部分配列の長さ + 1;
                var l_混ぜた値 = ブルームフィルタ.Get_混合(Math.Min(l_順, l_逆));
                this._混ぜた値[l_部分配列の位置] = l_混ぜた値;
                if (l_有効数 < p_k長)
                {
                    continue;
                }

                var l_kmerの開始 = l_位置 - p_k長 + 1;
                if (l_有効数 == p_k長 || l_最小の位置 < l_kmerの開始)
                {
                    (l_最小の位置, l_最小の値) = this.Get_最小(l_kmerの開始, l_部分配列の位置);
                }
                else if (l_混ぜた値 <= l_最小の値)
                {
                    (l_最小の位置, l_最小の値) = (l_部分配列の位置, l_混ぜた値);
                }

                var l_束 = this._重み群 is { } l_重み群 && l_重み群[l_kmerの開始] == 0 ? -1 : (int)(l_最小の値 & (C_束の数 - 1));
                if (l_束 != l_今の束 || l_位置 - l_並びの開始 >= C_並びの塩基数の上限)
                {
                    this.V_書く(l_今の束, l_並びの開始, l_位置);
                    (l_今の束, l_並びの開始) = (l_束, l_kmerの開始);
                }
            }

            this.V_書く(l_今の束, l_並びの開始, p_配列.Length);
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
        /// 範囲の中で最も小さい混ぜた値と、その最も後ろの位置
        /// </summary>
        /// <param name="p_最初">範囲の最初の位置</param>
        /// <param name="p_最後">範囲の最後の位置 (含む)</param>
        /// <returns></returns>
        private (int A_位置, ulong A_値) Get_最小(int p_最初, int p_最後)
        {
            var l_位置 = p_最初;
            var l_値 = this._混ぜた値[p_最初];
            for (var l_次の位置 = p_最初 + 1; l_次の位置 <= p_最後; l_次の位置++)
            {
                if (this._混ぜた値[l_次の位置] <= l_値)
                {
                    (l_位置, l_値) = (l_次の位置, this._混ぜた値[l_次の位置]);
                }
            }

            return (l_位置, l_値);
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
            var l_塩基群 = this._塩基の値.AsSpan(p_開始, l_塩基数);
            var l_位置 = 0;
            for (var l_バイト = C_塩基数のバイト数; l_バイト < l_重みの位置; l_バイト++)
            {
                var l_詰めた値 = 0;
                for (var l_桁 = 0; l_桁 < 8 && l_位置 < l_塩基数; l_桁 += 2)
                {
                    l_詰めた値 |= l_塩基群[l_位置++] << l_桁;
                }

                l_書く先[l_バイト] = (byte)l_詰めた値;
            }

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
