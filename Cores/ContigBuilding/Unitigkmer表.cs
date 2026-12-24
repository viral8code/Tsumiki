using System.Collections;
using System.Diagnostics.CodeAnalysis;
using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Core
{
    /// <summary>
    /// unitig の k-mer から (符号付きの unitig 番号, 開始位置) を引く表 (キーを持たず、ハッシュと番号と位置だけを持ち、一致は unitig の配列で確かめる)
    /// </summary>
    internal sealed class Unitigkmer表 : IReadOnlyDictionary<KmerKey, (int A_unitigID, int A_開始位置)>
    {
        #region 定数

        /// <summary>
        /// 空きの番地の番号
        /// </summary>
        private const int C_空き = 0;

        /// <summary>
        /// 曖昧の印 (位置の最上位のビット)
        /// </summary>
        private const int C_曖昧の印 = int.MinValue;

        /// <summary>
        /// 1 語に詰める塩基の数
        /// </summary>
        private const int C_語の塩基数 = 32;

        /// <summary>
        /// 1 語のビット数
        /// </summary>
        private const int C_語のビット数 = 64;

        /// <summary>
        /// 番地を散らす乗数 (黄金比)
        /// </summary>
        private const uint C_番地の乗数 = 0x9E37_79B1u;

        /// <summary>
        /// 表の最小の大きさのビット数
        /// </summary>
        private const int C_最小のビット数 = 4;

        /// <summary>
        /// 詰まりの上限の分母 (件数 × 分母 / 分子 以上の大きさにする。0.6)
        /// </summary>
        private const long C_詰まりの分母 = 5L;

        /// <summary>
        /// 詰まりの上限の分子
        /// </summary>
        private const long C_詰まりの分子 = 3L;

        /// <summary>
        /// 順鎖の配列の番号の倍率 (順鎖は 2 × 番号、逆鎖は 2 × 番号 + 1)
        /// </summary>
        private const int C_鎖の数 = 2;

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 1 つの k-mer の語の数
        /// </summary>
        private readonly int _語数;

        /// <summary>
        /// 曖昧な k-mer を引いたときに返す番号
        /// </summary>
        private readonly int _曖昧kmerの番兵;

        /// <summary>
        /// unitig の配列 (先頭の 2 つは空、番号 n の順鎖が 2n、逆鎖が 2n + 1)
        /// </summary>
        private readonly List<string> _配列群;

        /// <summary>
        /// 配列ごとの 2 ビットに詰めた写し (A・C・G・T 以外を含む配列は null)
        /// </summary>
        private ulong[]?[] _詰め群 = [];

        /// <summary>
        /// 番地ごとのハッシュ
        /// </summary>
        private int[] _ハッシュ = [];

        /// <summary>
        /// 番地ごとの符号付きの unitig 番号 (0 は空き)
        /// </summary>
        private int[] _番号 = [];

        /// <summary>
        /// 番地ごとの開始位置 (最上位のビットは曖昧の印)
        /// </summary>
        private int[] _位置 = [];

        /// <summary>
        /// 番地のマスク
        /// </summary>
        private int _マスク;

        /// <summary>
        /// 番地を求めるときの右シフト量
        /// </summary>
        private int _シフト;

        /// <summary>
        /// 登録した k-mer の数
        /// </summary>
        private int _件数;

        /// <summary>
        /// 配列ごとの、その位置の k-mer を引くとその位置そのものが返るかの印 (1 位置 1 bit)
        /// </summary>
        private ulong[][] _素直な位置 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 登録した k-mer の数
        /// </summary>
        public int Count => this._件数;

        /// <summary>
        /// 登録した k-mer (表を走査して作り直す)
        /// </summary>
        public IEnumerable<KmerKey> Keys => this.Select(static x => x.Key);

        /// <summary>
        /// 登録した値 (表を走査する)
        /// </summary>
        public IEnumerable<(int A_unitigID, int A_開始位置)> Values => this.Select(static x => x.Value);

        /// <summary>
        /// k-mer に対応する値 (無ければ例外)
        /// </summary>
        /// <param name="p_キー">引く k-mer</param>
        /// <returns>(符号付きの unitig 番号, 開始位置)</returns>
        public (int A_unitigID, int A_開始位置) this[KmerKey p_キー] => this.TryGetValue(p_キー, out var l_値) ? l_値 : throw new KeyNotFoundException();

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の表を作る (登録は <see cref="V_登録_全unitig"/>)
        /// </summary>
        /// <param name="p_配列群">unitig の配列 (先頭の 2 つは空、番号 n の順鎖が 2n、逆鎖が 2n + 1)。あとから足されてもよいが、登録した番号の配列は変えない</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_曖昧kmerの番兵">曖昧な k-mer を引いたときに返す番号</param>
        public Unitigkmer表(List<string> p_配列群, int p_k長, int p_曖昧kmerの番兵)
        {
            this._配列群 = p_配列群;
            this._k長 = p_k長;
            this._語数 = (p_k長 + C_語の塩基数 - 1) / C_語の塩基数;
            this._曖昧kmerの番兵 = p_曖昧kmerの番兵;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// すべての unitig の k-mer を、番号の順に、位置ごとに順鎖・逆鎖の順で登録する (同じ k-mer が違う unitig にあれば曖昧の印を付ける)
        /// </summary>
        /// <param name="p_スレッド数">ハッシュを並列に求めるスレッド数</param>
        /// <returns>曖昧の印を付けた回数</returns>
        public int V_登録_全unitig(int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            this._詰め群 = new ulong[]?[this._配列群.Count];
            _ = Parallel.For(C_鎖の数, this._配列群.Count, l_並列, i => this._詰め群[i] = Get_詰めた写し(this._配列群[i]));
            var l_unitig数 = (this._配列群.Count - C_鎖の数) / C_鎖の数;
            var l_上限件数 = 0L;
            for (var l_ID = 1; l_ID <= l_unitig数; l_ID++)
            {
                l_上限件数 += C_鎖の数 * (long)Math.Max(0, this._配列群[C_鎖の数 * l_ID].Length - this._k長 + 1);
            }

            this.V_用意_表(l_上限件数);
            var l_ハッシュ群 = new int[]?[l_unitig数 + 1];
            _ = Parallel.For(1, l_unitig数 + 1, l_並列, l_ID =>
            {
                var l_長さ = this._配列群[C_鎖の数 * l_ID].Length;
                var l_位置数 = Math.Max(0, l_長さ - this._k長 + 1);
                var l_ハッシュ = new int[C_鎖の数 * l_位置数];
                for (var l_位置 = 0; l_位置 < l_位置数; l_位置++)
                {
                    l_ハッシュ[C_鎖の数 * l_位置] = this.Get_ハッシュ(C_鎖の数 * l_ID, l_位置);
                    l_ハッシュ[(C_鎖の数 * l_位置) + 1] = this.Get_ハッシュ((C_鎖の数 * l_ID) + 1, l_長さ - this._k長 - l_位置);
                }

                l_ハッシュ群[l_ID] = l_ハッシュ;
            });
            var l_曖昧数 = 0;
            for (var l_ID = 1; l_ID <= l_unitig数; l_ID++)
            {
                var l_長さ = this._配列群[C_鎖の数 * l_ID].Length;
                var l_ハッシュ = l_ハッシュ群[l_ID]!;
                for (var l_位置 = 0; l_位置 < l_ハッシュ.Length / C_鎖の数; l_位置++)
                {
                    l_曖昧数 += this.V_登録(l_ハッシュ[C_鎖の数 * l_位置], l_ID, l_位置);
                    l_曖昧数 += this.V_登録(l_ハッシュ[(C_鎖の数 * l_位置) + 1], -l_ID, l_長さ - this._k長 - l_位置);
                }

                l_ハッシュ群[l_ID] = null;
            }

            this.V_用意_素直な位置();
            return l_曖昧数;
        }

        /// <summary>
        /// k-mer に対応する (符号付きの unitig 番号, 開始位置) を引く (曖昧な k-mer は (番兵, 0))
        /// </summary>
        /// <param name="p_キー">引く k-mer</param>
        /// <param name="p_値">見つかった値</param>
        /// <returns>登録されていれば真</returns>
        public bool TryGetValue(KmerKey p_キー, [MaybeNullWhen(false)] out (int A_unitigID, int A_開始位置) p_値)
        {
            p_値 = default;
            if (this._件数 == 0 || p_キー.A_長さ != this._k長)
            {
                return false;
            }

            var l_ハッシュ = p_キー.GetHashCode();
            for (var l_番地 = this.Get_番地(l_ハッシュ); this._番号[l_番地] != C_空き; l_番地 = (l_番地 + 1) & this._マスク)
            {
                if (this._ハッシュ[l_番地] == l_ハッシュ && this.Is一致(l_番地, p_キー))
                {
                    p_値 = this.Get_値(l_番地);
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// k-mer が登録されているか
        /// </summary>
        /// <param name="p_キー">調べる k-mer</param>
        /// <returns>登録されていれば真</returns>
        public bool ContainsKey(KmerKey p_キー)
        {
            return this.TryGetValue(p_キー, out _);
        }

        /// <summary>
        /// 登録した k-mer と値を、表の番地の順に返す (k-mer は配列から作り直す)
        /// </summary>
        /// <returns>k-mer と値の組</returns>
        public IEnumerator<KeyValuePair<KmerKey, (int A_unitigID, int A_開始位置)>> GetEnumerator()
        {
            for (var l_番地 = 0; l_番地 < this._番号.Length; l_番地++)
            {
                if (this._番号[l_番地] != C_空き)
                {
                    var l_位置 = this._位置[l_番地] & int.MaxValue;
                    yield return new(new KmerKey(this._配列群[Get_配列番号(this._番号[l_番地])].AsSpan(l_位置, this._k長)), this.Get_値(l_番地));
                }
            }
        }

        /// <summary>
        /// 登録した k-mer と値を、表の番地の順に返す
        /// </summary>
        /// <returns>k-mer と値の組</returns>
        IEnumerator IEnumerable.GetEnumerator()
        {
            return this.GetEnumerator();
        }

        /// <summary>
        /// 表を空にして、確保した領域を放す
        /// </summary>
        public void V_解放()
        {
            this._ハッシュ = [];
            this._番号 = [];
            this._位置 = [];
            this._詰め群 = [];
            this._素直な位置 = [];
            this._件数 = 0;
        }

        /// <summary>
        /// 引いて得た位置の k-mer から先で、塩基が配列と一致し続け、引いても 1 つずつ先の位置が返る k-mer の数
        /// </summary>
        /// <param name="p_unitigID">引いて得た unitig の番号 (逆鎖は負)</param>
        /// <param name="p_位置">引いて得た位置</param>
        /// <param name="p_続きの塩基">その k-mer の次からの塩基</param>
        /// <returns></returns>
        public int Get_続く数(int p_unitigID, int p_位置, ReadOnlySpan<char> p_続きの塩基)
        {
            var l_配列番号 = Get_配列番号(p_unitigID);
            var l_一致した数 = p_続きの塩基.CommonPrefixLength(this._配列群[l_配列番号].AsSpan(p_位置 + this._k長));
            var l_印 = this._素直な位置[l_配列番号];
            var l_数 = 0;
            while (l_数 < l_一致した数)
            {
                var l_次の位置 = p_位置 + 1 + l_数;
                var l_続く印 = BitOperations.TrailingZeroCount(~(l_印[l_次の位置 >> 6] >> (l_次の位置 & 63)));
                var l_語の残り = 64 - (l_次の位置 & 63);
                l_数 += Math.Min(l_続く印, l_語の残り);
                if (l_続く印 < l_語の残り)
                {
                    break;
                }
            }

            return Math.Min(l_数, l_一致した数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表に残った、曖昧でない k-mer の位置に印を付ける
        /// </summary>
        private void V_用意_素直な位置()
        {
            this._素直な位置 = [.. this._配列群.Select(static x => new ulong[(x.Length >> 6) + 1])];
            for (var l_番地 = 0; l_番地 < this._番号.Length; l_番地++)
            {
                if (this._番号[l_番地] != C_空き && (this._位置[l_番地] & C_曖昧の印) == 0)
                {
                    this._素直な位置[Get_配列番号(this._番号[l_番地])][this._位置[l_番地] >> 6] |= 1UL << (this._位置[l_番地] & 63);
                }
            }
        }

        /// <summary>
        /// 符号付きの unitig 番号から、配列群の番号を求める (順鎖は 2n、逆鎖は 2n + 1)
        /// </summary>
        /// <param name="p_番号">符号付きの unitig 番号</param>
        /// <returns>配列群の番号</returns>
        private static int Get_配列番号(int p_番号)
        {
            return p_番号 > 0 ? C_鎖の数 * p_番号 : (C_鎖の数 * -p_番号) + 1;
        }

        /// <summary>
        /// 配列を KmerKey と同じ並び (先頭の塩基を上位に 2 ビットずつ) で詰めた写しを作る (末尾に 0 の語を 1 つ足す。A・C・G・T 以外を含めば null)
        /// </summary>
        /// <param name="p_配列">詰める配列</param>
        /// <returns>詰めた写し</returns>
        private static ulong[]? Get_詰めた写し(string p_配列)
        {
            var l_写し = new ulong[(p_配列.Length / C_語の塩基数) + 2];
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[l_配列の位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                l_写し[l_配列の位置 / C_語の塩基数] |= (l_塩基ID - 1UL) << ((C_語の塩基数 - 1 - (l_配列の位置 % C_語の塩基数)) * 2);
            }

            return l_写し;
        }

        /// <summary>
        /// 件数の上限から、詰まりが上限を超えない 2 のべき乗の大きさで表を用意する
        /// </summary>
        /// <param name="p_上限件数">登録する件数の上限</param>
        private void V_用意_表(long p_上限件数)
        {
            var l_ビット数 = C_最小のビット数;
            while ((1L << l_ビット数) * C_詰まりの分子 < p_上限件数 * C_詰まりの分母)
            {
                l_ビット数++;
            }

            var l_大きさ = 1 << l_ビット数;
            this._ハッシュ = new int[l_大きさ];
            this._番号 = new int[l_大きさ];
            this._位置 = new int[l_大きさ];
            this._マスク = l_大きさ - 1;
            this._シフト = 32 - l_ビット数;
            this._件数 = 0;
        }

        /// <summary>
        /// ハッシュから最初に見る番地を求める
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        /// <returns>番地</returns>
        private int Get_番地(int p_ハッシュ)
        {
            return (int)(((uint)p_ハッシュ * C_番地の乗数) >> this._シフト);
        }

        /// <summary>
        /// 1 件を登録する (同じ k-mer が無ければ入れる。違う番号で既にあれば曖昧の印を付ける)
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        /// <param name="p_番号">符号付きの unitig 番号</param>
        /// <param name="p_位置">開始位置</param>
        /// <returns>曖昧の印を付けたら 1、それ以外は 0</returns>
        private int V_登録(int p_ハッシュ, int p_番号, int p_位置)
        {
            var l_配列番号 = Get_配列番号(p_番号);
            var l_番地 = this.Get_番地(p_ハッシュ);
            for (; this._番号[l_番地] != C_空き; l_番地 = (l_番地 + 1) & this._マスク)
            {
                if (this._ハッシュ[l_番地] != p_ハッシュ || !this.Is一致(l_番地, l_配列番号, p_位置))
                {
                    continue;
                }

                if ((this._位置[l_番地] & C_曖昧の印) != 0 || this._番号[l_番地] == p_番号)
                {
                    return 0;
                }

                this._位置[l_番地] |= C_曖昧の印;
                return 1;
            }

            this._ハッシュ[l_番地] = p_ハッシュ;
            this._番号[l_番地] = p_番号;
            this._位置[l_番地] = p_位置;
            this._件数++;
            return 0;
        }

        /// <summary>
        /// 番地の値 (曖昧なら (番兵, 0))
        /// </summary>
        /// <param name="p_番地">番地</param>
        /// <returns>(符号付きの unitig 番号, 開始位置)</returns>
        private (int A_unitigID, int A_開始位置) Get_値(int p_番地)
        {
            return (this._位置[p_番地] & C_曖昧の印) != 0 ? (this._曖昧kmerの番兵, 0) : (this._番号[p_番地], this._位置[p_番地]);
        }

        /// <summary>
        /// 番地の k-mer が、配列の位置から始まる k-mer と同じか
        /// </summary>
        /// <param name="p_番地">番地</param>
        /// <param name="p_配列番号">比べる配列の番号</param>
        /// <param name="p_位置">比べる開始位置</param>
        /// <returns>同じなら真</returns>
        private bool Is一致(int p_番地, int p_配列番号, int p_位置)
        {
            var l_配列番号 = Get_配列番号(this._番号[p_番地]);
            var l_位置 = this._位置[p_番地] & int.MaxValue;
            for (var l_窓 = 0; l_窓 < this._語数; l_窓++)
            {
                if (this.Get_語(l_配列番号, l_位置, l_窓) != this.Get_語(p_配列番号, p_位置, l_窓))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 番地の k-mer が、引く k-mer と同じか
        /// </summary>
        /// <param name="p_番地">番地</param>
        /// <param name="p_キー">引く k-mer</param>
        /// <returns>同じなら真</returns>
        private bool Is一致(int p_番地, KmerKey p_キー)
        {
            var l_配列番号 = Get_配列番号(this._番号[p_番地]);
            var l_位置 = this._位置[p_番地] & int.MaxValue;
            for (var l_窓 = 0; l_窓 < this._語数; l_窓++)
            {
                if (this.Get_語(l_配列番号, l_位置, l_窓) != p_キー.Get_語(l_窓))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 配列の位置から始まる k-mer の、KmerKey と同じ詰め方の w 番目の語
        /// </summary>
        /// <param name="p_配列番号">配列の番号</param>
        /// <param name="p_位置">k-mer の開始位置</param>
        /// <param name="p_語番号">語の番号</param>
        /// <returns>詰めた語</returns>
        private ulong Get_語(int p_配列番号, int p_位置, int p_語番号)
        {
            var l_開始 = p_位置 + (p_語番号 * C_語の塩基数);
            var l_塩基数 = Math.Min(C_語の塩基数, this._k長 - (p_語番号 * C_語の塩基数));
            if (this._詰め群[p_配列番号] is not { } l_写し)
            {
                var l_配列 = this._配列群[p_配列番号];
                var l_語 = 0UL;
                for (var l_塩基 = 0; l_塩基 < l_塩基数; l_塩基++)
                {
                    l_語 |= (Util.Get_塩基ID(l_配列[l_開始 + l_塩基]) - 1UL) << ((C_語の塩基数 - 1 - l_塩基) * 2);
                }

                return l_語;
            }

            var l_語番地 = l_開始 / C_語の塩基数;
            var l_ずれ = l_開始 % C_語の塩基数 * 2;
            var l_取り出し = l_ずれ == 0 ? l_写し[l_語番地] : (l_写し[l_語番地] << l_ずれ) | (l_写し[l_語番地 + 1] >> (C_語のビット数 - l_ずれ));
            return l_塩基数 == C_語の塩基数 ? l_取り出し : l_取り出し & (ulong.MaxValue << (C_語のビット数 - (l_塩基数 * 2)));
        }

        /// <summary>
        /// 配列の位置から始まる k-mer の、KmerKey.GetHashCode と同じハッシュ
        /// </summary>
        /// <param name="p_配列番号">配列の番号</param>
        /// <param name="p_位置">k-mer の開始位置</param>
        /// <returns>ハッシュ</returns>
        private int Get_ハッシュ(int p_配列番号, int p_位置)
        {
            var l_ハッシュ = KmerKey.C_ハッシュの初期値 ^ (ulong)this._k長;
            for (var l_窓 = 0; l_窓 < this._語数; l_窓++)
            {
                l_ハッシュ ^= this.Get_語(p_配列番号, p_位置, l_窓);
                l_ハッシュ *= KmerKey.C_ハッシュの乗数;
            }

            return KmerKey.Get_畳んだハッシュ(l_ハッシュ);
        }

        #endregion
    }
}
