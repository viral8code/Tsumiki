using System.Collections;
using System.Collections.Concurrent;
using System.Diagnostics.CodeAnalysis;
using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Models.ContigBuilding;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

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

        /// <summary>
        /// これより小さい表は、区切らずに 1 つのスレッドで登録する
        /// </summary>
        private const int C_区切って登録する最小の大きさ = 1 << 12;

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
        /// 番地ごとの件 (番号が 0 なら空き)
        /// </summary>
        private Unitigkmerの件[] _件群 = [];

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
            var l_曖昧数 = this.Get_登録した曖昧数(l_ハッシュ群, l_並列);
            this.V_用意_素直な位置(l_並列);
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
            for (var l_番地 = this.Get_番地(l_ハッシュ); this._件群[l_番地] is { A_番号: not C_空き } l_件; l_番地 = (l_番地 + 1) & this._マスク)
            {
                if (l_件.A_ハッシュ == l_ハッシュ && this.Is一致(l_件, p_キー))
                {
                    p_値 = this.Get_値(l_件);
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
            foreach (var l_件 in this._件群)
            {
                if (l_件.A_番号 != C_空き)
                {
                    yield return new(new KmerKey(this._配列群[Get_配列番号(l_件.A_番号)].AsSpan(l_件.A_位置, this._k長)), this.Get_値(l_件));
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
            this._件群 = [];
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
        /// ハッシュを求めたすべての k-mer を並列に登録する<br/>
        /// 番地をスレッドの数に区切り、どのスレッドも番号の順に見て、初めの番地が自分の区切りに入る k-mer だけを入れる (同じ k-mer は必ず同じ区切りに入る)。区切りからあふれるものは、あとで 1 つずつ入れる<br/>
        /// 確保したばかりの場所を先に読むと、書くときに全スレッドの番地の控えを捨てさせることになるので、初めに自分の区切りを 0 で書く
        /// </summary>
        /// <param name="p_ハッシュ群">unitig の番号ごとの、位置の順に順鎖・逆鎖と並べたハッシュ</param>
        /// <param name="p_並列">並列の設定</param>
        /// <returns>曖昧の印を付けた回数</returns>
        private int Get_登録した曖昧数(int[]?[] p_ハッシュ群, ParallelOptions p_並列)
        {
            var l_区切り数 = this._件群.Length < C_区切って登録する最小の大きさ ? 1 : p_並列.MaxDegreeOfParallelism;
            var l_曖昧数 = 0;
            var l_登録数 = 0;
            var l_あふれた件群 = new List<Unitigkmerの件>[l_区切り数];
            _ = Parallel.For(0, l_区切り数, p_並列, l_区切り =>
            {
                var l_始まり = (int)((long)this._件群.Length * l_区切り / l_区切り数);
                var l_終わり = (int)((long)this._件群.Length * (l_区切り + 1) / l_区切り数);
                var (l_曖昧, l_登録) = (0, 0);
                this._件群.AsSpan(l_始まり, l_終わり - l_始まり).Clear();
                List<Unitigkmerの件> l_あふれ = [];
                for (var l_ID = 1; l_ID < p_ハッシュ群.Length; l_ID++)
                {
                    var l_終わりの位置 = this._配列群[C_鎖の数 * l_ID].Length - this._k長;
                    var l_ハッシュ = p_ハッシュ群[l_ID]!;
                    for (var l_番目 = 0; l_番目 < l_ハッシュ.Length; l_番目++)
                    {
                        var l_番地 = this.Get_番地(l_ハッシュ[l_番目]);
                        if (l_番地 < l_始まり || l_番地 >= l_終わり)
                        {
                            continue;
                        }

                        var l_位置 = l_番目 / C_鎖の数;
                        var l_件 = l_番目 % C_鎖の数 == 0 ? new Unitigkmerの件(l_ハッシュ[l_番目], l_ID, l_位置) : new Unitigkmerの件(l_ハッシュ[l_番目], -l_ID, l_終わりの位置 - l_位置);
                        V_数える(this.Get_登録結果(l_件, l_番地, l_終わり), l_件, l_あふれ, ref l_登録, ref l_曖昧);
                    }
                }

                l_あふれた件群[l_区切り] = l_あふれ;
                _ = Interlocked.Add(ref l_曖昧数, l_曖昧);
                _ = Interlocked.Add(ref l_登録数, l_登録);
            });
            foreach (var l_件 in l_あふれた件群.SelectMany(static x => x))
            {
                V_数える(this.Get_登録結果(l_件, this.Get_番地(l_件.A_ハッシュ), int.MaxValue), l_件, null, ref l_登録数, ref l_曖昧数);
            }

            this._件数 = l_登録数;
            return l_曖昧数;
        }

        /// <summary>
        /// 1 件の登録の結果を数える
        /// </summary>
        /// <param name="p_結果">登録の結果</param>
        /// <param name="p_件">登録しようとした件</param>
        /// <param name="p_あふれ">区切りからあふれた件を溜める所</param>
        /// <param name="p_登録数">新しく入れた数</param>
        /// <param name="p_曖昧数">曖昧の印を付けた数</param>
        private static void V_数える(登録結果 p_結果, Unitigkmerの件 p_件, List<Unitigkmerの件>? p_あふれ, ref int p_登録数, ref int p_曖昧数)
        {
            switch (p_結果)
            {
                case 登録結果.新しい:
                    p_登録数++;
                    break;
                case 登録結果.曖昧にした:
                    p_曖昧数++;
                    break;
                case 登録結果.あふれた:
                    p_あふれ!.Add(p_件);
                    break;
                case 登録結果.そのまま:
                default:
                    break;
            }
        }

        /// <summary>
        /// 表に残った、曖昧でない k-mer の位置に印を付ける
        /// </summary>
        /// <param name="p_並列">並列の設定</param>
        private void V_用意_素直な位置(ParallelOptions p_並列)
        {
            this._素直な位置 = [.. this._配列群.Select(static x => new ulong[(x.Length >> 6) + 1])];
            _ = Parallel.ForEach(Partitioner.Create(0, this._件群.Length), p_並列, l_範囲 =>
            {
                for (var l_番地 = l_範囲.Item1; l_番地 < l_範囲.Item2; l_番地++)
                {
                    var l_件 = this._件群[l_番地];
                    if (l_件.A_番号 != C_空き && !l_件.A_Is曖昧)
                    {
                        _ = Interlocked.Or(ref this._素直な位置[Get_配列番号(l_件.A_番号)][l_件.A_位置 >> 6], 1UL << (l_件.A_位置 & 63));
                    }
                }
            });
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
            if (!塩基の詰め込み.Is詰められる(p_配列))
            {
                return null;
            }

            var l_写し = new ulong[塩基の詰め込み.Get_語数(p_配列.Length)];
            塩基の詰め込み.V_詰める(p_配列, l_写し);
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
            this._件群 = new Unitigkmerの件[l_大きさ];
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
        /// <param name="p_件">登録する件</param>
        /// <param name="p_番地">初めに見る番地</param>
        /// <param name="p_終わり">ここまでに入れる所が無ければあふれたとする番地 (表より大きければ、表の初めへ戻って続ける)</param>
        /// <returns></returns>
        private 登録結果 Get_登録結果(Unitigkmerの件 p_件, int p_番地, int p_終わり)
        {
            var l_配列番号 = Get_配列番号(p_件.A_番号);
            for (var l_番地 = p_番地; l_番地 < p_終わり; l_番地 = p_終わり == int.MaxValue ? (l_番地 + 1) & this._マスク : l_番地 + 1)
            {
                ref var l_件 = ref this._件群[l_番地];
                if (l_件.A_番号 == C_空き)
                {
                    l_件 = p_件;
                    return 登録結果.新しい;
                }

                if (l_件.A_ハッシュ != p_件.A_ハッシュ || !this.Is一致(l_件, l_配列番号, p_件.A_位置))
                {
                    continue;
                }

                if (l_件.A_Is曖昧 || l_件.A_番号 == p_件.A_番号)
                {
                    return 登録結果.そのまま;
                }

                l_件 = l_件.Get_曖昧にした件();
                return 登録結果.曖昧にした;
            }

            return 登録結果.あふれた;
        }

        /// <summary>
        /// 件の値 (曖昧なら (番兵, 0))
        /// </summary>
        /// <param name="p_件">件</param>
        /// <returns>(符号付きの unitig 番号, 開始位置)</returns>
        private (int A_unitigID, int A_開始位置) Get_値(Unitigkmerの件 p_件)
        {
            return p_件.A_Is曖昧 ? (this._曖昧kmerの番兵, 0) : (p_件.A_番号, p_件.A_位置);
        }

        /// <summary>
        /// 件の k-mer が、配列の位置から始まる k-mer と同じか
        /// </summary>
        /// <param name="p_件">件</param>
        /// <param name="p_配列番号">比べる配列の番号</param>
        /// <param name="p_位置">比べる開始位置</param>
        /// <returns>同じなら真</returns>
        private bool Is一致(Unitigkmerの件 p_件, int p_配列番号, int p_位置)
        {
            var l_配列番号 = Get_配列番号(p_件.A_番号);
            for (var l_窓 = 0; l_窓 < this._語数; l_窓++)
            {
                if (this.Get_語(l_配列番号, p_件.A_位置, l_窓) != this.Get_語(p_配列番号, p_位置, l_窓))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 件の k-mer が、引く k-mer と同じか
        /// </summary>
        /// <param name="p_件">件</param>
        /// <param name="p_キー">引く k-mer</param>
        /// <returns>同じなら真</returns>
        private bool Is一致(Unitigkmerの件 p_件, KmerKey p_キー)
        {
            var l_配列番号 = Get_配列番号(p_件.A_番号);
            for (var l_窓 = 0; l_窓 < this._語数; l_窓++)
            {
                if (this.Get_語(l_配列番号, p_件.A_位置, l_窓) != p_キー.Get_語(l_窓))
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

            var l_取り出し = 塩基の詰め込み.Get_語(l_写し, l_開始);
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
