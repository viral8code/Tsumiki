using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer 集合を分岐の無い区間にまとめ、2 つの k-mer を繋ぐただ 1 つの経路を区間ごとに探す<br/>
    /// ConstrainedPathFinder と同じ答えを、反復の中でも k-mer を 1 つずつ辿らずに返す
    /// </summary>
    internal sealed class UnitigPathFinder
    {
        #region 定数

        /// <summary>
        /// 扱う k の上限 (これより長い k と偶数の k は扱わない)
        /// </summary>
        public const int C_k長の上限 = 64;

        /// <summary>
        /// k-mer の数に対する、位置の表の大きさの最小比
        /// </summary>
        private const long C_表の余裕 = 2;

        /// <summary>
        /// 位置の表の大きさの下限
        /// </summary>
        private const long C_表の大きさの下限 = 16;

        /// <summary>
        /// 位置の表の大きさの上限
        /// </summary>
        private const long C_表の大きさの上限 = 1L << 30;

        /// <summary>
        /// 区間の端から続く k-mer の数の上限
        /// </summary>
        private const int C_続きの上限 = 4;

        /// <summary>
        /// 該当が無いことを表す番号
        /// </summary>
        private const int C_無し = -1;

        /// <summary>
        /// 位置の表の番号を散らす乗数
        /// </summary>
        private const ulong C_散らす乗数 = 0x9E3779B97F4A7C15UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// スレッドごとに使い回す作業域
        /// </summary>
        [ThreadStatic]
        private static 区間探索作業域? _作業域;

        /// <summary>
        /// もとの k-mer 集合
        /// </summary>
        private readonly IKmerLookup _集合;

        /// <summary>
        /// k-mer の長さ
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 区間の塩基 ID を続けて並べたもの
        /// </summary>
        private readonly byte[] _塩基列;

        /// <summary>
        /// 区間ごとの、塩基の並びの中の開始位置 (最後に全体の長さを置く)
        /// </summary>
        private readonly int[] _区間の開始;

        /// <summary>
        /// k-mer の正規形から、塩基の並びの中の位置 + 1 を引く開番地の表 (空きは 0)
        /// </summary>
        private readonly int[] _位置の表;

        /// <summary>
        /// 向きつきの区間ごとに C_続きの上限 個ずつ並べた、端から続く向きつきの区間
        /// </summary>
        private readonly int[] _続き;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 区間の並びから、位置の表と区間の続きを作る
        /// </summary>
        /// <param name="p_集合">もとの k-mer 集合</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_区間群">区間の塩基 ID の並び (どの k-mer も、向きを区別せずにただ 1 度だけ現れる)</param>
        /// <param name="p_スレッド数">並べるスレッド数</param>
        private UnitigPathFinder(IKmerLookup p_集合, int p_k長, IReadOnlyList<byte[]> p_区間群, int p_スレッド数)
        {
            this._集合 = p_集合;
            this._k長 = p_k長;
            this._区間の開始 = new int[p_区間群.Count + 1];
            for (var l_区間 = 0; l_区間 < p_区間群.Count; l_区間++)
            {
                this._区間の開始[l_区間 + 1] = checked(this._区間の開始[l_区間] + p_区間群[l_区間].Length);
            }

            this._塩基列 = new byte[this._区間の開始[^1]];
            var l_kmer数 = this._塩基列.Length - ((long)p_区間群.Count * (p_k長 - 1));
            this._位置の表 = new int[BitOperations.RoundUpToPowerOf2((ulong)Math.Max(C_表の大きさの下限, l_kmer数 * C_表の余裕))];
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 };
            _ = Parallel.For(0, p_区間群.Count, l_並列, l_区間 =>
            {
                p_区間群[l_区間].CopyTo(this._塩基列, this._区間の開始[l_区間]);
                this.V_登録(l_区間);
            });
            this._続き = new int[p_区間群.Count * 2 * C_続きの上限];
            Array.Fill(this._続き, C_無し);
            _ = Parallel.For(0, p_区間群.Count * 2, l_並列, this.V_設定_続き);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer 集合を区間にまとめた探索器を作る
        /// </summary>
        /// <param name="p_集合">もとの k-mer 集合</param>
        /// <param name="p_正規形群">集合にあるすべての k-mer の、右詰めの正規形</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_スレッド数">並べるスレッド数</param>
        /// <returns>扱えない k か、大きすぎる集合なら null</returns>
        public static UnitigPathFinder? Get_探索器(IKmerLookup p_集合, IEnumerable<UInt128> p_正規形群, int p_k長, int p_スレッド数)
        {
            if (!Is対応(p_k長))
            {
                return null;
            }

            var l_スレッド数 = Math.Max(1, p_スレッド数);
            var l_kmer数 = 0L;
            List<byte[]> l_区間群;
            if (p_集合 is TrustedKmerIndex l_索引)
            {
                l_kmer数 = l_索引.A_信頼kmer数;
                l_区間群 = [.. new UnitigRoster(l_索引).Get_いまの一覧().Select(static x => x.A_塩基列)];
            }
            else
            {
                l_区間群 = p_正規形群.AsParallel().WithDegreeOfParallelism(l_スレッド数).SelectMany(x =>
                {
                    _ = Interlocked.Increment(ref l_kmer数);
                    return Get_始まる区間群(p_集合, x, p_k長);
                }).ToList();
            }

            var l_塩基数 = l_区間群.Sum(x => (long)x.Length);
            if (l_塩基数 > int.MaxValue / 2 || l_kmer数 * C_表の余裕 > C_表の大きさの上限)
            {
                return null;
            }

            var l_探索器 = new UnitigPathFinder(p_集合, p_k長, l_区間群, l_スレッド数);
            if (l_塩基数 - ((long)l_区間群.Count * (p_k長 - 1)) == l_kmer数)
            {
                return l_探索器;
            }

            var l_残り = l_探索器.Get_区間に無いkmer群(p_正規形群, l_スレッド数);
            if (p_集合 is TrustedKmerIndex)
            {
                l_区間群.AddRange(l_残り.SelectMany(x => Get_始まる区間群(p_集合, x, p_k長)));
                l_探索器 = new UnitigPathFinder(p_集合, p_k長, l_区間群, l_スレッド数);
                l_残り = l_探索器.Get_区間に無いkmer群(l_残り, l_スレッド数);
                if (l_残り.Length == 0)
                {
                    return l_探索器;
                }
            }

            l_区間群.AddRange(Get_環の区間群(p_集合, l_残り, p_k長));
            return new UnitigPathFinder(p_集合, p_k長, l_区間群, l_スレッド数);
        }

        /// <summary>
        /// この k を扱えるか (逆相補が自分と同じになる k-mer のある偶数の k は扱わない)
        /// </summary>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        public static bool Is対応(int p_k長)
        {
            return p_k長 is > 1 and <= C_k長の上限 && p_k長 % 2 == 1;
        }

        /// <summary>
        /// p_左のkmer から p_目標kmer まで、埋める長さが 0 以上 p_最大長 以下の経路がただ 1 つなら、その埋める配列を返す
        /// </summary>
        /// <param name="p_左のkmer">始まりの k-mer (塩基 ID)</param>
        /// <param name="p_目標kmer">終わりの k-mer (塩基 ID)</param>
        /// <param name="p_最大長">埋める長さの上限</param>
        /// <param name="p_状態数上限">k-mer と深さの組をいくつまで調べてよいか、越えたら経路は無いとみなす</param>
        /// <returns>無いか 2 つ以上あれば null</returns>
        public string? Get_経路(byte[] p_左のkmer, byte[] p_目標kmer, int p_最大長, int p_状態数上限)
        {
            var (l_左の区間, l_左の位置) = this.Get_位置(p_左のkmer);
            var (l_目標の区間, l_目標の位置) = this.Get_位置(p_目標kmer);
            if (l_左の区間 < 0 || l_目標の区間 < 0)
            {
                return this.Get_経路_kmerごと(p_左のkmer, p_目標kmer, p_最大長, p_状態数上限);
            }

            var l_最大深さ = p_最大長 + this._k長;
            var l_作業域 = Get_作業域(l_最大深さ);
            l_作業域.V_追加_起点(l_左の区間, l_左の位置);
            var l_着いた状態 = C_無し;
            var l_着いた深さ = C_無し;
            var l_続いている数 = 0;
            var l_調べた数 = 0L;
            for (var l_深さ = 0; l_深さ <= l_最大深さ; l_深さ++)
            {
                for (var l_状態 = l_作業域.Get_先頭(l_深さ); l_状態 >= 0; l_状態 = l_作業域.A_状態群[l_状態].A_次)
                {
                    l_続いている数++;
                    var (_, l_区間, l_位置, _, _) = l_作業域.A_状態群[l_状態];
                    var l_目標の深さ = l_区間 == l_目標の区間 && l_目標の位置 >= l_位置 ? l_深さ + l_目標の位置 - l_位置 : C_無し;
                    if (l_目標の深さ >= this._k長 && l_目標の深さ <= l_最大深さ)
                    {
                        if (l_着いた状態 >= 0)
                        {
                            return null;
                        }

                        l_着いた状態 = l_状態;
                        l_着いた深さ = l_目標の深さ;
                        l_作業域.A_終わる数[l_目標の深さ]++;
                        continue;
                    }

                    var l_端の深さ = l_深さ + this.Get_区間長(l_区間) - l_位置 - 1;
                    l_作業域.A_終わる数[Math.Min(l_端の深さ, l_最大深さ)]++;
                    if (l_端の深さ < l_最大深さ)
                    {
                        this.V_到達_続き(l_作業域, l_状態, l_区間, l_端の深さ + 1);
                    }
                }

                if (l_続いている数 == 0)
                {
                    break;
                }

                l_調べた数 += l_続いている数;
                if (l_調べた数 > p_状態数上限 && l_深さ < l_最大深さ && l_続いている数 > (l_着いた深さ == l_深さ ? 1 : 0))
                {
                    return null;
                }

                l_続いている数 -= l_作業域.A_終わる数[l_深さ];
            }

            return l_着いた状態 < 0 || Has多重到達(l_作業域, l_着いた状態) ? null : l_調べた数 > p_状態数上限 ? this.Get_経路_kmerごと(p_左のkmer, p_目標kmer, p_最大長, p_状態数上限) : this.Get_復元経路(l_作業域, l_着いた状態, l_着いた深さ);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// まだどの区間にも入っていない k-mer を集める
        /// </summary>
        /// <param name="p_正規形群">調べる k-mer の、右詰めの正規形</param>
        /// <param name="p_スレッド数">並べるスレッド数</param>
        /// <returns></returns>
        private UInt128[] Get_区間に無いkmer群(IEnumerable<UInt128> p_正規形群, int p_スレッド数)
        {
            return [.. p_正規形群.AsParallel().WithDegreeOfParallelism(p_スレッド数).Where(x => this.Get_位置(Get_塩基列(x, this._k長)).A_区間 < 0)];
        }

        /// <summary>
        /// この k-mer から始まる区間を、向きごとに求める (両端のどちらから見ても同じ区間になるので、片方だけを返す)
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_正規形">k-mer の右詰めの正規形</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>区間の塩基 ID の並び</returns>
        private static byte[][] Get_始まる区間群(IKmerLookup p_集合, UInt128 p_正規形, int p_k長)
        {
            var l_逆 = Get_逆相補(p_正規形, p_k長);
            var l_順向き = Is区間の先頭(p_集合, p_正規形, l_逆, p_k長) ? Get_区間(p_集合, p_正規形, l_逆, p_k長) : null;
            var l_逆向き = Is区間の先頭(p_集合, l_逆, p_正規形, p_k長) ? Get_区間(p_集合, l_逆, p_正規形, p_k長) : null;
            return l_順向き is null ? l_逆向き is null ? [] : [l_逆向き] : l_逆向き is null ? [l_順向き] : [l_順向き, l_逆向き];
        }

        /// <summary>
        /// 前の k-mer と 1 つの区間に続けられない k-mer か
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_順鎖">k-mer のパック値</param>
        /// <param name="p_逆鎖">逆相補のパック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static bool Is区間の先頭(IKmerLookup p_集合, UInt128 p_順鎖, UInt128 p_逆鎖, int p_k長)
        {
            return !Is続けられる(p_集合, p_逆鎖, p_順鎖, p_k長, out _, out _, out _);
        }

        /// <summary>
        /// 次の k-mer がただ 1 つで、その前もただ 1 つか (自分の逆相補へ折り返す所では区切る)
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_順鎖">k-mer のパック値</param>
        /// <param name="p_逆鎖">逆相補のパック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_次の順鎖">次の k-mer のパック値</param>
        /// <param name="p_次の逆鎖">次の k-mer の逆相補のパック値</param>
        /// <param name="p_塩基">足した塩基 ID</param>
        /// <returns></returns>
        private static bool Is続けられる(IKmerLookup p_集合, UInt128 p_順鎖, UInt128 p_逆鎖, int p_k長, out UInt128 p_次の順鎖, out UInt128 p_次の逆鎖, out byte p_塩基)
        {
            (p_次の順鎖, p_次の逆鎖) = (0, 0);
            p_塩基 = Get_ただ1つの続き(p_集合, p_順鎖, p_逆鎖, p_k長);
            if (p_塩基 == 0)
            {
                return false;
            }

            (p_次の順鎖, p_次の逆鎖) = Get_次(p_順鎖, p_逆鎖, p_塩基, p_k長);
            return p_次の順鎖 != p_逆鎖 && Get_ただ1つの続き(p_集合, p_次の逆鎖, p_次の順鎖, p_k長) != 0;
        }

        /// <summary>
        /// 集合にある次の k-mer がただ 1 つなら、その塩基 ID
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_順鎖">k-mer のパック値</param>
        /// <param name="p_逆鎖">逆相補のパック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>無いか 2 つ以上なら 0</returns>
        private static byte Get_ただ1つの続き(IKmerLookup p_集合, UInt128 p_順鎖, UInt128 p_逆鎖, int p_k長)
        {
            byte l_見つけた塩基 = 0;
            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                var (l_順, l_逆) = Get_次(p_順鎖, p_逆鎖, l_塩基, p_k長);
                if (!p_集合.Haskmer_正規形(0, UInt128.Min(l_順, l_逆)))
                {
                    continue;
                }

                if (l_見つけた塩基 != 0)
                {
                    return 0;
                }

                l_見つけた塩基 = l_塩基;
            }

            return l_見つけた塩基;
        }

        /// <summary>
        /// 末尾に 1 塩基足した k-mer と、その逆相補
        /// </summary>
        /// <param name="p_順鎖">k-mer のパック値</param>
        /// <param name="p_逆鎖">逆相補のパック値</param>
        /// <param name="p_塩基">足す塩基 ID</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static (UInt128 A_順鎖, UInt128 A_逆鎖) Get_次(UInt128 p_順鎖, UInt128 p_逆鎖, byte p_塩基, int p_k長)
        {
            var l_マスク = p_k長 == C_k長の上限 ? UInt128.MaxValue : ((UInt128)1 << (2 * p_k長)) - 1;
            return (((p_順鎖 << 2) | (UInt128)(p_塩基 - 1)) & l_マスク, (p_逆鎖 >> 2) | ((UInt128)(Consts.塩基ID.T - p_塩基) << (2 * (p_k長 - 1))));
        }

        /// <summary>
        /// 先頭の k-mer から、続けられるだけ続けた区間
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_順鎖">先頭の k-mer のパック値</param>
        /// <param name="p_逆鎖">先頭の k-mer の逆相補のパック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>反対の端から見たほうを採る区間なら null</returns>
        private static byte[]? Get_区間(IKmerLookup p_集合, UInt128 p_順鎖, UInt128 p_逆鎖, int p_k長)
        {
            List<byte> l_塩基列 = [.. Get_塩基列(p_順鎖, p_k長)];
            var (l_順鎖, l_逆鎖) = (p_順鎖, p_逆鎖);
            while (Is続けられる(p_集合, l_順鎖, l_逆鎖, p_k長, out var l_次の順鎖, out var l_次の逆鎖, out var l_塩基))
            {
                l_塩基列.Add(l_塩基);
                (l_順鎖, l_逆鎖) = (l_次の順鎖, l_次の逆鎖);
            }

            return p_順鎖 < l_逆鎖 ? [.. l_塩基列] : null;
        }

        /// <summary>
        /// 先頭になる k-mer の無い環を、1 周ずつ区間にする
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_正規形群">どの区間にも入っていない k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>区間の塩基 ID の並び</returns>
        private static List<byte[]> Get_環の区間群(IKmerLookup p_集合, UInt128[] p_正規形群, int p_k長)
        {
            List<byte[]> l_区間群 = [];
            HashSet<UInt128> l_済み = [];
            foreach (var l_正規形 in p_正規形群)
            {
                if (!l_済み.Add(l_正規形))
                {
                    continue;
                }

                List<byte> l_塩基列 = [.. Get_塩基列(l_正規形, p_k長)];
                var (l_順鎖, l_逆鎖) = (l_正規形, Get_逆相補(l_正規形, p_k長));
                while (Is続けられる(p_集合, l_順鎖, l_逆鎖, p_k長, out var l_次の順鎖, out var l_次の逆鎖, out var l_塩基) && l_済み.Add(UInt128.Min(l_次の順鎖, l_次の逆鎖)))
                {
                    l_塩基列.Add(l_塩基);
                    (l_順鎖, l_逆鎖) = (l_次の順鎖, l_次の逆鎖);
                }

                l_区間群.Add([.. l_塩基列]);
            }

            return l_区間群;
        }

        /// <summary>
        /// 右詰めのパック値を塩基 ID の並びに戻す
        /// </summary>
        /// <param name="p_値">パック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static byte[] Get_塩基列(UInt128 p_値, int p_k長)
        {
            var l_塩基列 = new byte[p_k長];
            var l_値 = p_値;
            for (var l_位置 = p_k長 - 1; l_位置 >= 0; l_位置--)
            {
                l_塩基列[l_位置] = (byte)((byte)(l_値 & 3) + 1);
                l_値 >>= 2;
            }

            return l_塩基列;
        }

        /// <summary>
        /// 右詰めのパック値の逆相補
        /// </summary>
        /// <param name="p_値">パック値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static UInt128 Get_逆相補(UInt128 p_値, int p_k長)
        {
            UInt128 l_逆 = 0;
            var l_値 = p_値;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                l_逆 = (l_逆 << 2) | (3 - (l_値 & 3));
                l_値 >>= 2;
            }

            return l_逆;
        }

        /// <summary>
        /// 位置の表で、この正規形を探し始める番号
        /// </summary>
        /// <param name="p_正規形">k-mer の正規形</param>
        /// <returns></returns>
        private int Get_表の番号(UInt128 p_正規形)
        {
            var l_値 = ((ulong)(p_正規形 >> 64) * C_散らす乗数) ^ (ulong)p_正規形;
            l_値 = (l_値 ^ (l_値 >> 32)) * C_散らす乗数;
            return (int)((l_値 ^ (l_値 >> 29)) & (ulong)(this._位置の表.Length - 1));
        }

        /// <summary>
        /// 区間の k-mer をすべて位置の表に入れる
        /// </summary>
        /// <param name="p_区間">区間の番号</param>
        private void V_登録(int p_区間)
        {
            UInt128 l_順鎖 = 0;
            UInt128 l_逆鎖 = 0;
            var l_開始 = this._区間の開始[p_区間];
            for (var l_位置 = l_開始; l_位置 < this._区間の開始[p_区間 + 1]; l_位置++)
            {
                (l_順鎖, l_逆鎖) = Get_次(l_順鎖, l_逆鎖, this._塩基列[l_位置], this._k長);
                if (l_位置 - l_開始 < this._k長 - 1)
                {
                    continue;
                }

                var l_番号 = this.Get_表の番号(UInt128.Min(l_順鎖, l_逆鎖));
                while (Interlocked.CompareExchange(ref this._位置の表[l_番号], l_位置 - this._k長 + 2, 0) != 0)
                {
                    l_番号 = (l_番号 + 1) & (this._位置の表.Length - 1);
                }
            }
        }

        /// <summary>
        /// 向きつきの区間の端から続く、向きつきの区間を記す
        /// </summary>
        /// <param name="p_区間">向きつきの区間</param>
        private void V_設定_続き(int p_区間)
        {
            var l_末尾 = this.Get_区間長(p_区間) - 1;
            var l_kmer = new byte[this._k長];
            for (var l_位置 = 1; l_位置 < this._k長; l_位置++)
            {
                l_kmer[l_位置 - 1] = this.Get_塩基(p_区間, l_末尾 + l_位置);
            }

            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                l_kmer[^1] = l_塩基;
                this._続き[(p_区間 * C_続きの上限) + l_塩基 - 1] = this.Get_位置(l_kmer).A_区間;
            }
        }

        /// <summary>
        /// 区間に入っている k-mer の数
        /// </summary>
        /// <param name="p_区間">向きつきの区間</param>
        /// <returns></returns>
        private int Get_区間長(int p_区間)
        {
            return this._区間の開始[(p_区間 >> 1) + 1] - this._区間の開始[p_区間 >> 1] - this._k長 + 1;
        }

        /// <summary>
        /// 向きつきの区間の、先頭から数えた塩基 ID
        /// </summary>
        /// <param name="p_区間">向きつきの区間</param>
        /// <param name="p_位置">先頭からの位置</param>
        /// <returns></returns>
        private byte Get_塩基(int p_区間, int p_位置)
        {
            return (p_区間 & 1) == 0 ? this._塩基列[this._区間の開始[p_区間 >> 1] + p_位置] : (byte)(Consts.塩基ID.T + 1 - this._塩基列[this._区間の開始[(p_区間 >> 1) + 1] - 1 - p_位置]);
        }

        /// <summary>
        /// k-mer のある向きつきの区間と、その中の位置
        /// </summary>
        /// <param name="p_kmer">塩基 ID の並び</param>
        /// <returns>集合に無ければ区間は C_無し</returns>
        private (int A_区間, int A_位置) Get_位置(ReadOnlySpan<byte> p_kmer)
        {
            UInt128 l_順鎖 = 0;
            UInt128 l_逆鎖 = 0;
            Span<byte> l_逆相補 = stackalloc byte[this._k長];
            for (var l_位置 = 0; l_位置 < p_kmer.Length; l_位置++)
            {
                (l_順鎖, l_逆鎖) = Get_次(l_順鎖, l_逆鎖, p_kmer[l_位置], this._k長);
                l_逆相補[p_kmer.Length - 1 - l_位置] = (byte)(Consts.塩基ID.T + 1 - p_kmer[l_位置]);
            }

            for (var l_番号 = this.Get_表の番号(UInt128.Min(l_順鎖, l_逆鎖)); this._位置の表[l_番号] != 0; l_番号 = (l_番号 + 1) & (this._位置の表.Length - 1))
            {
                var l_塩基の位置 = this._位置の表[l_番号] - 1;
                var l_候補 = this._塩基列.AsSpan(l_塩基の位置, this._k長);
                var l_Is順向き = l_候補.SequenceEqual(p_kmer);
                if (!l_Is順向き && !l_候補.SequenceEqual(l_逆相補))
                {
                    continue;
                }

                var l_検索 = Array.BinarySearch(this._区間の開始, l_塩基の位置);
                var l_区間 = l_検索 >= 0 ? l_検索 : ~l_検索 - 1;
                var l_位置 = l_塩基の位置 - this._区間の開始[l_区間];
                return l_Is順向き ? (l_区間 * 2, l_位置) : ((l_区間 * 2) + 1, this.Get_区間長(l_区間 * 2) - 1 - l_位置);
            }

            return (C_無し, 0);
        }

        /// <summary>
        /// 区間の端から続くすべての区間に着いたことにする
        /// </summary>
        /// <param name="p_作業域">探索の作業域</param>
        /// <param name="p_状態">今の状態</param>
        /// <param name="p_区間">今の向きつきの区間</param>
        /// <param name="p_深さ">続く区間の先頭の深さ</param>
        private void V_到達_続き(区間探索作業域 p_作業域, int p_状態, int p_区間, int p_深さ)
        {
            foreach (var l_続く区間 in this._続き.AsSpan(p_区間 * C_続きの上限, C_続きの上限))
            {
                if (l_続く区間 >= 0)
                {
                    p_作業域.V_到達(p_状態, l_続く区間, p_深さ);
                }
            }
        }

        /// <summary>
        /// k-mer を 1 つずつ辿る、もとの探し方の答え
        /// </summary>
        /// <param name="p_左のkmer">始まりの k-mer</param>
        /// <param name="p_目標kmer">終わりの k-mer</param>
        /// <param name="p_最大長">埋める長さの上限</param>
        /// <param name="p_状態数上限">調べてよい状態の数</param>
        /// <returns>無いか 2 つ以上あれば null</returns>
        private string? Get_経路_kmerごと(byte[] p_左のkmer, byte[] p_目標kmer, int p_最大長, int p_状態数上限)
        {
            var (l_経路, l_判定) = ConstrainedPathFinder.Get_経路(p_左のkmer, p_目標kmer, 0, p_最大長, this._集合, this._k長, p_状態数上限);
            return l_判定 == ギャップ充填判定.充填済み ? l_経路 : null;
        }

        /// <summary>
        /// このスレッドの作業域を空にして返す
        /// </summary>
        /// <param name="p_最大深さ">探索する深さの上限</param>
        /// <returns></returns>
        private static 区間探索作業域 Get_作業域(int p_最大深さ)
        {
            if (_作業域 is null || _作業域.A_状態群.Count > 区間探索作業域.C_作り直す状態数)
            {
                _作業域 = new 区間探索作業域();
            }

            _作業域.V_初期化(p_最大深さ);
            return _作業域;
        }

        /// <summary>
        /// この状態までの経路上に、別経路からも到達された状態があるか
        /// </summary>
        /// <param name="p_作業域">探索の作業域</param>
        /// <param name="p_状態">終わりの状態</param>
        /// <returns></returns>
        private static bool Has多重到達(区間探索作業域 p_作業域, int p_状態)
        {
            for (var l_状態 = p_状態; l_状態 >= 0; l_状態 = p_作業域.A_状態群[l_状態].A_親)
            {
                if (p_作業域.A_多重到達[l_状態])
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 親を辿って、継ぎ足した塩基のうち埋める分だけを復元する
        /// </summary>
        /// <param name="p_作業域">探索の作業域</param>
        /// <param name="p_状態">目標に着いた状態</param>
        /// <param name="p_深さ">目標に着いた深さ</param>
        /// <returns></returns>
        private string Get_復元経路(区間探索作業域 p_作業域, int p_状態, int p_深さ)
        {
            var l_塩基列 = new char[p_深さ];
            var l_終端 = p_深さ;
            for (var l_状態 = p_状態; l_状態 >= 0; l_状態 = p_作業域.A_状態群[l_状態].A_親)
            {
                var (_, l_区間, l_位置, l_開始, _) = p_作業域.A_状態群[l_状態];
                for (var l_深さ = Math.Max(1, l_開始); l_深さ <= l_終端; l_深さ++)
                {
                    l_塩基列[l_深さ - 1] = Util.Get_塩基文字(this.Get_塩基(l_区間, l_位置 + l_深さ - l_開始 + this._k長 - 1));
                }

                l_終端 = l_開始 - 1;
            }

            return new string(l_塩基列, 0, p_深さ - this._k長);
        }

        #endregion
    }
}
