using System.Collections.Concurrent;
using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.UnitigBuilding;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer の前後にどの塩基で続くかの印を、出現回数の値の上に置く部分
    /// </summary>
    internal partial class TrustedKmerIndex
    {
        #region 定数

        /// <summary>
        /// 出現回数の値のうち、隣の印を置く桁の始まり
        /// </summary>
        private const int C_隣の印の桁 = 32;

        /// <summary>
        /// 出現回数の値のうち、開始点を探す間だけ、その向きと逆相補の向きが開始点かの印を置く桁の始まり
        /// </summary>
        private const int C_開始点の印の桁 = 62;

        /// <summary>
        /// 1 つの k-mer の前後にありうる k-mer の数
        /// </summary>
        private const int C_隣の数 = 8;

        /// <summary>
        /// 隣の印を置くとき、まとめて引く件数
        /// </summary>
        private const int C_まとめて引く件数 = 32;

        /// <summary>
        /// 向きを並列に選ぶとき、1 回に受け持つ件数
        /// </summary>
        private const int C_向きを選ぶ区切り = 1 << 16;

        /// <summary>
        /// 隣の印のうち、後ろに続く塩基の 4 桁
        /// </summary>
        private const int C_後ろの印のマスク = 0xF;

        /// <summary>
        /// 4 桁の並びを逆にした値
        /// </summary>
        private static readonly byte[] C_逆に並べた4桁 = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

        #endregion

        #region 内部変数

        /// <summary>
        /// 詰めた値の前後に塩基を足す部品 (k &lt;= 128)、使わなければ null
        /// </summary>
        private readonly PackedKmerStepper? _辿り;

        /// <summary>
        /// 隣の印を直すときの作業域 (k &gt; 128)
        /// </summary>
        private 大きいkの作業域? _印の作業域;

        /// <summary>
        /// 隣の印が置いてあるか
        /// </summary>
        private bool _Has隣の印;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 隣の印がまだ無ければ、すべての k-mer の前後を並列に引いて置く (置いたあとの k-mer の足し引きでは、周りの印だけを直す)
        /// </summary>
        public void V_用意_隣の印()
        {
            if (this._Has隣の印)
            {
                return;
            }

            this.V_置く_隣の印();
            this._Has隣の印 = true;
        }

        /// <summary>
        /// k-mer の、出現回数と隣の印を詰めた値 (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns>集合に無ければ 0</returns>
        public ulong Get_生の値(長状態 p_状態)
        {
            return this.Get_生の値(this.Get_番号(p_状態));
        }

        /// <summary>
        /// 正規形の k-mer の、出現回数と隣の印を詰めた値 (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns>集合に無ければ 0</returns>
        public ulong Get_生の値(KmerKey p_正規形)
        {
            return this.Get_生の値(this.Get_番号(p_正規形));
        }

        /// <summary>
        /// 件の番号の k-mer の、出現回数と隣の印を詰めた値
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns>番号が 信頼kmer表.C_無し なら 0</returns>
        public ulong Get_生の値(int p_番号)
        {
            return Get_値(this._信頼kmer!, p_番号);
        }

        /// <summary>
        /// k-mer の件の番号 (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns>集合に無ければ 信頼kmer表.C_無し</returns>
        public int Get_番号(長状態 p_状態)
        {
            return PackedKmerStepper.Is順が正規(p_状態) ? this.Get_番号_正規形(this._信頼kmer!, p_状態.A_順上, p_状態.A_順下) : this.Get_番号_正規形(this._信頼kmer!, p_状態.A_逆上, p_状態.A_逆下);
        }

        /// <summary>
        /// 正規形の k-mer の件の番号 (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns>集合に無ければ 信頼kmer表.C_無し</returns>
        public int Get_番号(KmerKey p_正規形)
        {
            return this._信頼kmer!.Get_番号(p_正規形.A_パック済みデータ);
        }

        /// <summary>
        /// 詰めた値から出現回数を取り出す
        /// </summary>
        /// <param name="p_生の値"></param>
        /// <returns></returns>
        public static ulong Get_カバレッジ(ulong p_生の値)
        {
            return p_生の値 & C_カバレッジのマスク;
        }

        /// <summary>
        /// 詰めた値から、後ろに続く塩基の 2 bit 値ごとの印を取り出す
        /// </summary>
        /// <param name="p_生の値"></param>
        /// <param name="p_Is正規の向き">k-mer を正規形の向きで見ているか</param>
        /// <returns>2 bit 値の桁が 1 なら、その塩基で続く</returns>
        public static int Get_後ろの印(ulong p_生の値, bool p_Is正規の向き)
        {
            var l_印 = (int)(p_生の値 >> C_隣の印の桁);
            return p_Is正規の向き ? l_印 & C_後ろの印のマスク : C_逆に並べた4桁[(l_印 >> 4) & C_後ろの印のマスク];
        }

        /// <summary>
        /// 詰めた値から、前に続く塩基の 2 bit 値ごとの印を取り出す
        /// </summary>
        /// <param name="p_生の値"></param>
        /// <param name="p_Is正規の向き">k-mer を正規形の向きで見ているか</param>
        /// <returns>2 bit 値の桁が 1 なら、その塩基から続く</returns>
        public static int Get_前の印(ulong p_生の値, bool p_Is正規の向き)
        {
            var l_印 = (int)(p_生の値 >> C_隣の印の桁);
            return p_Is正規の向き ? (l_印 >> 4) & C_後ろの印のマスク : C_逆に並べた4桁[l_印 & C_後ろの印のマスク];
        }

        /// <summary>
        /// kmer からの出次数 (後方に接続しうる異なる 1 塩基拡張の数) を数える
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public int Get_出次数(Span<byte> p_kmer)
        {
            return this._Has隣の印 && this.Get_生の値((ReadOnlySpan<byte>)p_kmer) is > 0UL and var l_値 ? BitOperations.PopCount((uint)Get_後ろの印(l_値, Is順鎖正規形(p_kmer))) : this.Get_引いた出次数(p_kmer);
        }

        /// <summary>
        /// kmer への入次数 (前方に接続しうる異なる 1 塩基拡張の数)
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public int Get_入次数(Span<byte> p_kmer)
        {
            return this._Has隣の印 && this.Get_生の値((ReadOnlySpan<byte>)p_kmer) is > 0UL and var l_値 ? BitOperations.PopCount((uint)Get_前の印(l_値, Is順鎖正規形(p_kmer))) : this.Get_引いた入次数(p_kmer, out _);
        }

        /// <summary>
        /// 信頼できる k-mer 集合を走査し、unitig の開始点をすべて再検出する
        /// </summary>
        /// <returns>開始点の k-mer、Get_信頼kmer一覧 の順に、その向き、逆相補の向きの順</returns>
        public List<byte[]> Get_開始kmer一覧()
        {
            return [.. this.Get_開始点一覧().Select(this.Get_塩基列_向き)];
        }

        /// <summary>
        /// 信頼できる k-mer 集合を走査し、unitig の開始点をすべて、件の番号と向きで返す
        /// </summary>
        /// <returns>件の番号の 2 倍 (逆相補の向きなら + 1)、小さい順</returns>
        public List<int> Get_開始点一覧()
        {
            this.V_用意_隣の印();
            this.V_付ける_開始点の印();
            return this.Get_向き一覧(static x => (int)(x >> C_開始点の印の桁) | (BitOperations.IsPow2((uint)Get_前の印(x, true)) ? 0 : 1) | (BitOperations.IsPow2((uint)Get_後ろの印(x, true)) ? 0 : 2), true);
        }

        /// <summary>
        /// 件の番号と向きの k-mer を、塩基 ID 列に戻す
        /// </summary>
        /// <param name="p_向き付き番号">件の番号の 2 倍 (逆相補の向きなら + 1)</param>
        /// <returns></returns>
        public byte[] Get_塩基列_向き(int p_向き付き番号)
        {
            var l_塩基列 = this.Get_塩基列(p_向き付き番号 >> 1);
            return (p_向き付き番号 & 1) == 0 ? l_塩基列 : Util.V_逆相補(l_塩基列).ToArray();
        }

        /// <summary>
        /// 続きの無い向きの k-mer を集める
        /// </summary>
        /// <returns>出次数が 0 の k-mer、Get_信頼kmer一覧 の順に、その向き、逆相補の向きの順</returns>
        public List<byte[]> Get_行き止まり一覧()
        {
            this.V_用意_隣の印();
            return [.. this.Get_向き一覧(static x => (Get_後ろの印(x, true) == 0 ? 1 : 0) | (Get_前の印(x, true) == 0 ? 2 : 0), false).Select(this.Get_塩基列_向き)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k-mer の、出現回数と隣の印と配列に出た数を詰めた値
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>集合に無ければ 0</returns>
        private ulong Get_生の値(ReadOnlySpan<byte> p_kmer)
        {
            return this.Get_生の値(this.Get_番号(this._信頼kmer!, p_kmer));
        }

        /// <summary>
        /// すべての件の隣の印を並列に求め、値に置く (前後の k-mer を、いくつかの件の分ずつまとめて引く)
        /// </summary>
        private void V_置く_隣の印()
        {
            var l_表 = this._信頼kmer!;
            if (l_表.Count == 0)
            {
                return;
            }

            var l_語数 = this._語数;
            _ = Parallel.ForEach(Partitioner.Create(0, l_表.A_番号の上限), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, () => (A_鍵群: new ulong[C_まとめて引く件数 * C_隣の数 * l_語数], A_番号群: new int[C_まとめて引く件数 * C_隣の数], A_件群: new int[C_まとめて引く件数], A_作業域: this._辿り is null ? new 大きいkの作業域(this._k長) : null), (l_範囲, _, l_作業) =>
            {
                var l_数 = 0;
                for (var l_番号 = l_範囲.Item1; l_番号 < l_範囲.Item2; l_番号++)
                {
                    if (l_表.Is使用中(l_番号))
                    {
                        l_作業.A_件群[l_数] = l_番号;
                        this.V_書く_隣の鍵(l_表.Get_鍵(l_番号), l_作業.A_鍵群.AsSpan(l_数 * C_隣の数 * l_語数, C_隣の数 * l_語数), l_作業.A_作業域);
                        l_数++;
                    }

                    if (l_数 == C_まとめて引く件数 || l_番号 == l_範囲.Item2 - 1)
                    {
                        var l_番号群 = l_作業.A_番号群.AsSpan(0, l_数 * C_隣の数);
                        l_表.V_引く_まとめて(l_作業.A_鍵群.AsSpan(0, l_番号群.Length * l_語数), l_番号群);
                        for (var l_件 = 0; l_件 < l_数; l_件++)
                        {
                            var l_印 = 0;
                            for (var l_隣 = 0; l_隣 < C_隣の数; l_隣++)
                            {
                                l_印 |= l_番号群[(l_件 * C_隣の数) + l_隣] == 信頼kmer表.C_無し ? 0 : 1 << l_隣;
                            }

                            ref var l_値 = ref l_表.Get_値の参照(l_作業.A_件群[l_件]);
                            l_値 = (l_値 & C_カバレッジのマスク) | ((ulong)l_印 << C_隣の印の桁);
                        }

                        l_数 = 0;
                    }
                }

                return l_作業;
            }, static _ => { });
        }

        /// <summary>
        /// 後ろに 4 塩基のそれぞれを足した k-mer、前に 4 塩基のそれぞれを足した k-mer の順に、正規形の鍵を並べて書く
        /// </summary>
        /// <param name="p_鍵">元の k-mer の鍵</param>
        /// <param name="p_書く先">8 つの鍵の書く先</param>
        /// <param name="p_作業域">k &gt; 128 のときの作業域、ほかは null</param>
        private void V_書く_隣の鍵(ReadOnlySpan<ulong> p_鍵, Span<ulong> p_書く先, 大きいkの作業域? p_作業域)
        {
            if (this._Is小経路使用)
            {
                V_書く_隣の鍵_小(p_鍵[0], p_書く先, this._k長);
                return;
            }

            if (this._Is中経路使用)
            {
                V_書く_隣の鍵_中(new UInt128(p_鍵[0], p_鍵[1]), p_書く先, this._k長);
                return;
            }

            if (p_作業域 is null)
            {
                var l_状態 = this._辿り!.Get_状態(new UInt128(p_鍵.Length == 4 ? p_鍵[0] : 0UL, p_鍵[^3]), new UInt128(p_鍵[^2], p_鍵[^1]));
                for (var l_値 = 0; l_値 < 4; l_値++)
                {
                    V_書く_正規形(this._辿り.Get_後ろへ足した(l_状態, l_値), p_書く先.Slice(l_値 * p_鍵.Length, p_鍵.Length));
                    V_書く_正規形(this._辿り.Get_前へ足した(l_状態, l_値), p_書く先.Slice((l_値 + 4) * p_鍵.Length, p_鍵.Length));
                }

                return;
            }

            V_読込(p_作業域, p_鍵, this._k長);
            for (var l_値 = 0; l_値 < 4; l_値++)
            {
                p_作業域.V_書く_後ろの候補(p_作業域.A_順, p_作業域.A_逆, l_値);
                p_作業域.Get_候補の鍵().A_パック済みデータ.CopyTo(p_書く先[(l_値 * p_鍵.Length)..]);
                p_作業域.V_書く_前の候補(p_作業域.A_順, p_作業域.A_逆, l_値);
                p_作業域.Get_候補の鍵().A_パック済みデータ.CopyTo(p_書く先[((l_値 + 4) * p_鍵.Length)..]);
            }
        }

        /// <summary>
        /// 左詰めの鍵と、その逆相補を、語ごとに作業域へ読み込む (k &gt; 128)
        /// </summary>
        /// <param name="p_作業域">書く先の作業域</param>
        /// <param name="p_鍵">左詰めの語の並び</param>
        /// <param name="p_k長">k 長</param>
        private static void V_読込(大きいkの作業域 p_作業域, ReadOnlySpan<ulong> p_鍵, int p_k長)
        {
            p_鍵.CopyTo(p_作業域.A_順);
            var l_空き = 2 * ((p_鍵.Length << 5) - p_k長);
            for (var l_語 = 0; l_語 < p_鍵.Length; l_語++)
            {
                var l_値 = Get_逆相補_語(p_鍵[^(l_語 + 1)]) << l_空き;
                p_作業域.A_逆[l_語] = l_空き == 0 || l_語 == p_鍵.Length - 1 ? l_値 : l_値 | (Get_逆相補_語(p_鍵[^(l_語 + 2)]) >> (64 - l_空き));
            }
        }

        /// <summary>
        /// 前後の k-mer の正規形を書く (k &lt;= 32)
        /// </summary>
        /// <param name="p_値">右詰めの詰めた値</param>
        /// <param name="p_書く先">8 つの鍵の書く先</param>
        /// <param name="p_k長">k 長</param>
        private static void V_書く_隣の鍵_小(ulong p_値, Span<ulong> p_書く先, int p_k長)
        {
            var l_逆 = Get_逆相補_小(p_値, p_k長);
            var l_マスク = ulong.MaxValue >> (64 - (2 * p_k長));
            var l_先頭の桁 = 2 * (p_k長 - 1);
            for (var l_塩基 = 0UL; l_塩基 < 4UL; l_塩基++)
            {
                p_書く先[(int)l_塩基] = Math.Min(((p_値 << 2) | l_塩基) & l_マスク, (l_逆 >> 2) | ((3UL - l_塩基) << l_先頭の桁));
                p_書く先[(int)l_塩基 + 4] = Math.Min((p_値 >> 2) | (l_塩基 << l_先頭の桁), ((l_逆 << 2) | (3UL - l_塩基)) & l_マスク);
            }
        }

        /// <summary>
        /// 前後の k-mer の正規形を書く (33 &lt;= k &lt;= 64)
        /// </summary>
        /// <param name="p_値">右詰めの詰めた値</param>
        /// <param name="p_書く先">8 つの鍵の書く先</param>
        /// <param name="p_k長">k 長</param>
        private static void V_書く_隣の鍵_中(UInt128 p_値, Span<ulong> p_書く先, int p_k長)
        {
            var l_逆 = Get_逆相補_中(p_値, p_k長);
            var l_マスク = UInt128.MaxValue >> (128 - (2 * p_k長));
            var l_先頭の桁 = 2 * (p_k長 - 1);
            for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
            {
                var l_値 = (UInt128)(uint)l_塩基;
                var l_相補 = (UInt128)(uint)(3 - l_塩基);
                信頼kmer表.V_書く_鍵(UInt128.Zero, UInt128.Min(((p_値 << 2) | l_値) & l_マスク, (l_逆 >> 2) | (l_相補 << l_先頭の桁)), p_書く先.Slice(2 * l_塩基, 2));
                信頼kmer表.V_書く_鍵(UInt128.Zero, UInt128.Min((p_値 >> 2) | (l_値 << l_先頭の桁), ((l_逆 << 2) | l_相補) & l_マスク), p_書く先.Slice(2 * (l_塩基 + 4), 2));
            }
        }

        /// <summary>
        /// k-mer の正規形を、鍵の語の並びに書く (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <param name="p_書く先">鍵の語数の長さ</param>
        private static void V_書く_正規形(長状態 p_状態, Span<ulong> p_書く先)
        {
            if (PackedKmerStepper.Is順が正規(p_状態))
            {
                信頼kmer表.V_書く_鍵(p_状態.A_順上, p_状態.A_順下, p_書く先);
            }
            else
            {
                信頼kmer表.V_書く_鍵(p_状態.A_逆上, p_状態.A_逆下, p_書く先);
            }
        }

        /// <summary>
        /// 信頼できる k-mer 集合に含まれるか (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns></returns>
        private bool Haskmer_状態(長状態 p_状態)
        {
            return PackedKmerStepper.Is順が正規(p_状態) ? this.Haskmer_正規形(p_状態.A_順上, p_状態.A_順下) : this.Haskmer_正規形(p_状態.A_逆上, p_状態.A_逆下);
        }

        /// <summary>
        /// 足した k-mer と、その前後の k-mer の隣の印を直す (k &lt;= 128)
        /// </summary>
        /// <param name="p_上位">足した k-mer の正規形</param>
        /// <param name="p_下位"></param>
        private void V_足す_隣の印(UInt128 p_上位, UInt128 p_下位)
        {
            var l_状態 = this._辿り!.Get_状態(p_上位, p_下位);
            var l_印 = (ulong)this.V_直す_前後の印(l_状態, true) << C_隣の印の桁;
            this._信頼kmer!.Get_値の参照(this.Get_番号(l_状態)) |= l_印;
        }

        /// <summary>
        /// 足した k-mer と、その前後の k-mer の隣の印を直す (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形">足した k-mer の正規形</param>
        private void V_足す_隣の印(KmerKey p_正規形)
        {
            var l_印 = (ulong)this.V_直す_前後の印(p_正規形, true) << C_隣の印の桁;
            this._信頼kmer!.Get_値の参照(this.Get_番号(p_正規形)) |= l_印;
        }

        /// <summary>
        /// 外す k-mer の前後の k-mer から、その k-mer へ続く印を消す
        /// </summary>
        /// <param name="p_kmer">外す k-mer (塩基 ID 列)</param>
        private void V_外す_隣の印(ReadOnlySpan<byte> p_kmer)
        {
            if (this.Get_生の値(p_kmer) == 0UL)
            {
                return;
            }

            _ = this._辿り is { } l_辿り ? this.V_直す_前後の印(l_辿り.Get_状態(p_kmer), false) : this.V_直す_前後の印(KmerKey.Get_正規形(p_kmer), false);
        }

        /// <summary>
        /// k-mer の前後の k-mer に、その k-mer へ続く印を付けるか消す (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <param name="p_Is付ける">付けるなら true、消すなら false</param>
        /// <returns>前後にある k-mer の、今の向きで見た印</returns>
        private int V_直す_前後の印(長状態 p_状態, bool p_Is付ける)
        {
            var l_先頭 = this._辿り!.Get_先頭の値(p_状態);
            var l_末尾 = PackedKmerStepper.Get_末尾の値(p_状態);
            var l_印 = 0;
            for (var l_値 = 0; l_値 < 4; l_値++)
            {
                var l_後ろ = this._辿り.Get_後ろへ足した(p_状態, l_値);
                l_印 |= this.Is成功_直す_印(this.Get_番号(l_後ろ), Get_相手の印(false, l_先頭, PackedKmerStepper.Is順が正規(l_後ろ), l_後ろ.A_順上 == l_後ろ.A_逆上 && l_後ろ.A_順下 == l_後ろ.A_逆下), p_Is付ける) ? 1 << l_値 : 0;
                var l_前 = this._辿り.Get_前へ足した(p_状態, l_値);
                l_印 |= this.Is成功_直す_印(this.Get_番号(l_前), Get_相手の印(true, l_末尾, PackedKmerStepper.Is順が正規(l_前), l_前.A_順上 == l_前.A_逆上 && l_前.A_順下 == l_前.A_逆下), p_Is付ける) ? 1 << (l_値 + 4) : 0;
            }

            return l_印;
        }

        /// <summary>
        /// k-mer の前後の k-mer に、その k-mer へ続く印を付けるか消す (k &gt; 128)
        /// </summary>
        /// <param name="p_鍵">k-mer</param>
        /// <param name="p_Is付ける">付けるなら true、消すなら false</param>
        /// <returns>前後にある k-mer の、鍵の向きで見た印</returns>
        private int V_直す_前後の印(KmerKey p_鍵, bool p_Is付ける)
        {
            var l_作業域 = this._印の作業域 ??= new 大きいkの作業域(this._k長);
            l_作業域.V_読込(p_鍵);
            var l_先頭 = (int)(l_作業域.A_順[0] >> 62);
            var l_末尾 = 3 - (int)(l_作業域.A_逆[0] >> 62);
            var l_印 = 0;
            for (var l_値 = 0; l_値 < 4; l_値++)
            {
                l_作業域.V_書く_後ろの候補(l_作業域.A_順, l_作業域.A_逆, l_値);
                l_印 |= this.Is成功_直す_印(this.Get_番号(l_作業域.Get_候補の鍵()), Get_相手の印(false, l_先頭, l_作業域.Is候補が正規(), l_作業域.A_候補.AsSpan().SequenceEqual(l_作業域.A_候補の逆)), p_Is付ける) ? 1 << l_値 : 0;
                l_作業域.V_書く_前の候補(l_作業域.A_順, l_作業域.A_逆, l_値);
                l_印 |= this.Is成功_直す_印(this.Get_番号(l_作業域.Get_候補の鍵()), Get_相手の印(true, l_末尾, l_作業域.Is候補が正規(), l_作業域.A_候補.AsSpan().SequenceEqual(l_作業域.A_候補の逆)), p_Is付ける) ? 1 << (l_値 + 4) : 0;
            }

            return l_印;
        }

        /// <summary>
        /// 隣の k-mer の、正規形の向きで見た印のうち、こちらへ続く桁
        /// </summary>
        /// <param name="p_Isこちらが後ろ">隣から見て、こちらが後ろに続くか</param>
        /// <param name="p_値">隣から見て、こちらへ続く塩基の 2 bit 値</param>
        /// <param name="p_Is正規の向き">隣を正規形の向きで見ているか</param>
        /// <param name="p_Is回文">隣が自分の逆相補と同じか (両方の桁が立つ)</param>
        /// <returns></returns>
        private static int Get_相手の印(bool p_Isこちらが後ろ, int p_値, bool p_Is正規の向き, bool p_Is回文)
        {
            var l_そのままの印 = p_Isこちらが後ろ ? 1 << p_値 : 1 << (p_値 + 4);
            var l_裏返した印 = p_Isこちらが後ろ ? 1 << (7 - p_値) : 1 << (3 - p_値);
            return p_Is回文 ? l_そのままの印 | l_裏返した印 : p_Is正規の向き ? l_そのままの印 : l_裏返した印;
        }

        /// <summary>
        /// 値の中の隣の印を付けるか消す
        /// </summary>
        /// <param name="p_番号">件の番号、集合に無ければ 信頼kmer表.C_無し</param>
        /// <param name="p_印"></param>
        /// <param name="p_Is付ける">付けるなら true、消すなら false</param>
        /// <returns>集合に無ければ false</returns>
        private bool Is成功_直す_印(int p_番号, int p_印, bool p_Is付ける)
        {
            if (p_番号 == 信頼kmer表.C_無し)
            {
                return false;
            }

            var l_桁 = (ulong)p_印 << C_隣の印の桁;
            ref var l_値 = ref this._信頼kmer!.Get_値の参照(p_番号);
            l_値 = p_Is付ける ? l_値 | l_桁 : l_値 & ~l_桁;
            return true;
        }

        /// <summary>
        /// 後ろへ 2 つ以上の塩基で続く k-mer の、続く先のそれぞれに、そこから unitig が始まる印を付ける<br/>
        /// 前が 1 つだけの k-mer が開始点になるのは、その前の k-mer が枝分かれしているときだけなので、枝分かれする k-mer の側から付ける
        /// </summary>
        private void V_付ける_開始点の印()
        {
            var l_表 = this._信頼kmer!;
            _ = Parallel.ForEach(Partitioner.Create(0, Math.Max(1, l_表.A_番号の上限)), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_範囲 =>
            {
                大きいkの作業域? l_作業域 = null;
                for (var l_番号 = l_範囲.Item1; l_番号 < Math.Min(l_範囲.Item2, l_表.A_番号の上限); l_番号++)
                {
                    if (!l_表.Is使用中(l_番号))
                    {
                        continue;
                    }

                    var l_値 = l_表.Get_値の参照(l_番号);
                    var l_後ろの印 = (uint)Get_後ろの印(l_値, true);
                    var l_前の印 = (uint)Get_前の印(l_値, true);
                    if (BitOperations.PopCount(l_後ろの印) < 2 && BitOperations.PopCount(l_前の印) < 2)
                    {
                        continue;
                    }

                    if (this._辿り is null)
                    {
                        l_作業域 ??= new 大きいkの作業域(this._k長);
                        V_読込(l_作業域, l_表.Get_鍵(l_番号), this._k長);
                    }

                    this.V_付ける_続く先の印(l_番号, BitOperations.PopCount(l_後ろの印) < 2 ? 0U : l_後ろの印, true, l_作業域);
                    this.V_付ける_続く先の印(l_番号, BitOperations.PopCount(l_前の印) < 2 ? 0U : l_前の印, false, l_作業域);
                }
            });
        }

        /// <summary>
        /// 枝分かれした k-mer から続く先のそれぞれに、そこから unitig が始まる印を付ける
        /// </summary>
        /// <param name="p_番号">枝分かれした k-mer の件の番号</param>
        /// <param name="p_印">続く塩基の印</param>
        /// <param name="p_Is後ろ">後ろへ続く側か (前なら、逆相補の向きで後ろへ続くとみなす)</param>
        /// <param name="p_作業域">k &gt; 128 のとき、その k-mer を読み込んだ作業域</param>
        private void V_付ける_続く先の印(int p_番号, uint p_印, bool p_Is後ろ, 大きいkの作業域? p_作業域)
        {
            for (; p_印 != 0U; p_印 &= p_印 - 1U)
            {
                var l_塩基 = BitOperations.TrailingZeroCount(p_印);
                int l_隣;
                bool l_Is正規;
                bool l_Is回文;
                if (p_作業域 is null)
                {
                    var (l_上位, l_下位) = this._信頼kmer!.Get_詰めた値(p_番号);
                    var l_元 = this._辿り!.Get_状態(l_上位, l_下位);
                    var l_状態 = p_Is後ろ ? this._辿り.Get_後ろへ足した(l_元, l_塩基) : this._辿り.Get_前へ足した(l_元, l_塩基);
                    l_隣 = this.Get_番号(l_状態);
                    l_Is正規 = PackedKmerStepper.Is順が正規(l_状態);
                    l_Is回文 = l_状態.A_順上 == l_状態.A_逆上 && l_状態.A_順下 == l_状態.A_逆下;
                }
                else
                {
                    if (p_Is後ろ)
                    {
                        p_作業域.V_書く_後ろの候補(p_作業域.A_順, p_作業域.A_逆, l_塩基);
                    }
                    else
                    {
                        p_作業域.V_書く_前の候補(p_作業域.A_順, p_作業域.A_逆, l_塩基);
                    }

                    l_隣 = this.Get_番号(p_作業域.Get_候補の鍵());
                    l_Is正規 = p_作業域.Is候補が正規();
                    l_Is回文 = p_作業域.A_候補.AsSpan().SequenceEqual(p_作業域.A_候補の逆);
                }

                var l_開始点の印 = l_Is回文 ? 3UL : l_Is正規 == p_Is後ろ ? 1UL : 2UL;
                _ = Interlocked.Or(ref this._信頼kmer!.Get_値の参照(l_隣), l_開始点の印 << C_開始点の印の桁);
            }
        }

        /// <summary>
        /// 件ごとに向きを並列に選び、件の番号の順に、その向き、逆相補の向きの順で返す
        /// </summary>
        /// <param name="p_選ぶ">値から、その向きなら 1、逆相補の向きなら 2 の桁を立てて返す処理</param>
        /// <param name="p_Is開始点の印を消す">見たあとに開始点の印を消すか</param>
        /// <returns>件の番号の 2 倍 (逆相補の向きなら + 1)</returns>
        private List<int> Get_向き一覧(Func<ulong, int> p_選ぶ, bool p_Is開始点の印を消す)
        {
            var l_表 = this._信頼kmer!;
            var l_区切り数 = (l_表.A_番号の上限 + C_向きを選ぶ区切り - 1) / C_向きを選ぶ区切り;
            var l_区切り別 = new List<int>[l_区切り数];
            _ = Parallel.For(0, l_区切り数, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, l_区切り =>
            {
                List<int> l_一覧 = [];
                var l_終わり = Math.Min(l_表.A_番号の上限, (l_区切り + 1) * C_向きを選ぶ区切り);
                for (var l_番号 = l_区切り * C_向きを選ぶ区切り; l_番号 < l_終わり; l_番号++)
                {
                    if (!l_表.Is使用中(l_番号))
                    {
                        continue;
                    }

                    ref var l_値 = ref l_表.Get_値の参照(l_番号);
                    var l_向き = p_選ぶ(l_値);
                    if (p_Is開始点の印を消す && l_値 >> C_開始点の印の桁 != 0UL)
                    {
                        l_値 &= (1UL << C_開始点の印の桁) - 1UL;
                    }

                    if ((l_向き & 1) != 0)
                    {
                        l_一覧.Add(2 * l_番号);
                    }

                    if ((l_向き & 2) != 0)
                    {
                        l_一覧.Add((2 * l_番号) + 1);
                    }
                }

                l_区切り別[l_区切り] = l_一覧;
            });
            return [.. l_区切り別.SelectMany(static x => x)];
        }

        #endregion
    }
}
