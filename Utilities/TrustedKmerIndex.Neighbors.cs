using System.Collections.Concurrent;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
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

            if (this._Is小経路使用)
            {
                V_置く_隣の印(this._信頼kmer_小!, static () => 0, (x, _) => this.Get_引いた隣の印(this._辿り!.Get_状態(UInt128.Zero, x)));
            }
            else if (this._Is中経路使用)
            {
                V_置く_隣の印(this._信頼kmer_中!, static () => 0, (x, _) => this.Get_引いた隣の印(this._辿り!.Get_状態(UInt128.Zero, x)));
            }
            else if (this._Is長経路使用)
            {
                V_置く_隣の印(this._信頼kmer_長!, static () => 0, (x, _) => this.Get_引いた隣の印(this._辿り!.Get_状態(x.A_上位, x.A_下位)));
            }
            else
            {
                V_置く_隣の印(this._信頼kmer_大!, () => new 大きいkの作業域(this._k長), this.Get_引いた隣の印);
            }

            this._Has隣の印 = true;
        }

        /// <summary>
        /// k-mer の、出現回数と隣の印を詰めた値 (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns>集合に無ければ 0</returns>
        public ulong Get_生の値(長状態 p_状態)
        {
            ref var l_値 = ref this.Get_値の参照(p_状態);
            return Unsafe.IsNullRef(ref l_値) ? 0UL : l_値;
        }

        /// <summary>
        /// 正規形の k-mer の、出現回数と隣の印を詰めた値 (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns>集合に無ければ 0</returns>
        public ulong Get_生の値(KmerKey p_正規形)
        {
            return this._信頼kmer_大!.GetValueOrDefault(p_正規形, 0UL);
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
            return this._Has隣の印 && this.Get_生の値(p_kmer) is > 0UL and var l_値 ? BitOperations.PopCount((uint)Get_後ろの印(l_値, Is順鎖正規形(p_kmer))) : this.Get_引いた出次数(p_kmer);
        }

        /// <summary>
        /// kmer への入次数 (前方に接続しうる異なる 1 塩基拡張の数)
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public int Get_入次数(Span<byte> p_kmer)
        {
            return this._Has隣の印 && this.Get_生の値(p_kmer) is > 0UL and var l_値 ? BitOperations.PopCount((uint)Get_前の印(l_値, Is順鎖正規形(p_kmer))) : this.Get_引いた入次数(p_kmer, out _);
        }

        /// <summary>
        /// 信頼できる k-mer 集合を走査し、unitig の開始点をすべて再検出する
        /// </summary>
        /// <returns>開始点の k-mer、Get_信頼kmer一覧 の順に、その向き、逆相補の向きの順</returns>
        public List<byte[]> Get_開始kmer一覧()
        {
            this.V_用意_隣の印();
            return this._Is小経路使用 ? Get_向きを選んだ一覧(this._信頼kmer_小!, static () => 0, (x, v, _) => this.Get_開始点の向き(this._辿り!.Get_状態(UInt128.Zero, x), v), x => Get_復元_小(x, this._k長)) : this._Is中経路使用 ? Get_向きを選んだ一覧(this._信頼kmer_中!, static () => 0, (x, v, _) => this.Get_開始点の向き(this._辿り!.Get_状態(UInt128.Zero, x), v), x => Get_復元_中(x, this._k長)) : this._Is長経路使用 ? Get_向きを選んだ一覧(this._信頼kmer_長!, static () => 0, (x, v, _) => this.Get_開始点の向き(this._辿り!.Get_状態(x.A_上位, x.A_下位), v), x => Get_復元_長(x, this._k長)) : Get_向きを選んだ一覧(this._信頼kmer_大!, () => new 大きいkの作業域(this._k長), this.Get_開始点の向き, x => x.Get_塩基列(this._k長));
        }

        /// <summary>
        /// 続きの無い向きの k-mer を集める
        /// </summary>
        /// <returns>出次数が 0 の k-mer、Get_信頼kmer一覧 の順に、その向き、逆相補の向きの順</returns>
        public List<byte[]> Get_行き止まり一覧()
        {
            this.V_用意_隣の印();
            return this._Is小経路使用 ? Get_行き止まり一覧(this._信頼kmer_小!, x => Get_復元_小(x, this._k長)) : this._Is中経路使用 ? Get_行き止まり一覧(this._信頼kmer_中!, x => Get_復元_中(x, this._k長)) : this._Is長経路使用 ? Get_行き止まり一覧(this._信頼kmer_長!, x => Get_復元_長(x, this._k長)) : Get_行き止まり一覧(this._信頼kmer_大!, x => x.Get_塩基列(this._k長));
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
            return this._Is小経路使用 ? this._信頼kmer_小!.GetValueOrDefault(Get_正規形_小(p_kmer), 0UL) : this._Is中経路使用 ? this._信頼kmer_中!.GetValueOrDefault(Get_正規形_中(p_kmer), 0UL) : this._Is長経路使用 ? this._信頼kmer_長!.GetValueOrDefault(Get_正規形_長(p_kmer), 0UL) : this._信頼kmer_大!.GetValueOrDefault(Get_引く鍵_大(p_kmer), 0UL);
        }

        /// <summary>
        /// k-mer の、出現回数の値の置き場所 (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns>集合に無ければ空の参照</returns>
        private ref ulong Get_値の参照(長状態 p_状態)
        {
            if (PackedKmerStepper.Is順が正規(p_状態))
            {
                return ref this.Get_値の参照(p_状態.A_順上, p_状態.A_順下);
            }

            return ref this.Get_値の参照(p_状態.A_逆上, p_状態.A_逆下);
        }

        /// <summary>
        /// 鍵ごとに隣の印を並列に求め、値に置く
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <typeparam name="TW">スレッドごとの作業域</typeparam>
        /// <param name="p_集合">信頼できる k-mer 集合</param>
        /// <param name="p_作業域を作る"></param>
        /// <param name="p_印">鍵の隣の印を求める処理</param>
        private static void V_置く_隣の印<T, TW>(Dictionary<T, ulong> p_集合, Func<TW> p_作業域を作る, Func<T, TW, int> p_印)
            where T : notnull
        {
            if (p_集合.Count == 0)
            {
                return;
            }

            var l_鍵群 = p_集合.Keys.ToArray();
            _ = Parallel.ForEach(Partitioner.Create(0, l_鍵群.Length), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, p_作業域を作る, (l_範囲, _, l_作業域) =>
            {
                for (var l_番号 = l_範囲.Item1; l_番号 < l_範囲.Item2; l_番号++)
                {
                    var l_印 = p_印(l_鍵群[l_番号], l_作業域);
                    ref var l_値 = ref CollectionsMarshal.GetValueRefOrNullRef(p_集合, l_鍵群[l_番号]);
                    l_値 = (l_値 & C_カバレッジのマスク) | ((ulong)l_印 << C_隣の印の桁);
                }

                return l_作業域;
            }, static _ => { });
        }

        /// <summary>
        /// 前後に 1 塩基ずつ足した k-mer を引いて、隣の印を求める (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">k-mer とその逆相補</param>
        /// <returns>今の向きで見た印</returns>
        private int Get_引いた隣の印(長状態 p_状態)
        {
            var l_印 = 0;
            for (var l_値 = 0; l_値 < 4; l_値++)
            {
                l_印 |= this.Haskmer_状態(this._辿り!.Get_後ろへ足した(p_状態, l_値)) ? 1 << l_値 : 0;
                l_印 |= this.Haskmer_状態(this._辿り.Get_前へ足した(p_状態, l_値)) ? 1 << (l_値 + 4) : 0;
            }

            return l_印;
        }

        /// <summary>
        /// 前後に 1 塩基ずつ足した k-mer を引いて、隣の印を求める (k &gt; 128)
        /// </summary>
        /// <param name="p_鍵">k-mer</param>
        /// <param name="p_作業域"></param>
        /// <returns>鍵の向きで見た印</returns>
        private int Get_引いた隣の印(KmerKey p_鍵, 大きいkの作業域 p_作業域)
        {
            p_作業域.V_読込(p_鍵);
            var l_印 = 0;
            for (var l_値 = 0; l_値 < 4; l_値++)
            {
                p_作業域.V_書く_後ろの候補(p_作業域.A_順, p_作業域.A_逆, l_値);
                l_印 |= this._信頼kmer_大!.ContainsKey(p_作業域.Get_候補の鍵()) ? 1 << l_値 : 0;
                p_作業域.V_書く_前の候補(p_作業域.A_順, p_作業域.A_逆, l_値);
                l_印 |= this._信頼kmer_大.ContainsKey(p_作業域.Get_候補の鍵()) ? 1 << (l_値 + 4) : 0;
            }

            return l_印;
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
            this.Get_値の参照(l_状態) |= l_印;
        }

        /// <summary>
        /// 足した k-mer と、その前後の k-mer の隣の印を直す (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形">足した k-mer の正規形</param>
        private void V_足す_隣の印(KmerKey p_正規形)
        {
            var l_印 = (ulong)this.V_直す_前後の印(p_正規形, true) << C_隣の印の桁;
            CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_大!, p_正規形) |= l_印;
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
                l_印 |= Is成功_直す_印(ref this.Get_値の参照(l_後ろ), Get_相手の印(false, l_先頭, PackedKmerStepper.Is順が正規(l_後ろ), l_後ろ.A_順上 == l_後ろ.A_逆上 && l_後ろ.A_順下 == l_後ろ.A_逆下), p_Is付ける) ? 1 << l_値 : 0;
                var l_前 = this._辿り.Get_前へ足した(p_状態, l_値);
                l_印 |= Is成功_直す_印(ref this.Get_値の参照(l_前), Get_相手の印(true, l_末尾, PackedKmerStepper.Is順が正規(l_前), l_前.A_順上 == l_前.A_逆上 && l_前.A_順下 == l_前.A_逆下), p_Is付ける) ? 1 << (l_値 + 4) : 0;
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
                l_印 |= Is成功_直す_印(ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_大!, l_作業域.Get_候補の鍵()), Get_相手の印(false, l_先頭, l_作業域.Is候補が正規(), l_作業域.A_候補.AsSpan().SequenceEqual(l_作業域.A_候補の逆)), p_Is付ける) ? 1 << l_値 : 0;
                l_作業域.V_書く_前の候補(l_作業域.A_順, l_作業域.A_逆, l_値);
                l_印 |= Is成功_直す_印(ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_大!, l_作業域.Get_候補の鍵()), Get_相手の印(true, l_末尾, l_作業域.Is候補が正規(), l_作業域.A_候補.AsSpan().SequenceEqual(l_作業域.A_候補の逆)), p_Is付ける) ? 1 << (l_値 + 4) : 0;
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
        /// <param name="p_値">値の置き場所、集合に無ければ空の参照</param>
        /// <param name="p_印"></param>
        /// <param name="p_Is付ける">付けるなら true、消すなら false</param>
        /// <returns>空の参照なら false</returns>
        private static bool Is成功_直す_印(ref ulong p_値, int p_印, bool p_Is付ける)
        {
            if (Unsafe.IsNullRef(ref p_値))
            {
                return false;
            }

            var l_桁 = (ulong)p_印 << C_隣の印の桁;
            p_値 = p_Is付ける ? p_値 | l_桁 : p_値 & ~l_桁;
            return true;
        }

        /// <summary>
        /// 今の向きと逆相補の向きが、それぞれ開始点か (k &lt;= 128)
        /// </summary>
        /// <param name="p_状態">正規形の向きの k-mer とその逆相補</param>
        /// <param name="p_生の値">出現回数と隣の印を詰めた値</param>
        /// <returns>入次数が 1 でないか、唯一の予測元の出次数が 1 でなければ true</returns>
        private (bool A_順, bool A_逆) Get_開始点の向き(長状態 p_状態, ulong p_生の値)
        {
            var l_前の印 = (uint)Get_前の印(p_生の値, true);
            var l_後ろの印 = (uint)Get_後ろの印(p_生の値, true);
            return (!BitOperations.IsPow2(l_前の印) || !Is一本道(this._辿り!.Get_前へ足した(p_状態, BitOperations.TrailingZeroCount(l_前の印)), true), !BitOperations.IsPow2(l_後ろの印) || !Is一本道(this._辿り!.Get_後ろへ足した(p_状態, BitOperations.TrailingZeroCount(l_後ろの印)), false));
            bool Is一本道(長状態 p_隣, bool p_Is後ろを見る)
            {
                var l_値 = this.Get_生の値(p_隣);
                var l_Is正規 = PackedKmerStepper.Is順が正規(p_隣);
                return BitOperations.IsPow2((uint)(p_Is後ろを見る ? Get_後ろの印(l_値, l_Is正規) : Get_前の印(l_値, l_Is正規)));
            }
        }

        /// <summary>
        /// 鍵の向きと逆相補の向きが、それぞれ開始点か (k &gt; 128)
        /// </summary>
        /// <param name="p_鍵">k-mer</param>
        /// <param name="p_生の値">出現回数と隣の印を詰めた値</param>
        /// <param name="p_作業域"></param>
        /// <returns>入次数が 1 でないか、唯一の予測元の出次数が 1 でなければ true</returns>
        private (bool A_順, bool A_逆) Get_開始点の向き(KmerKey p_鍵, ulong p_生の値, 大きいkの作業域 p_作業域)
        {
            p_作業域.V_読込(p_鍵);
            var l_前の印 = (uint)Get_前の印(p_生の値, true);
            var l_後ろの印 = (uint)Get_後ろの印(p_生の値, true);
            var l_Is順 = true;
            var l_Is逆 = true;
            if (BitOperations.IsPow2(l_前の印))
            {
                p_作業域.V_書く_前の候補(p_作業域.A_順, p_作業域.A_逆, BitOperations.TrailingZeroCount(l_前の印));
                l_Is順 = !BitOperations.IsPow2((uint)Get_後ろの印(this.Get_生の値(p_作業域.Get_候補の鍵()), p_作業域.Is候補が正規()));
            }

            if (BitOperations.IsPow2(l_後ろの印))
            {
                p_作業域.V_書く_後ろの候補(p_作業域.A_順, p_作業域.A_逆, BitOperations.TrailingZeroCount(l_後ろの印));
                l_Is逆 = !BitOperations.IsPow2((uint)Get_前の印(this.Get_生の値(p_作業域.Get_候補の鍵()), p_作業域.Is候補が正規()));
            }

            return (l_Is順, l_Is逆);
        }

        /// <summary>
        /// 鍵ごとに向きを並列に選び、鍵の順に、その向き、逆相補の向きの順で復元して返す
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <typeparam name="TW">スレッドごとの作業域</typeparam>
        /// <param name="p_集合">信頼できる k-mer 集合</param>
        /// <param name="p_作業域を作る"></param>
        /// <param name="p_選ぶ">鍵と値から、その向きと逆相補の向きを返すかを決める処理</param>
        /// <param name="p_復元">鍵から塩基 ID 列への変換</param>
        /// <returns></returns>
        private static List<byte[]> Get_向きを選んだ一覧<T, TW>(Dictionary<T, ulong> p_集合, Func<TW> p_作業域を作る, Func<T, ulong, TW, (bool A_順, bool A_逆)> p_選ぶ, Func<T, byte[]> p_復元)
            where T : notnull
        {
            if (p_集合.Count == 0)
            {
                return [];
            }

            var l_鍵群 = p_集合.Keys.ToArray();
            var l_値群 = p_集合.Values.ToArray();
            var l_向き群 = new (bool A_順, bool A_逆)[l_鍵群.Length];
            _ = Parallel.ForEach(Partitioner.Create(0, l_鍵群.Length), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, p_作業域を作る, (l_範囲, _, l_作業域) =>
            {
                for (var l_番号 = l_範囲.Item1; l_番号 < l_範囲.Item2; l_番号++)
                {
                    l_向き群[l_番号] = p_選ぶ(l_鍵群[l_番号], l_値群[l_番号], l_作業域);
                }

                return l_作業域;
            }, static _ => { });
            List<byte[]> l_結果 = [];
            for (var l_番号 = 0; l_番号 < l_鍵群.Length; l_番号++)
            {
                V_足す_向き(l_結果, l_鍵群[l_番号], l_向き群[l_番号].A_順, l_向き群[l_番号].A_逆, p_復元);
            }

            return l_結果;
        }

        /// <summary>
        /// 隣の印だけを見て、続きの無い向きの k-mer を集合の順に集める
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_集合">信頼できる k-mer 集合</param>
        /// <param name="p_復元">鍵から塩基 ID 列への変換</param>
        /// <returns></returns>
        private static List<byte[]> Get_行き止まり一覧<T>(Dictionary<T, ulong> p_集合, Func<T, byte[]> p_復元)
            where T : notnull
        {
            List<byte[]> l_結果 = [];
            foreach (var (l_鍵, l_値) in p_集合)
            {
                V_足す_向き(l_結果, l_鍵, Get_後ろの印(l_値, true) == 0, Get_前の印(l_値, true) == 0, p_復元);
            }

            return l_結果;
        }

        /// <summary>
        /// 選んだ向きの k-mer を、その向き、逆相補の向きの順で足す
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_結果">足す先</param>
        /// <param name="p_鍵"></param>
        /// <param name="p_Is順">鍵の向きを足すか</param>
        /// <param name="p_Is逆">逆相補の向きを足すか</param>
        /// <param name="p_復元">鍵から塩基 ID 列への変換</param>
        private static void V_足す_向き<T>(List<byte[]> p_結果, T p_鍵, bool p_Is順, bool p_Is逆, Func<T, byte[]> p_復元)
        {
            if (!p_Is順 && !p_Is逆)
            {
                return;
            }

            var l_塩基列 = p_復元(p_鍵);
            if (p_Is順)
            {
                p_結果.Add(l_塩基列);
            }

            if (p_Is逆)
            {
                p_結果.Add(Util.V_逆相補(l_塩基列).ToArray());
            }
        }

        #endregion
    }
}
