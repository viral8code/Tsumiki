using System.Numerics;
using System.Runtime.InteropServices;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 隣の印を見て、1 歩に 1 回だけ k-mer を引きながら進む unitig の walk (呼ぶ前に、集合に隣の印を用意しておく)
    /// </summary>
    /// <param name="p_kmerインデックス">隣の印を用意した、信頼できる k-mer 集合</param>
    /// <param name="p_Is折り返しで止める">次の k-mer が今の k-mer の逆相補なら止めるか (環を 1 周する走査だけ偽)</param>
    internal sealed class UnitigWalk(TrustedKmerIndex p_kmerインデックス, bool p_Is折り返しで止める = true)
    {
        #region 内部変数

        /// <summary>
        /// 詰めた値の前後に塩基を足す部品 (k &lt;= 128)、使わなければ null
        /// </summary>
        private readonly PackedKmerStepper? _辿り = p_kmerインデックス.A_k長 <= TrustedKmerIndex.C_パック値のk上限 ? new PackedKmerStepper(p_kmerインデックス.A_k長) : null;

        /// <summary>
        /// 語の並びを転がす作業域 (k &gt; 128)、使わなければ null
        /// </summary>
        private readonly 大きいkの作業域? _作業域 = p_kmerインデックス.A_k長 > TrustedKmerIndex.C_パック値のk上限 ? new 大きいkの作業域(p_kmerインデックス.A_k長) : null;

        /// <summary>
        /// 組み立て中の配列 (塩基 ID)
        /// </summary>
        private readonly List<byte> _配列 = [];

        /// <summary>
        /// 最後に進んだ k-mer の件の番号
        /// </summary>
        private int _終わりの番号;

        /// <summary>
        /// 最後に進んだ k-mer が正規形の向きか
        /// </summary>
        private bool _Is終わりが正規;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 開始 k-mer から、続きが 1 つで、その入次数も 1 である間だけ前進して unitig を返す (自分の逆相補への折り返しでも止まる)
        /// </summary>
        /// <param name="p_開始kmer">walk の起点となる、信頼できる k-mer</param>
        /// <returns>組み上がった unitig</returns>
        public 走査結果 Get_走査結果(ReadOnlySpan<byte> p_開始kmer)
        {
            var l_平均カバレッジ = this.Get_進んだ平均カバレッジ(p_開始kmer);
            return new 走査結果(UnitigWalk.Get_文字列(CollectionsMarshal.AsSpan(this._配列)), l_平均カバレッジ);
        }

        /// <summary>
        /// 開始点から同じように前進して、塩基 ID 列と平均カバレッジと、終わりから逆相補の向きに見た開始点を返す
        /// </summary>
        /// <param name="p_開始点">walk の起点となる k-mer の件の番号の 2 倍 (逆相補の向きなら + 1)</param>
        /// <returns></returns>
        public (byte[] A_塩基列, double A_平均カバレッジ, int A_反対の開始点) Get_塩基列(int p_開始点)
        {
            var l_平均カバレッジ = this.Get_進んだ平均カバレッジ(p_kmerインデックス.Get_塩基列_向き(p_開始点));
            return ([.. this._配列], l_平均カバレッジ, (2 * this._終わりの番号) + (this._Is終わりが正規 ? 1 : 0));
        }

        /// <summary>
        /// 塩基 ID 列を文字列にする
        /// </summary>
        /// <param name="p_塩基列">塩基 ID 列</param>
        /// <returns></returns>
        public static string Get_文字列(ReadOnlySpan<byte> p_塩基列)
        {
            return string.Create(p_塩基列.Length, p_塩基列, static (l_文字列, l_塩基列) =>
            {
                for (var l_位置 = 0; l_位置 < l_文字列.Length; l_位置++)
                {
                    l_文字列[l_位置] = Util.Get_塩基文字(l_塩基列[l_位置]);
                }
            });
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 開始 k-mer から前進して配列を組み立てる
        /// </summary>
        /// <param name="p_開始kmer">walk の起点となる、信頼できる k-mer</param>
        /// <returns>通った k-mer の出現回数の平均</returns>
        private double Get_進んだ平均カバレッジ(ReadOnlySpan<byte> p_開始kmer)
        {
            this._配列.Clear();
            this._配列.AddRange(p_開始kmer);
            var l_合計 = this._辿り is { } l_辿り ? this.Get_進んだカバレッジの合計(l_辿り, l_辿り.Get_状態(p_開始kmer)) : this.Get_進んだカバレッジの合計(this._作業域!, new KmerKey(p_開始kmer));
            return (double)l_合計 / (this._配列.Count - p_開始kmer.Length + 1);
        }

        /// <summary>
        /// 開始 k-mer から前進し、通った塩基を配列に足す (k &lt;= 128)
        /// </summary>
        /// <param name="p_辿り">前後に塩基を足す部品</param>
        /// <param name="p_開始">開始 k-mer とその逆相補</param>
        /// <returns>通った k-mer の出現回数の合計</returns>
        private ulong Get_進んだカバレッジの合計(PackedKmerStepper p_辿り, 長状態 p_開始)
        {
            var l_状態 = p_開始;
            var l_Is正規 = PackedKmerStepper.Is順が正規(l_状態);
            var l_番号 = p_kmerインデックス.Get_番号(l_状態);
            var l_値 = p_kmerインデックス.Get_生の値(l_番号);
            var l_合計 = TrustedKmerIndex.Get_カバレッジ(l_値);
            while (true)
            {
                this._終わりの番号 = l_番号;
                this._Is終わりが正規 = l_Is正規;
                var l_後ろの印 = (uint)TrustedKmerIndex.Get_後ろの印(l_値, l_Is正規);
                if (!BitOperations.IsPow2(l_後ろの印))
                {
                    return l_合計;
                }

                var l_塩基の値 = BitOperations.TrailingZeroCount(l_後ろの印);
                var l_次 = p_辿り.Get_後ろへ足した(l_状態, l_塩基の値);
                if (p_Is折り返しで止める && l_次.A_順上 == l_状態.A_逆上 && l_次.A_順下 == l_状態.A_逆下)
                {
                    return l_合計;
                }

                l_状態 = l_次;
                l_Is正規 = PackedKmerStepper.Is順が正規(l_状態);
                l_番号 = p_kmerインデックス.Get_番号(l_状態);
                l_値 = p_kmerインデックス.Get_生の値(l_番号);
                if (!BitOperations.IsPow2((uint)TrustedKmerIndex.Get_前の印(l_値, l_Is正規)) || (l_状態.A_順上 == p_開始.A_順上 && l_状態.A_順下 == p_開始.A_順下))
                {
                    return l_合計;
                }

                this._配列.Add((byte)(l_塩基の値 + 1));
                l_合計 += TrustedKmerIndex.Get_カバレッジ(l_値);
            }
        }

        /// <summary>
        /// 開始 k-mer から前進し、通った塩基を配列に足す (k &gt; 128)
        /// </summary>
        /// <param name="p_作業域">語の並びを転がす作業域</param>
        /// <param name="p_開始">開始 k-mer</param>
        /// <returns>通った k-mer の出現回数の合計</returns>
        private ulong Get_進んだカバレッジの合計(大きいkの作業域 p_作業域, KmerKey p_開始)
        {
            p_作業域.V_読込(p_開始);
            var l_開始 = (ulong[])p_作業域.A_順.Clone();
            p_作業域.A_順.CopyTo(p_作業域.A_候補);
            p_作業域.A_逆.CopyTo(p_作業域.A_候補の逆);
            var l_Is正規 = p_作業域.Is候補が正規();
            var l_番号 = p_kmerインデックス.Get_番号(p_作業域.Get_候補の鍵());
            var l_値 = p_kmerインデックス.Get_生の値(l_番号);
            var l_合計 = TrustedKmerIndex.Get_カバレッジ(l_値);
            while (true)
            {
                this._終わりの番号 = l_番号;
                this._Is終わりが正規 = l_Is正規;
                var l_後ろの印 = (uint)TrustedKmerIndex.Get_後ろの印(l_値, l_Is正規);
                if (!BitOperations.IsPow2(l_後ろの印))
                {
                    return l_合計;
                }

                var l_塩基の値 = BitOperations.TrailingZeroCount(l_後ろの印);
                p_作業域.V_書く_後ろの候補(p_作業域.A_順, p_作業域.A_逆, l_塩基の値);
                if (p_Is折り返しで止める && p_作業域.A_候補.AsSpan().SequenceEqual(p_作業域.A_逆))
                {
                    return l_合計;
                }

                l_Is正規 = p_作業域.Is候補が正規();
                l_番号 = p_kmerインデックス.Get_番号(p_作業域.Get_候補の鍵());
                l_値 = p_kmerインデックス.Get_生の値(l_番号);
                if (!BitOperations.IsPow2((uint)TrustedKmerIndex.Get_前の印(l_値, l_Is正規)) || p_作業域.A_候補.AsSpan().SequenceEqual(l_開始))
                {
                    return l_合計;
                }

                this._配列.Add((byte)(l_塩基の値 + 1));
                l_合計 += TrustedKmerIndex.Get_カバレッジ(l_値);
                p_作業域.A_候補.CopyTo(p_作業域.A_順);
                p_作業域.A_候補の逆.CopyTo(p_作業域.A_逆);
            }
        }

        #endregion
    }
}
