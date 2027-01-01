using System.Collections.Concurrent;
using System.Numerics;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer が配列に出る数を、出現回数の値の上位に置いて数える部分
    /// </summary>
    internal partial class TrustedKmerIndex
    {
        #region 定数

        /// <summary>
        /// 配列の k-mer を引くとき、まとめて引く件数
        /// </summary>
        private const int C_配列からまとめて引く件数 = 256;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 正規形の k-mer が配列に 1 回出たことを、出現回数の値の上位に足す (k &lt;= 128、戻すまで出現回数は引けない)
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns>信頼できる k-mer 集合に無ければ false</returns>
        public bool Is成功_数える_配列_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            return this.Is成功_足す_配列の数(this.Get_番号_正規形(this._信頼kmer!, p_上位, p_下位));
        }

        /// <summary>
        /// 正規形の k-mer が配列に 1 回出たことを、出現回数の値の上位に足す (k &gt; 128、戻すまで出現回数は引けない)
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns>信頼できる k-mer 集合に無ければ false</returns>
        public bool Is成功_数える_配列_正規形(KmerKey p_正規形)
        {
            return this.Is成功_足す_配列の数(this.Get_番号(p_正規形));
        }

        /// <summary>
        /// 正規形の k-mer の、配列に出た数を 0 に戻す (k &lt;= 128)
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        public void V_戻す_配列の数_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            this.V_戻す_配列の数(this.Get_番号_正規形(this._信頼kmer!, p_上位, p_下位));
        }

        /// <summary>
        /// 正規形の k-mer の、配列に出た数を 0 に戻す (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形"></param>
        public void V_戻す_配列の数_正規形(KmerKey p_正規形)
        {
            this.V_戻す_配列の数(this.Get_番号(p_正規形));
        }

        /// <summary>
        /// 配列の区間ごとに、信頼できる k-mer が配列に出た数を並列に足す (戻すまで出現回数は引けない)
        /// </summary>
        /// <param name="p_配列群">数える配列</param>
        /// <param name="p_スレッド数">並列度</param>
        public void V_数える_配列群(IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            _ = Parallel.ForEach(SequenceKmerScanner.Get_区間群(p_配列群, this._k長), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, l_区間 =>
            {
                var l_番号群 = new int[l_区間.A_終了 - l_区間.A_開始];
                this.V_引く_配列(p_配列群[l_区間.A_配列番号], l_区間.A_開始, l_番号群);
                foreach (var l_番号 in l_番号群)
                {
                    _ = this.Is成功_足す_配列の数(l_番号);
                }
            });
        }

        /// <summary>
        /// すべての k-mer の、配列に出た数を 0 に戻す (数えた配列を辿らずに、値を並んだ順に直す)
        /// </summary>
        /// <param name="p_スレッド数">並列度</param>
        public void V_戻す_配列の数_全部(int p_スレッド数)
        {
            var l_表 = this._信頼kmer!;
            if (l_表.A_番号の上限 == 0)
            {
                return;
            }

            _ = Parallel.ForEach(Partitioner.Create(0, l_表.A_番号の上限), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, l_範囲 =>
            {
                for (var l_番号 = l_範囲.Item1; l_番号 < l_範囲.Item2; l_番号++)
                {
                    if (l_表.Is使用中(l_番号))
                    {
                        l_表.Get_値の参照(l_番号) &= (1UL << C_配列の数の桁) - 1UL;
                    }
                }
            });
        }

        /// <summary>
        /// 数えた配列に出た k-mer か
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>信頼できる k-mer で、配列に 1 回以上出ていれば true</returns>
        public bool Is配列に出た(ReadOnlySpan<byte> p_kmer)
        {
            return this.Get_生の値(p_kmer) >> C_配列の数の桁 > 0UL;
        }

        /// <summary>
        /// 配列の続いた位置から始まる k-mer の件の番号を、いくつかの k-mer の分ずつまとめて引く
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_開始">初めの k-mer の始まる位置</param>
        /// <param name="p_番号群">位置ごとの件の番号の書く先 (曖昧塩基を含むか集合に無ければ 信頼kmer表.C_無し)</param>
        public void V_引く_配列(string p_配列, int p_開始, Span<int> p_番号群)
        {
            var l_大きい窓 = this._辿り is null ? new WideRollingKmer(this._k長) : null;
            var l_窓 = new RollingKmer(Math.Min(this._k長, C_パック値のk上限));
            var l_鍵群 = new ulong[C_配列からまとめて引く件数 * this._語数];
            Span<int> l_位置群 = stackalloc int[C_配列からまとめて引く件数];
            Span<int> l_引いた番号群 = stackalloc int[C_配列からまとめて引く件数];
            var l_溜めた数 = 0;
            p_番号群.Fill(信頼kmer表.C_無し);
            for (var l_位置 = 1 - this._k長; l_位置 < p_番号群.Length; l_位置++)
            {
                var l_塩基 = p_配列[p_開始 + l_位置 + this._k長 - 1];
                var l_鍵 = l_鍵群.AsSpan(l_溜めた数 * this._語数, this._語数);
                if (l_大きい窓 is not null && l_大きい窓.Is成功_追加(l_塩基, out var l_大きい鍵))
                {
                    l_大きい鍵.A_パック済みデータ.CopyTo(l_鍵);
                }
                else if (l_大きい窓 is null && l_窓.Is成功_追加(l_塩基, out var l_詰めた値))
                {
                    信頼kmer表.V_書く_鍵(l_詰めた値.A_上位, l_詰めた値.A_下位, l_鍵);
                }
                else
                {
                    continue;
                }

                l_位置群[l_溜めた数++] = l_位置;
                if (l_溜めた数 == C_配列からまとめて引く件数)
                {
                    V_書き出す(this._信頼kmer!, l_鍵群, l_位置群[..l_溜めた数], l_引いた番号群, p_番号群);
                    l_溜めた数 = 0;
                }
            }

            V_書き出す(this._信頼kmer!, l_鍵群, l_位置群[..l_溜めた数], l_引いた番号群, p_番号群);

            static void V_書き出す(信頼kmer表 p_表, ulong[] p_鍵群, ReadOnlySpan<int> p_位置群, Span<int> p_引いた番号群, Span<int> p_書く先)
            {
                p_表.V_引く_まとめて(p_鍵群, p_引いた番号群[..p_位置群.Length]);
                for (var l_番目 = 0; l_番目 < p_位置群.Length; l_番目++)
                {
                    p_書く先[p_位置群[l_番目]] = p_引いた番号群[l_番目];
                }
            }
        }

        /// <summary>
        /// 件の番号ごとの印を置くのに要る語数
        /// </summary>
        /// <returns></returns>
        public int Get_印の語数()
        {
            return (this._信頼kmer!.A_番号の上限 + 63) >> 6;
        }

        /// <summary>
        /// 印の無い信頼できる k-mer を、Get_信頼kmer一覧 の順と向きで返す
        /// </summary>
        /// <param name="p_印">件の番号ごとの印 (1 件 1 bit)</param>
        /// <returns></returns>
        public List<byte[]> Get_印の無いkmer一覧(ulong[] p_印)
        {
            List<byte[]> l_結果 = [];
            for (var l_語 = 0; l_語 < p_印.Length; l_語++)
            {
                for (var l_残り = ~p_印[l_語]; l_残り != 0UL; l_残り &= l_残り - 1UL)
                {
                    var l_番号 = (l_語 << 6) + BitOperations.TrailingZeroCount(l_残り);
                    if (l_番号 < this._信頼kmer!.A_番号の上限 && this._信頼kmer.Is使用中(l_番号))
                    {
                        l_結果.Add(this.Get_塩基列(l_番号));
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 数えた配列に 1 回も出ない信頼できる k-mer を、Get_信頼kmer一覧 の順と向きで返す
        /// </summary>
        /// <returns></returns>
        public List<byte[]> Get_配列に出ないkmer一覧()
        {
            return [.. this.Get_向き一覧(static x => x >> C_配列の数の桁 == 0UL ? 1 : 0, false).Select(this.Get_塩基列_向き)];
        }

        /// <summary>
        /// 信頼できる k-mer ごとの、出現回数と、数えた配列に出た数を返す
        /// </summary>
        /// <returns></returns>
        public IEnumerable<(ulong A_カバレッジ, long A_配列の数)> Get_カバレッジと配列の数一覧()
        {
            var l_表 = this._信頼kmer!;
            for (var l_番号 = 0; l_番号 < l_表.A_番号の上限; l_番号++)
            {
                if (l_表.Is使用中(l_番号))
                {
                    var l_値 = l_表.Get_値の参照(l_番号);
                    yield return (l_値 & C_カバレッジのマスク, (long)(l_値 >> C_配列の数の桁));
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 出現回数の値の上位に、配列に出た数を 1 足す
        /// </summary>
        /// <param name="p_番号">件の番号、集合に無ければ 信頼kmer表.C_無し</param>
        /// <returns>集合に無ければ false</returns>
        private bool Is成功_足す_配列の数(int p_番号)
        {
            if (p_番号 == 信頼kmer表.C_無し)
            {
                return false;
            }

            _ = Interlocked.Add(ref this._信頼kmer!.Get_値の参照(p_番号), 1UL << C_配列の数の桁);
            return true;
        }

        /// <summary>
        /// 出現回数の値の上位の、配列に出た数を 0 に戻す
        /// </summary>
        /// <param name="p_番号">件の番号、集合に無ければ 信頼kmer表.C_無し</param>
        private void V_戻す_配列の数(int p_番号)
        {
            if (p_番号 != 信頼kmer表.C_無し)
            {
                _ = Interlocked.And(ref this._信頼kmer!.Get_値の参照(p_番号), (1UL << C_配列の数の桁) - 1UL);
            }
        }

        #endregion
    }
}
