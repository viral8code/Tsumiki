using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer が配列に出る数を、出現回数の値の上位に置いて数える部分
    /// </summary>
    internal partial class TrustedKmerIndex
    {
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
        /// 数えた配列に出た k-mer か
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>信頼できる k-mer で、配列に 1 回以上出ていれば true</returns>
        public bool Is配列に出た(ReadOnlySpan<byte> p_kmer)
        {
            return this.Get_生の値(p_kmer) >> C_配列の数の桁 > 0UL;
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
