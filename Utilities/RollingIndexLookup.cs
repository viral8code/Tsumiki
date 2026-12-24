using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 1 塩基ずつ転がした k-mer で、信頼できる k-mer 集合を引く
    /// </summary>
    /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
    internal sealed class RollingIndexLookup(TrustedKmerIndex p_kmerインデックス)
    {
        #region 内部変数

        /// <summary>
        /// 語の並びで転がす窓 (k &gt; 128)、使わなければ null
        /// </summary>
        private readonly WideRollingKmer? _大きい窓 = p_kmerインデックス.A_k長 > TrustedKmerIndex.C_パック値のk上限 ? new WideRollingKmer(p_kmerインデックス.A_k長) : null;

        /// <summary>
        /// 詰めた値で転がす窓 (k &lt;= 128)
        /// </summary>
        private RollingKmer _窓 = new(Math.Min(p_kmerインデックス.A_k長, TrustedKmerIndex.C_パック値のk上限));

        /// <summary>
        /// 今の窓の正規形 (k &lt;= 128)
        /// </summary>
        private (UInt128 A_上位, UInt128 A_下位) _鍵;

        /// <summary>
        /// 今の窓の正規形 (k &gt; 128)
        /// </summary>
        private KmerKey _大きい鍵;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 末尾に 1 塩基を足す
        /// </summary>
        /// <param name="p_塩基">塩基文字</param>
        /// <returns>曖昧塩基を含まない k 塩基が揃っていれば true</returns>
        public bool Is成功_追加(char p_塩基)
        {
            return this._大きい窓 is { } l_大きい窓 ? l_大きい窓.Is成功_追加(p_塩基, out this._大きい鍵) : this._窓.Is成功_追加(p_塩基, out this._鍵);
        }

        /// <summary>
        /// 今の窓の k-mer の出現回数
        /// </summary>
        /// <returns>集合に無ければ 0</returns>
        public ulong Get_カバレッジ()
        {
            return this._大きい窓 is null ? p_kmerインデックス.Get_カバレッジ_正規形(this._鍵.A_上位, this._鍵.A_下位) : p_kmerインデックス.Get_カバレッジ_正規形(this._大きい鍵);
        }

        /// <summary>
        /// 今の窓の k-mer が配列に 1 回出たことを数える
        /// </summary>
        /// <returns>集合に無ければ false</returns>
        public bool Is成功_数える_配列()
        {
            return this._大きい窓 is null ? p_kmerインデックス.Is成功_数える_配列_正規形(this._鍵.A_上位, this._鍵.A_下位) : p_kmerインデックス.Is成功_数える_配列_正規形(this._大きい鍵);
        }

        /// <summary>
        /// 今の窓の k-mer の、配列に出た数を 0 に戻す
        /// </summary>
        public void V_戻す_配列の数()
        {
            if (this._大きい窓 is null)
            {
                p_kmerインデックス.V_戻す_配列の数_正規形(this._鍵.A_上位, this._鍵.A_下位);
            }
            else
            {
                p_kmerインデックス.V_戻す_配列の数_正規形(this._大きい鍵);
            }
        }

        #endregion
    }
}
