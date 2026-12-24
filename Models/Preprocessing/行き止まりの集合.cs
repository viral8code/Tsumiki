using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// どちらかの向きで続きの無い k-mer の正規形の集合
    /// </summary>
    internal sealed class 行き止まりの集合
    {
        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 正規形の詰めた値 (k &lt;= 128)
        /// </summary>
        private readonly HashSet<(UInt128 A_上位, UInt128 A_下位)> _値群 = [];

        /// <summary>
        /// 正規形の鍵 (k &gt; 128)
        /// </summary>
        private readonly HashSet<KmerKey> _鍵群 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// k-mer の種類数
        /// </summary>
        public int A_件数 => this._値群.Count + this._鍵群.Count;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 続きの無い向きの k-mer から集合を作る
        /// </summary>
        /// <param name="p_行き止まり群">続きの無い向きの k-mer (塩基 ID 列)</param>
        /// <param name="p_k長">k 長</param>
        public 行き止まりの集合(IReadOnlyList<byte[]> p_行き止まり群, int p_k長)
        {
            this._k長 = p_k長;
            foreach (var l_kmer in p_行き止まり群)
            {
                _ = p_k長 <= TrustedKmerIndex.C_パック値のk上限 ? this._値群.Add(TrustedKmerIndex.Get_正規形_値(l_kmer)) : this._鍵群.Add(KmerKey.Get_正規形(l_kmer));
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードの窓のいずれかが集合に入るか (曖昧塩基を含む窓は飛ばす)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns>救済できる長さがあり、入る窓が 1 つでもあれば true</returns>
        public bool Is含む(string p_リード)
        {
            return p_リード.Length >= this._k長 + 2 && (this._k長 <= TrustedKmerIndex.C_パック値のk上限 ? this.Is含む_詰めた値(p_リード) : this.Is含む_語の並び(p_リード));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードの窓のいずれかが集合に入るか (k &lt;= 128)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns></returns>
        private bool Is含む_詰めた値(string p_リード)
        {
            var l_窓 = new RollingKmer(this._k長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵) && this._値群.Contains(l_鍵))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// リードの窓のいずれかが集合に入るか (k &gt; 128)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns></returns>
        private bool Is含む_語の並び(string p_リード)
        {
            var l_窓 = new WideRollingKmer(this._k長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵) && this._鍵群.Contains(l_鍵))
                {
                    return true;
                }
            }

            return false;
        }

        #endregion
    }
}
