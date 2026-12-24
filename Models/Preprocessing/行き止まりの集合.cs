using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// どちらかの向きで続きの無い k-mer の正規形の集合
    /// </summary>
    internal sealed class 行き止まりの集合
    {
        #region 定数

        /// <summary>
        /// リードを先に見分ける、k-mer の中の短い目印の長さの上限
        /// </summary>
        private const int C_目印の長さの上限 = 13;

        #endregion

        #region 内部変数

        /// <summary>
        /// 目印の長さ
        /// </summary>
        private readonly int _目印の長さ;

        /// <summary>
        /// 集合の k-mer から 1 つずつ選んだ目印 (両鎖で小さい方の値ごとに 1 bit)
        /// </summary>
        private readonly ulong[] _目印;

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

        /// <summary>
        /// 集合を引く前に、ほとんどの窓を落とすふるい
        /// </summary>
        private readonly ブルームフィルタ _ふるい;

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
            this._ふるい = new ブルームフィルタ(p_行き止まり群.Count);
            this._目印の長さ = Math.Min(p_k長, C_目印の長さの上限);
            this._目印 = new ulong[((1 << (2 * this._目印の長さ)) + 63) >> 6];
            foreach (var l_kmer in p_行き止まり群)
            {
                var l_目印 = this.Get_目印(l_kmer);
                this._目印[l_目印 >> 6] |= 1UL << (int)(l_目印 & 63UL);
                if (p_k長 <= TrustedKmerIndex.C_パック値のk上限)
                {
                    var l_値 = TrustedKmerIndex.Get_正規形_値(l_kmer);
                    _ = this._値群.Add(l_値);
                    this._ふるい.V_追加(Get_ハッシュ(l_値));
                }
                else
                {
                    var l_鍵 = KmerKey.Get_正規形(l_kmer);
                    _ = this._鍵群.Add(l_鍵);
                    this._ふるい.V_追加(Get_ハッシュ(l_鍵));
                }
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
            return p_リード.Length >= this._k長 + 2 && this.Has目印(p_リード) && (this._k長 <= TrustedKmerIndex.C_パック値のk上限 ? this.Is含む_詰めた値(p_リード) : this.Is含む_語の並び(p_リード));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k-mer の中の短い並びのうち、混ぜた値が最も小さいもの
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>両鎖で小さい方の詰めた値</returns>
        private ulong Get_目印(byte[] p_kmer)
        {
            var l_窓 = new SmallRollingKmer(this._目印の長さ);
            var (l_目印, l_最小) = (0UL, ulong.MaxValue);
            foreach (var l_塩基ID in p_kmer)
            {
                if (l_窓.Is成功_追加(Util.Get_塩基文字(l_塩基ID), out var l_値) && ブルームフィルタ.Get_混合(l_値) is var l_混ぜた値 && l_混ぜた値 <= l_最小)
                {
                    (l_目印, l_最小) = (l_値, l_混ぜた値);
                }
            }

            return l_目印;
        }

        /// <summary>
        /// リードが目印を 1 つでも含むか (集合の k-mer を含むリードは、必ずその目印を含む)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns></returns>
        private bool Has目印(string p_リード)
        {
            var l_窓 = new SmallRollingKmer(this._目印の長さ);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_値) && (this._目印[l_値 >> 6] >> (int)(l_値 & 63UL) & 1UL) != 0UL)
                {
                    return true;
                }
            }

            return false;
        }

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
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵) && this._ふるい.Has候補(Get_ハッシュ(l_鍵)) && this._値群.Contains(l_鍵))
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
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵) && this._ふるい.Has候補(Get_ハッシュ(l_鍵)) && this._鍵群.Contains(l_鍵))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// ふるいに使うハッシュ (k &lt;= 128)
        /// </summary>
        /// <param name="p_値">正規形の詰めた値</param>
        /// <returns></returns>
        private static ulong Get_ハッシュ((UInt128 A_上位, UInt128 A_下位) p_値)
        {
            return ブルームフィルタ.Get_ハッシュ(p_値.A_下位 ^ p_値.A_上位);
        }

        /// <summary>
        /// ふるいに使うハッシュ (k &gt; 128)
        /// </summary>
        /// <param name="p_鍵">正規形の鍵</param>
        /// <returns></returns>
        private static ulong Get_ハッシュ(KmerKey p_鍵)
        {
            var l_値 = 0UL;
            foreach (var l_語 in p_鍵.A_パック済みデータ)
            {
                l_値 = (l_値 ^ l_語) * KmerKey.C_ハッシュの乗数;
            }

            return ブルームフィルタ.Get_混合(l_値);
        }

        #endregion
    }
}
