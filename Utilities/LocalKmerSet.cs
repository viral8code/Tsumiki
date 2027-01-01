using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 局所アセンブリ用の、ディスクを使わないインメモリの k-mer 集合
    /// </summary>
    /// <param name="p_k長">k 長</param>
    internal sealed class LocalKmerSet(int p_k長) : IKmerLookup
    {
        #region 内部変数

        /// <summary>
        /// 正規形の k-mer を鍵に持つ表 (値は使わない)
        /// </summary>
        private readonly 信頼kmer表 _表 = new((p_k長 + 31) >> 5, 0L);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer を 1 件登録する
        /// </summary>
        /// <param name="p_kmer"></param>
        public void V_登録(ReadOnlySpan<byte> p_kmer)
        {
            if (p_k長 > TrustedKmerIndex.C_パック値のk上限)
            {
                _ = this._表.Is成功_追加(KmerKey.Get_正規形(p_kmer).A_パック済みデータ, 0UL);
                return;
            }

            var (l_上位, l_下位) = TrustedKmerIndex.Get_正規形_値(p_kmer);
            this.V_登録_正規形(l_上位, l_下位);
        }

        /// <summary>
        /// 配列の、曖昧塩基を含まない k-mer をすべて覚える
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        public void V_登録_配列(string p_配列)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            if (p_k長 > TrustedKmerIndex.C_パック値のk上限)
            {
                var l_大きい窓 = new WideRollingKmer(p_k長);
                foreach (var l_塩基 in p_配列)
                {
                    if (l_大きい窓.Is成功_追加(l_塩基, out var l_鍵))
                    {
                        _ = this._表.Is成功_追加(l_鍵.A_パック済みデータ, 0UL);
                    }
                }

                return;
            }

            var l_窓 = new RollingKmer(p_k長);
            foreach (var l_塩基 in p_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵))
                {
                    this.V_登録_正規形(l_鍵.A_上位, l_鍵.A_下位);
                }
            }
        }

        /// <summary>
        /// kmer (順鎖・逆鎖いずれの向きでもよい) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public bool Haskmer(Span<byte> p_kmer)
        {
            if (p_k長 > TrustedKmerIndex.C_パック値のk上限)
            {
                return this._表.Get_番号(KmerKey.Get_正規形(p_kmer).A_パック済みデータ) != 信頼kmer表.C_無し;
            }

            var (l_上位, l_下位) = TrustedKmerIndex.Get_正規形_値(p_kmer);
            return this.Haskmer_正規形(l_上位, l_下位);
        }

        /// <summary>
        /// 正規形の右詰めパック値 (k &lt;= 128) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns></returns>
        public bool Haskmer_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            return this._表.Get_番号(p_上位, p_下位) != 信頼kmer表.C_無し;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 正規形の右詰めパック値 (k &lt;= 128) を登録する
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        private void V_登録_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            信頼kmer表.V_書く_鍵(p_上位, p_下位, l_鍵);
            _ = this._表.Is成功_追加(l_鍵, 0UL);
        }

        #endregion
    }
}
