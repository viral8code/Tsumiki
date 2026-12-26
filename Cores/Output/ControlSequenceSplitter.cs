using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Output
{
    /// <summary>
    /// 最終の配列のうち、Illumina の対照の PhiX174 と見なせるものを、別の FASTA に分ける
    /// </summary>
    internal static class ControlSequenceSplitter
    {
        #region 定数

        /// <summary>
        /// 分ける配列の k-mer のうち、PhiX174 にあるものの割合 (これより多ければ分ける)
        /// </summary>
        public const double C_一致の割合 = 0.95D;

        /// <summary>
        /// 比べる k-mer の長さ
        /// </summary>
        private const int C_kmer長 = 31;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終の配列の FASTA から PhiX174 の配列を抜き、別の FASTA に書く<br/>
        /// 分けるものが無ければ最終の配列は書き換えず、前の実行が残した別の FASTA があれば消す
        /// </summary>
        /// <param name="p_最終パス">最終の配列の FASTA</param>
        /// <param name="p_対照のパス">分けた配列を書き出す先</param>
        /// <returns>分けた配列の ID と配列</returns>
        public static List<(string A_ID, string A_配列)> V_分ける(string p_最終パス, string p_対照のパス)
        {
            File.Delete(p_対照のパス);
            if (!File.Exists(p_最終パス))
            {
                return [];
            }

            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_分ける番号群 = Get_分ける番号群(l_配列群);
            if (l_分ける番号群.Count == 0)
            {
                return [];
            }

            var l_分けた配列群 = l_配列群.Where((_, l_番号) => l_分ける番号群.Contains(l_番号)).ToList();
            ShortSequenceSplitter.V_書き出し(p_対照のパス, l_分けた配列群);
            ShortSequenceSplitter.V_書き出し(p_最終パス, l_配列群.Where((_, l_番号) => !l_分ける番号群.Contains(l_番号)));
            return l_分けた配列群;
        }

        /// <summary>
        /// 別の FASTA に分ける配列の番号を求める。全部の配列が PhiX174 なら、それを読んだ試料と見て分けない
        /// </summary>
        /// <param name="p_配列群">最終の配列の ID と配列</param>
        /// <returns>分ける配列の番号</returns>
        public static HashSet<int> Get_分ける番号群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            var l_対照のkmer群 = Get_kmer列(PhiX174.C_配列 + PhiX174.C_配列[..(C_kmer長 - 1)]).ToHashSet();
            var l_分ける番号群 = Enumerable.Range(0, p_配列群.Count).Where(x => Is対照(p_配列群[x].A_配列, l_対照のkmer群)).ToHashSet();
            return l_分ける番号群.Count == p_配列群.Count ? [] : l_分ける番号群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の k-mer のほとんどが対照にあるか
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_対照のkmer群">対照の k-mer の正規形</param>
        /// <returns>k-mer が 1 つも取れない配列は false</returns>
        private static bool Is対照(string p_配列, HashSet<UInt128> p_対照のkmer群)
        {
            var l_kmer数 = 0;
            var l_一致した数 = 0;
            foreach (var l_kmer in Get_kmer列(p_配列))
            {
                l_kmer数++;
                l_一致した数 += p_対照のkmer群.Contains(l_kmer) ? 1 : 0;
            }

            return l_一致した数 > l_kmer数 * C_一致の割合;
        }

        /// <summary>
        /// 配列の k-mer の正規形を順に返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>曖昧塩基を含む k-mer を除いた正規形</returns>
        private static IEnumerable<UInt128> Get_kmer列(string p_配列)
        {
            var l_窓 = new RollingKmer(C_kmer長);
            foreach (var l_塩基 in p_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    yield return l_キー.A_下位;
                }
            }
        }

        #endregion
    }
}
