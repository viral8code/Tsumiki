using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// アセンブリが観測された k-mer とその出現回数に対して辻褄が合っているかの自己検査
    /// </summary>
    internal static class AssemblyValidator
    {
        #region 公開メソッド

        /// <summary>
        /// FASTA のアセンブリを、k-mer インデックスが保持する信頼できる k-mer 集合と突き合わせる
        /// </summary>
        /// <param name="p_FASTAパス">突き合わせる FASTA のパス</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_単一コピー基準値">その k-mer が何回現れてよいかをカバレッジから見積もるための基準値</param>
        /// <returns>自己検査の結果</returns>
        public static 整合性検査結果? Get_検査結果(string p_FASTAパス, TrustedKmerIndex p_kmerインデックス, int p_k長, double p_単一コピー基準値)
        {
            using var l_計測 = new StageTimer($"assembly-validation k={p_k長}");
            var l_配列群 = FastaReader.Get_全エントリ(p_FASTAパス).Select(static x => x.A_配列).ToList();
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var (l_延べ数, l_集合に無い種類数) = SequenceKmerScanner.V_数える(p_kmerインデックス, l_配列群, l_スレッド数);
            try
            {
                return Get_集計(p_kmerインデックス, l_延べ数, l_集合に無い種類数, p_単一コピー基準値);
            }
            finally
            {
                SequenceKmerScanner.V_戻す_数(p_kmerインデックス, l_配列群, l_スレッド数);
            }
        }

        /// <summary>
        /// 自己検査の結果をログへ出力する
        /// </summary>
        /// <param name="p_ラベル">どの成果物に対する検査かを表す名前</param>
        /// <param name="p_検査結果">自己検査の結果、調べられなかった場合は null</param>
        public static void V_出力_検査結果(string p_ラベル, 整合性検査結果? p_検査結果)
        {
            if (p_検査結果 is not { } l_結果)
            {
                Logger.V_出力(メッセージID.検査_対象外のk長, p_ラベル);
                return;
            }

            Logger.V_出力(メッセージID.検査_取りこぼし, p_ラベル, l_結果.A_信頼kmer数, l_結果.A_取りこぼし数, l_結果.A_取りこぼし率);
            Logger.V_出力(メッセージID.検査_出しすぎ, p_ラベル, l_結果.A_アセンブリ内の延べ数, l_結果.A_余分な延べ数, l_結果.A_出しすぎ率, l_結果.A_出しすぎkmer種類数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 信頼できる k-mer ごとに、アセンブリに出た数を、カバレッジから見積もったコピー数と突き合わせる
        /// </summary>
        /// <param name="p_kmerインデックス">アセンブリの k-mer を数えた集合</param>
        /// <param name="p_延べ数">アセンブリの k-mer の延べ数</param>
        /// <param name="p_集合に無い種類数">アセンブリの k-mer のうち、信頼できる k-mer 集合に無いものの種類数</param>
        /// <param name="p_単一コピー基準値">その k-mer が何回現れてよいかをカバレッジから見積もるための基準値</param>
        /// <returns>自己検査の結果</returns>
        private static 整合性検査結果 Get_集計(TrustedKmerIndex p_kmerインデックス, long p_延べ数, long p_集合に無い種類数, double p_単一コピー基準値)
        {
            var l_信頼kmer数 = 0L;
            var l_取りこぼし数 = 0L;
            var l_出しすぎ種類数 = 0L;
            var l_余分な延べ数 = 0L;
            foreach (var (l_カバレッジ, l_出現数) in p_kmerインデックス.Get_カバレッジと配列の数一覧())
            {
                l_信頼kmer数++;
                if (l_出現数 == 0L)
                {
                    l_取りこぼし数++;
                    continue;
                }

                var l_期待コピー数 = p_単一コピー基準値 <= 0D ? long.MaxValue : Math.Max(1, (int)Math.Round(l_カバレッジ / p_単一コピー基準値));
                if (l_出現数 > l_期待コピー数)
                {
                    l_出しすぎ種類数++;
                    l_余分な延べ数 += l_出現数 - l_期待コピー数;
                }
            }

            return new 整合性検査結果(l_信頼kmer数, p_延べ数, l_信頼kmer数 - l_取りこぼし数 + p_集合に無い種類数, l_取りこぼし数, l_出しすぎ種類数, l_余分な延べ数);
        }

        #endregion
    }
}
