using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// リファレンス無しでアセンブリの良さを測る
    /// </summary>
    internal static class AssemblyScorer
    {
        #region 定数

        /// <summary>
        /// 評価に含める配列の最小長
        /// </summary>
        private const int C_評価に含める最小長 = 500;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_FASTAパス のアセンブリを、アンカー k-mer 集合に対して評価する
        /// </summary>
        /// <param name="p_FASTAパス"></param>
        /// <param name="p_アンカーインデックス"></param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_単一コピー基準値"></param>
        /// <param name="p_推定ゲノムサイズ"></param>
        /// <param name="p_単一コピー上限">これ未満のカバレッジを単一コピーとみなす、未指定なら基準値の 1.5 倍</param>
        /// <returns></returns>
        public static アセンブリ評価? Get_評価(string p_FASTAパス, TrustedKmerIndex p_アンカーインデックス, int p_アンカーk長, double p_単一コピー基準値, long p_推定ゲノムサイズ, double? p_単一コピー上限 = null)
        {
            if (p_アンカーk長 > 64 || p_単一コピー基準値 <= 0D)
            {
                return null;
            }

            var l_エントリ群 = FastaReader.Get_全エントリ(p_FASTAパス).Where(static x => x.A_配列.Length >= C_評価に含める最小長).ToList();
            var l_配列群 = l_エントリ群.Select(static x => x.A_配列).ToList();
            var l_総延長 = l_配列群.Sum(static x => (long)x.Length);
            var l_環状群 = l_エントリ群.Where(static x => Util.Is環状の名前(x.A_ID)).ToList();
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_期待延べ数 = 0L;
            var l_欠損延べ数 = 0L;
            var l_過剰延べ数 = 0L;
            var l_単一コピー上限 = p_単一コピー上限 ?? KmerHistogram.C_単一コピー上限の最小比 * p_単一コピー基準値;
            SequenceKmerScanner.V_数える_信頼kmer(p_アンカーインデックス, l_配列群, l_スレッド数);
            foreach (var (l_カバレッジ, l_出現数) in p_アンカーインデックス.Get_カバレッジと配列の数一覧())
            {
                var l_期待コピー数 = KmerHistogram.Get_期待コピー数(l_カバレッジ, p_単一コピー基準値, l_単一コピー上限);
                l_期待延べ数 += l_期待コピー数;
                l_欠損延べ数 += Math.Max(0L, l_期待コピー数 - l_出現数);
                l_過剰延べ数 += Math.Max(0L, l_出現数 - l_期待コピー数);
            }

            SequenceKmerScanner.V_戻す_数(p_アンカーインデックス, l_配列群, l_スレッド数);
            return new アセンブリ評価(A_期待延べ数: l_期待延べ数, A_欠損延べ数: l_欠損延べ数, A_過剰延べ数: l_過剰延べ数, A_総延長: l_総延長, A_本数: l_配列群.Count, A_NG50: Get_NG50([.. l_配列群.Select(static x => x.Length)], p_推定ゲノムサイズ, l_総延長), A_環状本数: l_環状群.Count, A_環状化率: p_推定ゲノムサイズ > 0L ? (double)l_環状群.Sum(static x => (long)x.A_配列.Length) / p_推定ゲノムサイズ : 0D);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// NG50
        /// </summary>
        /// <param name="p_長さ一覧"></param>
        /// <param name="p_推定ゲノムサイズ"></param>
        /// <param name="p_総延長"></param>
        /// <returns></returns>
        private static long Get_NG50(List<int> p_長さ一覧, long p_推定ゲノムサイズ, long p_総延長)
        {
            var l_分母 = p_推定ゲノムサイズ > 0L ? p_推定ゲノムサイズ : p_総延長;
            if (l_分母 <= 0L)
            {
                return 0L;
            }

            var l_累積 = 0L;
            foreach (var l_長さ in p_長さ一覧.OrderByDescending(x => x))
            {
                l_累積 += l_長さ;
                if (l_累積 * 2L >= l_分母)
                {
                    return l_長さ;
                }
            }

            return 0L;
        }

        #endregion
    }
}
