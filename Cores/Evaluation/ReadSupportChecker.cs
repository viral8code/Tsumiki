using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 出した配列の各位置について、そこを跨ぐ r-mer がリードに 1 度でも現れるかを調べる
    /// </summary>
    internal static class ReadSupportChecker
    {
        #region 定数

        /// <summary>
        /// 照合を待つリードの、スレッド 1 つあたりの数
        /// </summary>
        private const int C_スレッドあたりの待ち行列 = 256;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終成果物がリードに裏付けられているかを調べる
        /// </summary>
        /// <param name="p_FASTAパス">調べる FASTA のパス</param>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_r長">支持を問う r-mer の長さ、2 bit パックの上限を超えられない</param>
        /// <returns>検査結果、調べられなかった場合は null</returns>
        public static 支持検査結果? Get_検査結果(string p_FASTAパス, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_r長)
        {
            if (p_r長 is < 1 or > 64 || !File.Exists(p_FASTAパス))
            {
                return null;
            }

            var l_全件 = FastaReader.Get_全エントリ(p_FASTAパス);
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_表 = new リード支持の表([.. l_全件.Select(static x => x.A_配列)], p_r長, l_スレッド数);
            if (l_表.A_Is空)
            {
                return null;
            }

            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * C_スレッドあたりの待ち行列, FastqReader.Get_生リード列([.. p_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード })]), (l_リード, _) => l_表.V_記録(l_リード));
            return Get_集計(l_全件, l_表, p_r長);
        }

        /// <summary>
        /// 検査結果をログへ出力する
        /// </summary>
        /// <param name="p_結果">検査結果、調べられなかった場合は null</param>
        public static void V_出力_検査結果(支持検査結果? p_結果)
        {
            if (p_結果 is not { } l_結果)
            {
                return;
            }

            Logger.V_出力(メッセージID.支持検査の結果, l_結果.A_r長, l_結果.A_支持のない位置数, l_結果.A_調べた位置数, $"{l_結果.A_支持のない率:F4}", l_結果.A_区間.Count);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 印の付かなかった位置を数え、連続しているものを一つの区間にまとめる
        /// </summary>
        /// <param name="p_全件">アセンブリの全配列</param>
        /// <param name="p_表">リードを流し終えた表 (同じ順の配列から作ったもの)</param>
        /// <param name="p_r長">支持を問う r-mer の長さ</param>
        /// <returns>検査結果</returns>
        private static 支持検査結果 Get_集計(IReadOnlyList<(string A_ID, string A_配列)> p_全件, リード支持の表 p_表, int p_r長)
        {
            var l_調べた = 0L;
            var l_支持なし = 0L;
            List<支持のない区間> l_区間 = [];
            var l_先頭 = 0;
            foreach (var (l_ID, l_配列) in p_全件)
            {
                var l_数 = Math.Max(0, l_配列.Length - p_r長 + 1);
                var l_開始 = -1;
                for (var l_位置 = 0; l_位置 < l_数; l_位置++)
                {
                    var l_Is現れた = p_表.Is現れた(l_先頭 + l_位置);
                    l_調べた += l_Is現れた is null ? 0L : 1L;
                    if (l_Is現れた is not false)
                    {
                        V_閉じる(l_区間, l_ID, ref l_開始, l_位置 - 1, p_r長);
                        continue;
                    }

                    l_支持なし++;
                    l_開始 = l_開始 < 0 ? l_位置 : l_開始;
                }

                V_閉じる(l_区間, l_ID, ref l_開始, l_数 - 1, p_r長);
                l_先頭 += l_配列.Length + 1;
            }

            return new 支持検査結果(p_r長, l_調べた, l_支持なし, l_区間);
        }

        /// <summary>
        /// 続いていた支持なしの並びを区間として確定する
        /// </summary>
        /// <param name="p_区間">確定した区間の集まり</param>
        /// <param name="p_ID">配列 ID</param>
        /// <param name="p_開始">続いている並びの開始位置、続いていなければ -1</param>
        /// <param name="p_終わり">続いている並びの終了位置</param>
        /// <param name="p_r長">支持を問う r-mer の長さ</param>
        private static void V_閉じる(List<支持のない区間> p_区間, string p_ID, ref int p_開始, int p_終わり, int p_r長)
        {
            if (p_開始 < 0)
            {
                return;
            }

            p_区間.Add(new 支持のない区間(p_ID, p_開始 + 1, p_終わり + p_r長));
            p_開始 = -1;
        }

        #endregion
    }
}
