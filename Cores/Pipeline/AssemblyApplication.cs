using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Pipeline
{
    /// <summary>
    /// コマンドラインの実行とパイプラインを調停する
    /// </summary>
    internal static class AssemblyApplication
    {
        #region 定数

        /// <summary>
        /// 項目 Unhandled Tsumiki s method
        /// </summary>
        private const string C_項目_Unhandled_Tsumiki_s_method = "Unhandled Tsumiki's method";

        /// <summary>
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

        /// <summary>
        /// 入力配置の制約メッセージ
        /// </summary>
        private const string C_入力配置の制約メッセージ = "Input reads must be outside the output directory";

        /// <summary>
        /// 項目 Output directory already y or specify  rs
        /// </summary>
        private const string C_項目_Output_directory_already_y_or_specify__rs = "Output directory already exists; choose a new -t directory or specify -rs";

        /// <summary>
        /// 項目 Assembly could not produce a result
        /// </summary>
        private const string C_項目_Assembly_could_not_produce_a_result = "Assembly could not produce a result";

        /// <summary>
        /// 一時ディレクトリの中で塩基列の控えを置くディレクトリ名
        /// </summary>
        private const string C_塩基列控えの置き場所名 = "bases";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// エントリポイント
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>成功なら 0、失敗なら 1</returns>
        public static int Get_終了コード(string[] p_引数列)
        {
            var l_元設定 = ConfigurationManager.A_実行時引数;
            try
            {
                V_実行(p_引数列);
                return 0;
            }
            catch (Exception l_例外)
            {
                Logger.V_出力_エラー(C_項目_Unhandled_Tsumiki_s_method, l_例外);
                if (Isメモリ不足(l_例外) && ConfigurationManager.A_実行時引数.A_メモリ上限 is { } l_上限)
                {
                    Logger.V_出力(メッセージID.メモリ上限で足りなかった, l_上限);
                }

                return 1;
            }
            finally
            {
                塩基列控え.V_全消去();
                塩基列控え.A_置き場所 = null;
                RepeatRMerVerifier.V_解放_共有索引();
                RepeatRMerVerifier.A_Is索引使用 = false;
                Logger.V_終了_ファイル出力();
                ConfigurationManager.A_実行時引数 = l_元設定;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 例外がメモリ不足か (並列処理の中で起きて AggregateException に包まれたものも含む)
        /// </summary>
        /// <param name="p_例外">例外</param>
        /// <returns>メモリ不足なら真</returns>
        private static bool Isメモリ不足(Exception p_例外)
        {
            return p_例外 is OutOfMemoryException || (p_例外 is AggregateException l_束 && l_束.Flatten().InnerExceptions.Any(static x => x is OutOfMemoryException));
        }

        /// <summary>
        /// 引数を解釈してアセンブリを最後まで走らせる
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        private static void V_実行(string[] p_引数列)
        {
            Console.OutputEncoding = Encoding.UTF8;
            if (p_引数列.Length == 0)
            {
                Console.WriteLine(HelpText.Get_概要());
                return;
            }

            var l_引数 = ArgumentsReader.Get_実行時引数(p_引数列);
            ConfigurationManager.A_実行時引数 = l_引数;
            Messages.A_言語 = l_引数.A_言語;
            Logger.A_水準 = l_引数.A_ログ水準;
            中間データ置き場.A_Is有効 = l_引数.A_Isオンメモリ;
            塩基列控え.A_置き場所 = Path.Combine(l_引数.A_一時ディレクトリ, C_塩基列控えの置き場所名);
            RepeatRMerVerifier.A_Is索引使用 = true;
            if (l_引数.A_Isバージョンモード)
            {
                Console.WriteLine(HelpText.Get_概要());
                return;
            }

            if (l_引数.A_Isヘルプモード)
            {
                Console.WriteLine(HelpText.Get_ヘルプ());
                return;
            }

            if (l_引数.A_メモリ上限バイト数 is { } l_上限)
            {
                Logger.V_出力(Util.Is成功_適用_ヒープ上限(l_上限) ? メッセージID.メモリ上限を掛けた : メッセージID.メモリ上限を掛けられなかった, l_引数.A_メモリ上限!);
            }

            if (l_引数.A_継ぎ目モデル.A_出所 != 継ぎ目モデル.C_組み込みの出所)
            {
                Logger.V_出力(メッセージID.継ぎ目モデルを読んだ, l_引数.A_継ぎ目モデル.A_出所, l_引数.A_継ぎ目モデル.A_名前);
            }

            if (中間データ置き場.A_Is有効)
            {
                foreach (var l_パス in l_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }).Where(x => !string.IsNullOrWhiteSpace(x)).Distinct())
                {
                    中間データ置き場.V_取り込み(l_パス);
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 入力リードをメモリに読み込んだ (圧縮後 {中間データ置き場.A_使用量 / 1048576D:F0} MB)"));
            }

            for (var l_引 = 0; l_引 < l_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = l_引数.A_ライブラリ群[l_引];
                PhredSniffer.V_解決_Phredオフセット(l_引数, l_引, l_順リード, l_逆リード);
            }

            var l_リード長 = ReadLengthSniffer.Get_梯子上限のリード長(l_引数.A_ライブラリ群, out var l_リード長分布);
            l_引数.Set_ライブラリのリード長(l_引数.A_ライブラリ群.Select(x => ReadLengthSniffer.Get_代表リード長(x.A_順リード, x.A_逆リード) ?? l_リード長 ?? 0));
            if (l_リード長 is { } l_観測リード長)
            {
                Logger.V_出力(メッセージID.リード長の観測値, l_観測リード長);
            }

            if (l_リード長分布.Count > 1)
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] リード長の分布: {string.Join(C_項目区切り, l_リード長分布.OrderByDescending(x => x.Key).Select(x => $"{x.Key}bp x {x.Value:N0}"))}"));
            }

            KmerLengthSelector.V_解決_k長(l_引数, l_リード長);
            Logger.V_出力_そのまま(l_引数.ToString());
            Logger.V_出力_タイムスタンプ();
            var l_一時ディレクトリ = Path.Combine(Environment.CurrentDirectory, l_引数.A_一時ディレクトリ);
            var l_絶対作業パス = Path.GetFullPath(l_一時ディレクトリ).TrimEnd(Path.DirectorySeparatorChar) + Path.DirectorySeparatorChar;
            foreach (var l_入力 in l_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }))
            {
                if (!string.IsNullOrWhiteSpace(l_入力) && Path.GetFullPath(l_入力).StartsWith(l_絶対作業パス, StringComparison.OrdinalIgnoreCase))
                {
                    throw new ArgumentException(C_入力配置の制約メッセージ);
                }
            }

            if (Path.Exists(l_一時ディレクトリ))
            {
                if (!l_引数.A_Is再開)
                {
                    Logger.V_出力(メッセージID.一時ディレクトリが既にある, l_引数.A_一時ディレクトリ);
                    Logger.V_出力(メッセージID.パスの確認);
                    throw new IOException(C_項目_Output_directory_already_y_or_specify__rs);
                }

                Logger.V_出力(メッセージID.再開_中間ファイルを再利用, l_引数.A_一時ディレクトリ);
            }

            _ = Directory.CreateDirectory(l_一時ディレクトリ);
            Logger.V_開始_ファイル出力(l_一時ディレクトリ);
            ReadPreparationPipeline.V_間引き(l_引数, l_一時ディレクトリ);
            var l_原入力 = l_引数.Get_複製();
            if (l_引数.A_最終段の入力元 is { } l_入力元)
            {
                FinalAssemblyPipeline.V_実行(FinalInputStore.Get_読込(l_入力元, l_引数, l_原入力), l_原入力, l_一時ディレクトリ, l_リード長);
                V_終える(l_引数, l_一時ディレクトリ);
                return;
            }

            ReadPreparationPipeline.V_実行(l_引数, l_一時ディレクトリ);
            if (l_引数.A_Is準備のみ)
            {
                Logger.V_出力(メッセージID.準備のみ_完了, l_引数.A_一時ディレクトリ);
                Logger.V_出力_タイムスタンプ();
                return;
            }

            var l_処理済み設定 = l_引数.Get_複製();
            アセンブリ実行結果 l_結果;
            if (l_引数.A_Isマルチk || l_引数.A_k長一覧.Count > 1)
            {
                l_結果 = MultiKAssembler.Get_実行結果(l_引数, l_一時ディレクトリ, l_リード長, l_原入力) ?? throw new InvalidOperationException(C_項目_Assembly_could_not_produce_a_result);
            }
            else
            {
                var l_単一結果 = AssemblyPipeline.Get_実行結果(l_引数, l_引数.A_k長, l_一時ディレクトリ, l_リード長, p_原入力: l_原入力) ?? throw new InvalidOperationException(C_項目_Assembly_could_not_produce_a_result);
                l_単一結果 = CircleReconciler.Get_環をそろえた結果([l_単一結果], l_一時ディレクトリ, () => RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(l_原入力)), l_リード長 ?? 0, FastqReader.Get_全ペア塩基列(l_原入力.A_ライブラリ群))[0];
                RepeatRMerVerifier.V_解放_共有索引();
                l_結果 = MultiKAssembler.Get_固定アンカー評価を付与(l_単一結果, l_引数, l_一時ディレクトリ, l_リード長);
            }

            if (l_引数.A_最終段の入力の書き出し先 is { } l_書き出し先)
            {
                FinalInputStore.V_書き出し(l_書き出し先, l_結果, l_引数, l_原入力);
            }

            FinalAssemblyPipeline.V_実行(l_結果, l_原入力, l_一時ディレクトリ, l_リード長, l_処理済み設定);
            V_終える(l_引数, l_一時ディレクトリ);
        }

        /// <summary>
        /// 求められていれば中間ファイルを消し、終わりの時刻を出す
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">出力先</param>
        private static void V_終える(Parameters p_引数, string p_一時ディレクトリ)
        {
            if (p_引数.A_Is一時ディレクトリ削除)
            {
                AssemblyWorkspace.V_削除_中間ファイル(p_一時ディレクトリ);
            }

            Logger.V_出力(メッセージID.開発中);
            Logger.V_出力_タイムスタンプ();
        }

        #endregion
    }
}
