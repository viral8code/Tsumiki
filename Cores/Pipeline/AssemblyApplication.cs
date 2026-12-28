using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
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
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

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
                return Is成功_実行(p_引数列) ? 0 : 1;
            }
            catch (Exception l_例外)
            {
                V_出力_停止(l_例外);
                return 1;
            }
            finally
            {
                PlacedReadStore.V_消去();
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
        /// 止まった理由を出す、並列処理が束ねた例外は中の最初の 1 つで見る
        /// </summary>
        /// <param name="p_例外">止まった元の例外</param>
        private static void V_出力_停止(Exception p_例外)
        {
            var l_元 = p_例外 is AggregateException l_束 ? l_束.Flatten().InnerExceptions[0] : p_例外;
            var l_Is想定内 = l_元 is ArgumentException or IOException or InvalidDataException or UnauthorizedAccessException;
            Logger.V_出力_停止(Messages.Get_文言(l_Is想定内 ? メッセージID.停止_見出し : メッセージID.停止_想定外, l_元.Message), p_例外, l_Is想定内);
            if (Isメモリ不足(p_例外) && ConfigurationManager.A_実行時引数.A_メモリ上限 is { } l_上限)
            {
                Logger.V_出力_標準エラー(メッセージID.メモリ上限で足りなかった, l_上限);
            }
        }

        /// <summary>
        /// 引数を読む、読めなければ理由と使い方の見方を出す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>実行時引数、読めなければ null</returns>
        private static Parameters? Get_引数(string[] p_引数列)
        {
            Messages.A_言語 = ArgumentsReader.Get_先読みの言語(p_引数列) ?? 言語.日本語;
            try
            {
                return ArgumentsReader.Get_実行時引数(p_引数列);
            }
            catch (Exception l_例外) when (l_例外 is ArgumentException or IOException or InvalidDataException or UnauthorizedAccessException)
            {
                Logger.V_出力_停止(Messages.Get_文言(メッセージID.停止_見出し, l_例外.Message), l_例外, p_Is想定内: true);
                Logger.V_出力_標準エラー(メッセージID.停止_使い方, $"{HelpText.Get_実行ファイル名()} {Consts.引数キー.ヘルプ}");
                return null;
            }
        }

        /// <summary>
        /// 引数を解釈してアセンブリを最後まで走らせる
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>最後まで走れば true、引数を読めなければ false</returns>
        private static bool Is成功_実行(string[] p_引数列)
        {
            Console.OutputEncoding = Encoding.UTF8;
            if (p_引数列.Length == 0)
            {
                Console.WriteLine(HelpText.Get_概要と例());
                return true;
            }

            if (Get_引数(p_引数列) is not { } l_引数)
            {
                return false;
            }

            ConfigurationManager.A_実行時引数 = l_引数;
            Messages.A_言語 = l_引数.A_言語;
            Logger.A_水準 = l_引数.A_ログ水準;
            中間データ置き場.A_Is有効 = l_引数.A_Isオンメモリ;
            塩基列控え.A_置き場所 = Path.Combine(l_引数.A_一時ディレクトリ, C_塩基列控えの置き場所名);
            RepeatRMerVerifier.A_Is索引使用 = true;
            if (l_引数.A_Isバージョンモード)
            {
                Console.WriteLine(HelpText.Get_概要());
                return true;
            }

            if (l_引数.A_Isヘルプモード)
            {
                Console.WriteLine(HelpText.Get_ヘルプ());
                return true;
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

            InputReadChecker.V_確かめる(l_引数.A_ライブラリ群);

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
            Logger.V_出力_そのまま($"[Info] Tsumiki {Util.Get_バージョン表示()}");
            Logger.V_出力_そのまま(l_引数.ToString());
            Logger.V_出力_タイムスタンプ();
            var l_一時ディレクトリ = Path.Combine(Environment.CurrentDirectory, l_引数.A_一時ディレクトリ);
            var l_絶対作業パス = Path.GetFullPath(l_一時ディレクトリ).TrimEnd(Path.DirectorySeparatorChar) + Path.DirectorySeparatorChar;
            foreach (var l_入力 in l_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }))
            {
                if (!string.IsNullOrWhiteSpace(l_入力) && Path.GetFullPath(l_入力).StartsWith(l_絶対作業パス, StringComparison.OrdinalIgnoreCase))
                {
                    throw new ArgumentException(Messages.Get_文言(メッセージID.入力が出力先の中, l_入力));
                }
            }

            if (Path.Exists(l_一時ディレクトリ))
            {
                if (!l_引数.A_Is再開)
                {
                    throw new IOException(Messages.Get_文言(メッセージID.一時ディレクトリが既にある, l_引数.A_一時ディレクトリ, Consts.引数キー.一時ディレクトリ, Consts.引数キー.再開));
                }

                Logger.V_出力(メッセージID.再開_中間ファイルを再利用, l_引数.A_一時ディレクトリ);
            }

            _ = Directory.CreateDirectory(l_一時ディレクトリ);
            Logger.V_開始_ファイル出力(l_一時ディレクトリ);
            ReadPreparationPipeline.V_間引き(l_引数, l_一時ディレクトリ);
            var l_原入力 = l_引数.Get_複製();
            if (l_引数.A_最終段の入力元 is { } l_入力元)
            {
                var l_最終段の配列数 = FinalAssemblyPipeline.V_実行(FinalInputStore.Get_読込(l_入力元, l_引数, l_原入力), l_原入力, l_一時ディレクトリ, l_リード長);
                V_終える(l_引数, l_一時ディレクトリ, l_最終段の配列数);
                return true;
            }

            ReadPreparationPipeline.V_実行(l_引数, l_一時ディレクトリ);
            if (l_引数.A_Is準備のみ)
            {
                Logger.V_出力(メッセージID.準備のみ_完了, l_引数.A_一時ディレクトリ);
                Logger.V_出力_タイムスタンプ();
                return true;
            }

            var l_処理済み設定 = l_引数.Get_複製();
            var l_結果 = MultiKAssembler.Get_実行結果(l_引数, l_一時ディレクトリ, l_リード長, l_原入力) ?? throw Get_配列なしの例外();

            if (l_引数.A_最終段の入力の書き出し先 is { } l_書き出し先)
            {
                FinalInputStore.V_書き出し(l_書き出し先, l_結果, l_引数, l_原入力);
            }

            var l_配列数 = FinalAssemblyPipeline.V_実行(l_結果, l_原入力, l_一時ディレクトリ, l_リード長, l_処理済み設定);
            V_終える(l_引数, l_一時ディレクトリ, l_配列数);
            return true;
        }

        /// <summary>
        /// 配列を 1 本も組めなかったときに投げる例外
        /// </summary>
        /// <returns>例外</returns>
        private static InvalidDataException Get_配列なしの例外()
        {
            return new InvalidDataException(Messages.Get_文言(メッセージID.アセンブリ不能, Consts.引数キー.リード1のパス, Consts.引数キー.リード2のパス));
        }

        /// <summary>
        /// 求められていれば中間ファイルを消し、終わりの時刻を出す、配列が 1 本も無ければ止める
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">出力先</param>
        /// <param name="p_配列数">最終の配列の本数</param>
        private static void V_終える(Parameters p_引数, string p_一時ディレクトリ, int p_配列数)
        {
            if (p_引数.A_Is一時ディレクトリ削除)
            {
                AssemblyWorkspace.V_削除_中間ファイル(p_一時ディレクトリ);
            }

            Logger.V_出力_タイムスタンプ();
            if (p_配列数 == 0)
            {
                throw Get_配列なしの例外();
            }
        }

        #endregion
    }
}
