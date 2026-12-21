using System.Collections.Concurrent;
using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.IO;
using Tsumiki.Models.Correction;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// k-mer スペクトラムに基づく、Quake/BayesHammer 類似の簡易リードエラー訂正
    /// </summary>
    internal static class ErrorCorrector
    {
        #region 定数

        /// <summary>
        /// 項目 error correction
        /// </summary>
        private const string C_項目_error_correction = "error-correction";

        /// <summary>
        /// 位置ごとの作業域をスタックに置くリード長の上限
        /// </summary>
        private const int C_スタックに置く長さ = 1_024;

        /// <summary>
        /// 1 バッチあたりのリード数
        /// </summary>
        internal const int C_訂正バッチサイズ = 20_000;

        /// <summary>
        /// 改善数の控えが確かな値であることを表す種類
        /// </summary>
        private const byte C_控え_確か = 1;

        /// <summary>
        /// 改善数の控えが上界 (それ以下と分かっているだけ) であることを表す種類
        /// </summary>
        private const byte C_控え_上界 = 2;

        /// <summary>
        /// 読み込み・訂正・書き出しの間に溜めておくバッチ数
        /// </summary>
        private const int C_先読みするバッチ数 = 2;

        /// <summary>
        /// 短い並びの表の、並びの長さ
        /// </summary>
        private const int C_部分長 = 部分kmerの表.C_部分長;

        /// <summary>
        /// 1 リードで置き換える塩基の数の上限
        /// </summary>
        private const int C_最大反復数 = 10;

        #endregion

        #region 内部変数

        /// <summary>
        /// スレッドごとの訂正の作業域
        /// </summary>
        [ThreadStatic]
        private static 訂正作業域? _作業域;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードファイルを読み込んでエラー訂正を行い、結果を出力先へ書き出す
        /// </summary>
        /// <param name="p_順リードのパス"></param>
        /// <param name="p_逆リードのパス"></param>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_出力先1"></param>
        /// <param name="p_出力先2"></param>
        /// <param name="p_Phredオフセット"></param>
        /// <returns>訂正の前後で数えた誤りの無い区間、カバレッジを見積もれなければ null</returns>
        public static 無誤り区間の度数? V_訂正_リードファイル(string p_順リードのパス, string? p_逆リードのパス, string p_一時ディレクトリ, string p_出力先1, string? p_出力先2, int p_Phredオフセット)
        {
            return V_訂正_ライブラリ群([(p_順リードのパス, p_逆リードのパス, p_Phredオフセット, p_出力先1, p_出力先2)], p_一時ディレクトリ);
        }

        /// <summary>
        /// 全部のライブラリのリードで 1 つの k-mer スペクトルを作り、ライブラリごとにエラー訂正を行って書き出す<br/>
        /// 浅くてカットオフが決まらなければ、リードを変えずに書き出す (既定のカットオフで訂正すると k-mer の分布が変わり、後の組み立てで決まるカットオフが上がりすぎる)
        /// </summary>
        /// <param name="p_ライブラリ群">ライブラリごとの順リード・逆リード (無ければ null)・Phred オフセット・順リードの書き出し先・逆リードの書き出し先</param>
        /// <param name="p_一時ディレクトリ"></param>
        /// <returns>全部のリードで数えた、訂正の前後の誤りの無い区間、カバレッジを見積もれなければ null</returns>
        public static 無誤り区間の度数? V_訂正_ライブラリ群(IReadOnlyList<(string A_順リード, string? A_逆リード, int A_Phredオフセット, string A_出力先1, string? A_出力先2)> p_ライブラリ群, string p_一時ディレクトリ)
        {
            using var l_計測 = new StageTimer(C_項目_error_correction);
            var l_設定 = ConfigurationManager.A_実行時引数;
            var l_k長 = l_設定.A_エラー訂正k長;
            var l_度数 = l_k長 <= 64 ? new 無誤り区間の度数(l_k長) : null;
            var l_訂正用一時ディレクトリ = Path.Combine(p_一時ディレクトリ, AssemblyWorkspace.C_エラー訂正ディレクトリ名);
            _ = Directory.CreateDirectory(l_訂正用一時ディレクトリ);
            Logger.V_出力(メッセージID.エラー訂正_スペクトル構築);
            List<(string A_パス, int A_Phredオフセット)> l_ファイル群 = [];
            foreach (var l_ライブラリ in p_ライブラリ群)
            {
                l_ファイル群.Add((l_ライブラリ.A_順リード, l_ライブラリ.A_Phredオフセット));
                if (l_ライブラリ.A_逆リード is { } l_逆リード)
                {
                    l_ファイル群.Add((l_逆リード, l_ライブラリ.A_Phredオフセット));
                }
            }

            using (var l_kmerインデックス = KmerCounting.Get_カットオフを決めた索引(l_訂正用一時ディレクトリ, l_k長, l_ファイル群, l_設定))
            {
                var l_Is決まらない = KmerCutoffSelector.Is決まらない(l_設定, l_kmerインデックス);
                l_kmerインデックス.V_適用_カットオフ(l_設定.A_kmerカットオフ);
                l_度数?.A_単一コピー平均 = ConfigurationManager.A_スペクトルモデル?.A_単一コピー平均 ?? 0D;
                var l_部分表 = !l_Is決まらない && Is部分表を使う(l_k長) ? 部分kmerの表.Get_作成(l_kmerインデックス.Get_信頼パック値一覧(), l_k長, l_設定.A_スレッド数) : null;
                var l_最大反復数 = l_Is決まらない ? 0 : C_最大反復数;
                Logger.V_出力(l_Is決まらない ? メッセージID.エラー訂正_カットオフ不明 : メッセージID.エラー訂正_訂正開始);
                foreach (var l_ライブラリ in p_ライブラリ群)
                {
                    var l_統計1 = Get_訂正統計_ファイル(l_ライブラリ.A_順リード, l_ライブラリ.A_出力先1, l_kmerインデックス, l_k長, l_最大反復数, l_度数, l_部分表);
                    Logger.V_出力(メッセージID.エラー訂正_ファイル別統計, Path.GetFileName(l_ライブラリ.A_順リード), l_統計1.A_訂正されたリード数, l_統計1.A_総リード数, l_統計1.A_総訂正塩基数);
                    if (l_ライブラリ.A_逆リード is { } l_逆リード && l_ライブラリ.A_出力先2 is { } l_出力先2)
                    {
                        var l_統計2 = Get_訂正統計_ファイル(l_逆リード, l_出力先2, l_kmerインデックス, l_k長, l_最大反復数, l_度数, l_部分表);
                        Logger.V_出力(メッセージID.エラー訂正_ファイル別統計, Path.GetFileName(l_逆リード), l_統計2.A_訂正されたリード数, l_統計2.A_総リード数, l_統計2.A_総訂正塩基数);
                    }
                }
            }

            Directory.Delete(l_訂正用一時ディレクトリ, recursive: true);
            return l_度数 is { A_単一コピー平均: > 0D } ? l_度数 : null;
        }

        /// <summary>
        /// 1 リード (塩基 ID 空間のバイト列、曖昧塩基は <see cref="Consts.無効な塩基"/>) を貪欲法で訂正する
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_最大反復数"></param>
        /// <param name="p_度数">訂正の前後の誤りの無い区間を数える先、数えなければ null</param>
        /// <param name="p_部分表">信頼できる k-mer の短い並びの表、使わなければ null (使っても訂正は同じ)</param>
        /// <returns></returns>
        public static 訂正結果 Get_訂正結果(ReadOnlySpan<byte> p_リード, TrustedKmerIndex p_kmerインデックス, int p_k長, int p_最大反復数 = C_最大反復数, 無誤り区間の度数? p_度数 = null, 部分kmerの表? p_部分表 = null)
        {
            return p_リード.Length < p_k長 ? new 訂正結果(p_リード.ToArray(), 0) : p_k長 <= 64 ? Get_訂正結果_パック(p_リード.ToArray(), p_kmerインデックス, p_k長, p_最大反復数, p_度数, Is部分表を使う(p_k長) ? p_部分表 : null) : Get_訂正結果_逐次(p_リード.ToArray(), p_kmerインデックス, p_k長, p_最大反復数);
        }

        /// <summary>
        /// この k 長で短い並びの表を使うか
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns>使うなら true</returns>
        public static bool Is部分表を使う(int p_k長)
        {
            return p_k長 is > 部分kmerの表.C_部分長 and <= 64;
        }

        /// <summary>
        /// k が 64 を超える場合の経路
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_最大反復数"></param>
        /// <returns></returns>
        public static 訂正結果 Get_訂正結果_逐次(byte[] p_塩基列, TrustedKmerIndex p_kmerインデックス, int p_k長, int p_最大反復数)
        {
            var l_塩基列 = p_塩基列;
            var l_窓数 = l_塩基列.Length - p_k長 + 1;
            var l_訂正数 = 0;
            for (var l_反復 = 0; l_反復 < p_最大反復数; l_反復++)
            {
                var l_信頼状況 = Get_窓別信頼状況(l_塩基列, p_k長, p_kmerインデックス);
                if (Array.TrueForAll(l_信頼状況, x => x))
                {
                    break;
                }

                var l_最良位置 = -1;
                byte l_最良塩基 = 0;
                var l_最良改善数 = 0;
                for (var l_位置 = 0; l_位置 < l_塩基列.Length; l_位置++)
                {
                    if (l_塩基列[l_位置] == Consts.無効な塩基)
                    {
                        continue;
                    }

                    var l_窓開始 = Math.Max(0, l_位置 - p_k長 + 1);
                    var l_窓終了 = Math.Min(l_窓数 - 1, l_位置);
                    var l_Has未信頼窓 = false;
                    for (var l_窓 = l_窓開始; l_窓 <= l_窓終了; l_窓++)
                    {
                        if (!l_信頼状況[l_窓])
                        {
                            l_Has未信頼窓 = true;
                            break;
                        }
                    }

                    if (!l_Has未信頼窓)
                    {
                        continue;
                    }

                    var l_現在の塩基 = l_塩基列[l_位置];
                    for (var l_候補 = Consts.塩基ID.A; l_候補 <= Consts.塩基ID.T; l_候補++)
                    {
                        if (l_候補 == l_現在の塩基)
                        {
                            continue;
                        }

                        var l_改善数 = Get_置換改善数(l_塩基列, l_位置, l_候補, l_窓開始, l_窓終了, p_k長, l_信頼状況, p_kmerインデックス);
                        if (l_改善数 > l_最良改善数)
                        {
                            l_最良改善数 = l_改善数;
                            l_最良位置 = l_位置;
                            l_最良塩基 = l_候補;
                        }
                    }
                }

                if (l_最良位置 < 0)
                {
                    break;
                }

                l_塩基列[l_最良位置] = l_最良塩基;
                l_訂正数++;
            }

            return new 訂正結果(l_塩基列, l_訂正数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 ファイルぶんのリードを訂正して書き出し、その集計を返す
        /// </summary>
        /// <param name="p_入力パス">訂正するリードのパス</param>
        /// <param name="p_出力パス">書き出し先</param>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_最大反復数">1 リードで置き換える塩基の数の上限、0 ならリードを変えない</param>
        /// <param name="p_度数">訂正の前後の誤りの無い区間を数える先、数えなければ null</param>
        /// <param name="p_部分表">信頼できる k-mer の短い並びの表、使わなければ null</param>
        /// <returns>訂正の集計</returns>
        private static ファイル訂正統計 Get_訂正統計_ファイル(string p_入力パス, string p_出力パス, TrustedKmerIndex p_kmerインデックス, int p_k長, int p_最大反復数, 無誤り区間の度数? p_度数, 部分kmerの表? p_部分表)
        {
            var l_総リード数 = 0;
            var l_訂正されたリード数 = 0;
            var l_総訂正塩基数 = 0;
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            using var l_中断 = new CancellationTokenSource();
            using var l_読込済み = new BlockingCollection<訂正バッチ>(C_先読みするバッチ数);
            using var l_訂正済み = new BlockingCollection<訂正バッチ>(C_先読みするバッチ数);
            var l_読み込み = Task.Run(() => V_読込_バッチ群(p_入力パス, l_読込済み, l_中断));
            var l_書き出し = Task.Run(() => V_書出_バッチ群(p_出力パス, l_訂正済み, l_中断));
            try
            {
                foreach (var l_バッチ in l_読込済み.GetConsumingEnumerable(l_中断.Token))
                {
                    l_総リード数 += l_バッチ.A_件数;
                    _ = Parallel.For(0, l_バッチ.A_件数, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, i =>
                    {
                        l_バッチ.A_結果群[i] = Get_訂正結果(l_バッチ.A_塩基列群[i], p_kmerインデックス, p_k長, p_最大反復数, p_度数, p_部分表);
                    });
                    for (var l_件数の番号 = 0; l_件数の番号 < l_バッチ.A_件数; l_件数の番号++)
                    {
                        if (l_バッチ.A_結果群[l_件数の番号].A_訂正数 > 0)
                        {
                            l_訂正されたリード数++;
                            l_総訂正塩基数 += l_バッチ.A_結果群[l_件数の番号].A_訂正数;
                        }
                    }

                    l_訂正済み.Add(l_バッチ, l_中断.Token);
                }
            }
            catch (OperationCanceledException) when (l_中断.IsCancellationRequested)
            {
            }
            catch
            {
                l_中断.Cancel();
                throw;
            }
            finally
            {
                l_訂正済み.CompleteAdding();
                Task.WhenAll(l_読み込み, l_書き出し).ContinueWith(static _ => { }, TaskScheduler.Default).Wait();
            }

            l_読み込み.GetAwaiter().GetResult();
            l_書き出し.GetAwaiter().GetResult();
            return new ファイル訂正統計(l_総リード数, l_訂正されたリード数, l_総訂正塩基数);
        }

        /// <summary>
        /// リードをバッチに詰めて順に渡す
        /// </summary>
        /// <param name="p_入力パス">訂正するリードのパス</param>
        /// <param name="p_渡し先">読み込んだバッチの渡し先</param>
        /// <param name="p_中断">どこかで失敗したときに止める合図</param>
        private static void V_読込_バッチ群(string p_入力パス, BlockingCollection<訂正バッチ> p_渡し先, CancellationTokenSource p_中断)
        {
            try
            {
                using var l_読み込み = new FastqReader(p_入力パス);
                while (l_読み込み.Has続き())
                {
                    var l_バッチ = new 訂正バッチ();
                    while (l_バッチ.A_件数 < C_訂正バッチサイズ && l_読み込み.Has続き())
                    {
                        var l_リード = l_読み込み.Get_次のリード_軽量();
                        l_バッチ.A_ID群[l_バッチ.A_件数] = l_リード.A_ID;
                        l_バッチ.A_クオリティ群[l_バッチ.A_件数] = l_リード.A_クオリティ;
                        l_バッチ.A_塩基列群[l_バッチ.A_件数] = l_リード.A_塩基列!;
                        l_バッチ.A_件数++;
                    }

                    p_渡し先.Add(l_バッチ, p_中断.Token);
                }
            }
            catch (OperationCanceledException) when (p_中断.IsCancellationRequested)
            {
            }
            catch
            {
                p_中断.Cancel();
                throw;
            }
            finally
            {
                p_渡し先.CompleteAdding();
            }
        }

        /// <summary>
        /// 訂正を終えたバッチを、受け取った順に書き出す
        /// </summary>
        /// <param name="p_出力パス">書き出し先</param>
        /// <param name="p_受け取り元">訂正を終えたバッチ</param>
        /// <param name="p_中断">どこかで失敗したときに止める合図</param>
        private static void V_書出_バッチ群(string p_出力パス, BlockingCollection<訂正バッチ> p_受け取り元, CancellationTokenSource p_中断)
        {
            try
            {
                using var l_書き込み = new FastqWriter(p_出力パス);
                foreach (var l_バッチ in p_受け取り元.GetConsumingEnumerable(p_中断.Token))
                {
                    for (var l_件数の番号 = 0; l_件数の番号 < l_バッチ.A_件数; l_件数の番号++)
                    {
                        l_書き込み.V_書き込み(l_バッチ.A_ID群[l_件数の番号], string.Create(l_バッチ.A_結果群[l_件数の番号].A_塩基列.Length, l_バッチ.A_結果群[l_件数の番号].A_塩基列, static (l_文字, l_塩基列) =>
                        {
                            for (var l_塩基列の位置 = 0; l_塩基列の位置 < l_塩基列.Length; l_塩基列の位置++)
                            {
                                l_文字[l_塩基列の位置] = Util.Get_塩基文字(l_塩基列[l_塩基列の位置]);
                            }
                        }), l_バッチ.A_クオリティ群[l_件数の番号]);
                    }
                }
            }
            catch (OperationCanceledException) when (p_中断.IsCancellationRequested)
            {
            }
            catch
            {
                p_中断.Cancel();
                throw;
            }
        }

        /// <summary>
        /// パック経路の訂正本体<br/>
        /// 1 回の置き換えで変わるのはその位置を含む窓だけなので、窓の状態はその範囲だけ引き直し、 位置と塩基ごとの改善数 (確かな値か、打ち切ったときの上界) を控えて、置き換えた位置から k 未満の位置の控えだけを捨てる (選ぶ置き換えは控えなしと同じ)
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_最大反復数"></param>
        /// <param name="p_度数">訂正の前後の誤りの無い区間を数える先、数えなければ null</param>
        /// <param name="p_部分表">信頼できる k-mer の短い並びの表、使わなければ null</param>
        /// <returns></returns>
        private static 訂正結果 Get_訂正結果_パック(byte[] p_塩基列, TrustedKmerIndex p_kmerインデックス, int p_k長, int p_最大反復数, 無誤り区間の度数? p_度数, 部分kmerの表? p_部分表)
        {
            var l_窓数 = p_塩基列.Length - p_k長 + 1;
            var l_作業域 = _作業域 ??= new 訂正作業域();
            l_作業域.V_確保(l_窓数, p_塩基列.Length);
            var l_パック = l_作業域.A_パック.AsSpan(0, l_窓数);
            var l_逆相補 = l_作業域.A_逆相補.AsSpan(0, l_窓数);
            var l_無効数 = l_作業域.A_無効数.AsSpan(0, l_窓数);
            var l_信頼状況 = l_作業域.A_信頼状況.AsSpan(0, l_窓数);
            var l_未信頼累積 = l_作業域.A_未信頼累積.AsSpan(0, l_窓数 + 1);
            var l_上限 = p_塩基列.Length <= C_スタックに置く長さ ? stackalloc int[p_塩基列.Length] : new int[p_塩基列.Length];
            var l_順番 = p_塩基列.Length <= C_スタックに置く長さ ? stackalloc int[p_塩基列.Length] : new int[p_塩基列.Length];
            var l_件数 = p_k長 < C_スタックに置く長さ ? stackalloc int[p_k長 + 2] : new int[p_k長 + 2];
            var l_控え = l_作業域.A_改善数の控え.AsSpan(0, 4 * p_塩基列.Length);
            var l_控えの種類 = l_作業域.A_控えの種類.AsSpan(0, 4 * p_塩基列.Length);
            var l_部分の欠け = l_作業域.A_部分の欠け.AsSpan(0, p_塩基列.Length);
            var l_窓の始め = l_作業域.A_窓の始め.AsSpan(0, p_塩基列.Length);
            var l_窓の終わり = l_作業域.A_窓の終わり.AsSpan(0, p_塩基列.Length);
            l_控えの種類.Clear();
            var l_訂正数 = 0;
            var l_直した位置 = -1;
            var l_Is状況が古い = false;
            for (var l_反復 = 0; l_反復 < p_最大反復数; l_反復++)
            {
                l_Is状況が古い = false;
                if (l_直した位置 < 0)
                {
                    V_計算_窓状態(p_塩基列, p_k長, p_kmerインデックス, l_パック, l_逆相補, l_無効数, l_信頼状況, 0, l_窓数 - 1);
                    p_度数?.V_追加(l_信頼状況, false);
                }
                else
                {
                    V_計算_窓状態(p_塩基列, p_k長, p_kmerインデックス, l_パック, l_逆相補, l_無効数, l_信頼状況, Math.Max(0, l_直した位置 - p_k長 + 1), Math.Min(l_窓数 - 1, l_直した位置));
                    var l_捨てる始め = Math.Max(0, l_直した位置 - p_k長 + 1);
                    var l_捨てる終わり = Math.Min(p_塩基列.Length - 1, l_直した位置 + p_k長 - 1);
                    l_控えの種類.Slice(4 * l_捨てる始め, 4 * (l_捨てる終わり - l_捨てる始め + 1)).Clear();
                }

                l_未信頼累積[0] = 0;
                for (var l_窓 = 0; l_窓 < l_窓数; l_窓++)
                {
                    l_未信頼累積[l_窓 + 1] = l_未信頼累積[l_窓] + (l_信頼状況[l_窓] ? 0 : 1);
                }

                if (l_未信頼累積[l_窓数] == 0)
                {
                    break;
                }

                if (p_部分表 is not null)
                {
                    V_計算_部分の欠け(p_塩基列, p_部分表, l_部分の欠け, l_直した位置 < 0 ? 0 : Math.Max(0, l_直した位置 - 部分kmerの表.C_部分長 + 1), l_直した位置 < 0 ? p_塩基列.Length - 部分kmerの表.C_部分長 : Math.Min(p_塩基列.Length - 部分kmerの表.C_部分長, l_直した位置));
                }

                V_計算_窓の範囲(p_塩基列.Length, p_k長, l_窓数, p_部分表 is not null ? l_部分の欠け : [], l_窓の始め, l_窓の終わり);
                var l_候補数 = Get_上限の大きい順(p_塩基列, p_k長, l_未信頼累積, l_窓の始め, l_窓の終わり, l_上限, l_件数, l_順番);
                var l_最良位置 = -1;
                byte l_最良塩基 = 0;
                var l_最良改善数 = 0;
                for (var l_インデックス = 0; l_インデックス < l_候補数; l_インデックス++)
                {
                    var l_位置 = l_順番[l_インデックス];
                    if (l_上限[l_位置] < l_最良改善数)
                    {
                        break;
                    }

                    if (l_上限[l_位置] == l_最良改善数 && l_位置 > l_最良位置)
                    {
                        continue;
                    }

                    var l_窓開始 = l_窓の始め[l_位置];
                    var l_窓終了 = l_窓の終わり[l_位置];
                    var l_現在の塩基 = p_塩基列[l_位置];
                    for (var l_候補 = Consts.塩基ID.A; l_候補 <= Consts.塩基ID.T; l_候補++)
                    {
                        if (l_候補 == l_現在の塩基)
                        {
                            continue;
                        }

                        var l_閾値 = l_最良位置 >= 0 && l_位置 < l_最良位置 ? l_最良改善数 - 1 : l_最良改善数;
                        var l_番号 = (4 * l_位置) + (l_候補 - Consts.塩基ID.A);
                        int l_改善数;
                        if (l_控えの種類[l_番号] == C_控え_確か)
                        {
                            l_改善数 = l_控え[l_番号];
                        }
                        else if (l_控えの種類[l_番号] == C_控え_上界 && l_控え[l_番号] <= l_閾値)
                        {
                            continue;
                        }
                        else
                        {
                            l_改善数 = Get_置換改善数_パック(l_位置, l_候補, l_窓開始, l_窓終了, p_k長, p_kmerインデックス, l_パック, l_逆相補, l_無効数, l_信頼状況, l_未信頼累積, l_閾値, out var l_Is打ち切り);
                            l_控え[l_番号] = l_Is打ち切り ? l_閾値 : l_改善数;
                            l_控えの種類[l_番号] = l_Is打ち切り ? C_控え_上界 : C_控え_確か;
                        }

                        if (l_改善数 > l_閾値)
                        {
                            l_最良改善数 = l_改善数;
                            l_最良位置 = l_位置;
                            l_最良塩基 = l_候補;
                        }
                    }
                }

                if (l_最良位置 < 0)
                {
                    break;
                }

                p_塩基列[l_最良位置] = l_最良塩基;
                l_直した位置 = l_最良位置;
                l_訂正数++;
                l_Is状況が古い = true;
            }

            if (p_度数 is not null)
            {
                if (l_Is状況が古い)
                {
                    V_計算_窓状態(p_塩基列, p_k長, p_kmerインデックス, l_パック, l_逆相補, l_無効数, l_信頼状況, Math.Max(0, l_直した位置 - p_k長 + 1), Math.Min(l_窓数 - 1, l_直した位置));
                }

                p_度数.V_追加(l_信頼状況, true);
            }

            return new 訂正結果(p_塩基列, l_訂正数);
        }

        /// <summary>
        /// 置き換えで直りうる窓の数の上限が大きい順 (同じなら位置の順) に、試す位置を並べる
        /// </summary>
        /// <param name="p_塩基列">リードの塩基 ID 列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_未信頼累積">未信頼の窓の数の累積</param>
        /// <param name="p_窓の始め">位置ごとの、置き換えで信頼になりうる窓の最初</param>
        /// <param name="p_窓の終わり">位置ごとの、置き換えで信頼になりうる窓の最後</param>
        /// <param name="p_上限">位置ごとの上限を書き込む先</param>
        /// <param name="p_件数">上限ごとの件数を数える作業域 (k+2 個)</param>
        /// <param name="p_順番">並べた位置を書き込む先</param>
        /// <returns>試す位置の数</returns>
        private static int Get_上限の大きい順(byte[] p_塩基列, int p_k長, ReadOnlySpan<int> p_未信頼累積, ReadOnlySpan<int> p_窓の始め, ReadOnlySpan<int> p_窓の終わり, Span<int> p_上限, Span<int> p_件数, Span<int> p_順番)
        {
            p_件数.Clear();
            for (var l_位置 = 0; l_位置 < p_塩基列.Length; l_位置++)
            {
                var l_窓開始 = p_窓の始め[l_位置];
                var l_窓終了 = p_窓の終わり[l_位置];
                var l_上限 = p_塩基列[l_位置] == Consts.無効な塩基 || l_窓開始 > l_窓終了 ? 0 : p_未信頼累積[l_窓終了 + 1] - p_未信頼累積[l_窓開始];
                p_上限[l_位置] = l_上限;
                p_件数[l_上限]++;
            }

            var l_書く位置 = 0;
            for (var l_上限 = p_k長; l_上限 >= 1; l_上限--)
            {
                var l_次 = l_書く位置 + p_件数[l_上限];
                p_件数[l_上限] = l_書く位置;
                l_書く位置 = l_次;
            }

            for (var l_位置 = 0; l_位置 < p_塩基列.Length; l_位置++)
            {
                var l_上限 = p_上限[l_位置];
                if (l_上限 > 0)
                {
                    p_順番[p_件数[l_上限]++] = l_位置;
                }
            }

            return l_書く位置;
        }

        /// <summary>
        /// 位置ごとに、置き換えで信頼になりうる窓の範囲を求める (置き換えない側に欠けた並びをまるごと含む窓は、置き換えても信頼にならないので外す)
        /// </summary>
        /// <param name="p_塩基数">リードの塩基数</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_窓数">窓の数</param>
        /// <param name="p_部分の欠け">短い並びの始まりごとの欠け、表を使わなければ空</param>
        /// <param name="p_窓の始め">位置ごとの窓の最初を書き込む先</param>
        /// <param name="p_窓の終わり">位置ごとの窓の最後を書き込む先</param>
        private static void V_計算_窓の範囲(int p_塩基数, int p_k長, int p_窓数, ReadOnlySpan<bool> p_部分の欠け, Span<int> p_窓の始め, Span<int> p_窓の終わり)
        {
            var l_Is表あり = !p_部分の欠け.IsEmpty;
            var l_並びの最後の始まり = p_塩基数 - C_部分長;
            var l_左の欠け = -1;
            for (var l_位置 = 0; l_位置 < p_塩基数; l_位置++)
            {
                var l_左の並び = l_位置 - C_部分長;
                if (l_Is表あり && l_左の並び >= 0 && p_部分の欠け[l_左の並び])
                {
                    l_左の欠け = l_左の並び;
                }

                p_窓の始め[l_位置] = Math.Max(Math.Max(0, l_位置 - p_k長 + 1), l_左の欠け + 1);
            }

            var l_右の欠け = int.MaxValue;
            for (var l_位置 = p_塩基数 - 1; l_位置 >= 0; l_位置--)
            {
                var l_右の並び = l_位置 + 1;
                if (l_Is表あり && l_右の並び <= l_並びの最後の始まり && p_部分の欠け[l_右の並び])
                {
                    l_右の欠け = l_右の並び;
                }

                var l_窓終了 = Math.Min(p_窓数 - 1, l_位置);
                p_窓の終わり[l_位置] = l_右の欠け == int.MaxValue ? l_窓終了 : Math.Min(l_窓終了, l_右の欠け + C_部分長 - 1 - p_k長);
            }
        }

        /// <summary>
        /// p_始め から p_終わり までを始まりとする短い並びが、表に無いか N を含むかを求める
        /// </summary>
        /// <param name="p_塩基列">リードの塩基 ID 列</param>
        /// <param name="p_部分表">信頼できる k-mer の短い並びの表</param>
        /// <param name="p_部分の欠け">始まりごとの欠けを書き込む先</param>
        /// <param name="p_始め">求める最初の始まり</param>
        /// <param name="p_終わり">求める最後の始まり</param>
        private static void V_計算_部分の欠け(byte[] p_塩基列, 部分kmerの表 p_部分表, Span<bool> p_部分の欠け, int p_始め, int p_終わり)
        {
            var l_並び = 0u;
            var l_最後のN = -1;
            for (var l_位置 = p_始め; l_位置 < p_終わり + C_部分長; l_位置++)
            {
                if (p_塩基列[l_位置] == Consts.無効な塩基)
                {
                    l_最後のN = l_位置;
                }

                l_並び = ((l_並び << 2) | (uint)Get_コドン(p_塩基列[l_位置])) & 部分kmerの表.C_マスク;
                var l_始まり = l_位置 - C_部分長 + 1;
                if (l_始まり >= p_始め)
                {
                    p_部分の欠け[l_始まり] = l_最後のN >= l_始まり || !p_部分表.Has並び(l_並び);
                }
            }
        }

        /// <summary>
        /// p_始め から p_終わり までの窓のパック値・逆相補・曖昧塩基の数・信頼状況を、隣の窓から転がして求める
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_パック"></param>
        /// <param name="p_逆相補"></param>
        /// <param name="p_無効数"></param>
        /// <param name="p_信頼状況"></param>
        /// <param name="p_始め">求める最初の窓</param>
        /// <param name="p_終わり">求める最後の窓</param>
        private static void V_計算_窓状態(byte[] p_塩基列, int p_k長, TrustedKmerIndex p_kmerインデックス, Span<UInt128> p_パック, Span<UInt128> p_逆相補, Span<int> p_無効数, Span<bool> p_信頼状況, int p_始め, int p_終わり)
        {
            var l_マスク = Get_マスク(p_k長);
            var l_最上位への移動 = 2 * (p_k長 - 1);
            UInt128 l_パック = 0;
            UInt128 l_逆相補 = 0;
            var l_無効数 = 0;
            for (var l_位置 = p_始め; l_位置 < p_始め + p_k長; l_位置++)
            {
                l_パック = ((l_パック << 2) | Get_コドン(p_塩基列[l_位置])) & l_マスク;
                l_逆相補 = (l_逆相補 >> 2) | (Get_相補コドン(p_塩基列[l_位置]) << l_最上位への移動);
                if (p_塩基列[l_位置] == Consts.無効な塩基)
                {
                    l_無効数++;
                }
            }

            for (var l_窓 = p_始め; l_窓 <= p_終わり; l_窓++)
            {
                if (l_窓 > p_始め)
                {
                    var l_出る塩基 = p_塩基列[l_窓 - 1];
                    var l_入る塩基 = p_塩基列[l_窓 + p_k長 - 1];
                    l_パック = ((l_パック << 2) | Get_コドン(l_入る塩基)) & l_マスク;
                    l_逆相補 = (l_逆相補 >> 2) | (Get_相補コドン(l_入る塩基) << l_最上位への移動);
                    if (l_出る塩基 == Consts.無効な塩基)
                    {
                        l_無効数--;
                    }

                    if (l_入る塩基 == Consts.無効な塩基)
                    {
                        l_無効数++;
                    }
                }

                p_パック[l_窓] = l_パック;
                p_逆相補[l_窓] = l_逆相補;
                p_無効数[l_窓] = l_無効数;
                p_信頼状況[l_窓] = l_無効数 == 0 && Haskmer(p_kmerインデックス, p_k長, l_パック, l_逆相補);
            }
        }

        /// <summary>
        /// p_位置 を p_候補 に置換したときの、信頼できる窓の純増数
        /// </summary>
        /// <param name="p_位置"></param>
        /// <param name="p_候補"></param>
        /// <param name="p_窓開始"></param>
        /// <param name="p_窓終了"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_パック"></param>
        /// <param name="p_逆相補"></param>
        /// <param name="p_無効数"></param>
        /// <param name="p_信頼状況"></param>
        /// <param name="p_未信頼累積"></param>
        /// <param name="p_最良改善数"></param>
        /// <param name="p_Is打ち切り">p_最良改善数 を超えないと分かって途中で止めたか (止めたときの戻り値は確かな値ではない)</param>
        /// <returns></returns>
        private static int Get_置換改善数_パック(int p_位置, byte p_候補, int p_窓開始, int p_窓終了, int p_k長, TrustedKmerIndex p_kmerインデックス, ReadOnlySpan<UInt128> p_パック, ReadOnlySpan<UInt128> p_逆相補, ReadOnlySpan<int> p_無効数, ReadOnlySpan<bool> p_信頼状況, ReadOnlySpan<int> p_未信頼累積, int p_最良改善数, out bool p_Is打ち切り)
        {
            var l_コドン = Get_コドン(p_候補);
            var l_相補コドン = Get_相補コドン(p_候補);
            var l_改善数 = 0;
            p_Is打ち切り = false;
            for (var l_窓 = p_窓開始; l_窓 <= p_窓終了; l_窓++)
            {
                var l_残りの上界 = p_未信頼累積[p_窓終了 + 1] - p_未信頼累積[l_窓];
                if (l_改善数 + l_残りの上界 <= p_最良改善数)
                {
                    p_Is打ち切り = true;
                    return l_改善数;
                }

                bool l_Is信頼可能;
                if (p_無効数[l_窓] > 0)
                {
                    l_Is信頼可能 = false;
                }
                else
                {
                    var l_窓内の位置 = p_位置 - l_窓;
                    var l_移動 = 2 * (p_k長 - 1 - l_窓内の位置);
                    var l_逆相補の移動 = 2 * l_窓内の位置;
                    var l_パック = (p_パック[l_窓] & ~((UInt128)3 << l_移動)) | (l_コドン << l_移動);
                    var l_逆相補 = (p_逆相補[l_窓] & ~((UInt128)3 << l_逆相補の移動)) | (l_相補コドン << l_逆相補の移動);
                    l_Is信頼可能 = Haskmer(p_kmerインデックス, p_k長, l_パック, l_逆相補);
                }

                if (l_Is信頼可能 && !p_信頼状況[l_窓])
                {
                    l_改善数++;
                }
                else if (!l_Is信頼可能 && p_信頼状況[l_窓])
                {
                    l_改善数--;
                }
            }

            return l_改善数;
        }

        /// <summary>
        /// パック済みの順鎖・逆鎖から、信頼できる k-mer 集合に含まれるかを引く
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_パック"></param>
        /// <param name="p_逆相補"></param>
        /// <returns></returns>
        private static bool Haskmer(TrustedKmerIndex p_kmerインデックス, int p_k長, UInt128 p_パック, UInt128 p_逆相補)
        {
            var l_正規形 = p_パック < p_逆相補 ? p_パック : p_逆相補;
            return p_k長 <= 32 ? p_kmerインデックス.Haskmer_小((ulong)l_正規形) : p_kmerインデックス.Haskmer_中(l_正規形);
        }

        /// <summary>
        /// k 塩基ぶんだけを残すマスクを返す
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns>マスク</returns>
        private static UInt128 Get_マスク(int p_k長)
        {
            return p_k長 >= 64 ? UInt128.MaxValue : ((UInt128)1 << (2 * p_k長)) - 1;
        }

        /// <summary>
        /// 塩基 ID の 2 bit 表現
        /// </summary>
        /// <param name="p_塩基ID"></param>
        /// <returns></returns>
        private static UInt128 Get_コドン(byte p_塩基ID)
        {
            return p_塩基ID == Consts.無効な塩基 ? 0 : (UInt128)(p_塩基ID - 1);
        }

        /// <summary>
        /// 塩基 ID に対応する相補の 2 bit を返す
        /// </summary>
        /// <param name="p_塩基ID">塩基 ID</param>
        /// <returns>相補の 2 bit</returns>
        private static UInt128 Get_相補コドン(byte p_塩基ID)
        {
            return p_塩基ID == Consts.無効な塩基 ? 3 : (UInt128)(3 - (p_塩基ID - 1));
        }

        /// <summary>
        /// リード上の各窓が信頼できる k-mer かを返す
        /// </summary>
        /// <param name="p_塩基列">リードの塩基 ID 列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <returns>窓ごとに信頼できるか</returns>
        private static bool[] Get_窓別信頼状況(byte[] p_塩基列, int p_k長, TrustedKmerIndex p_kmerインデックス)
        {
            var l_窓数 = p_塩基列.Length - p_k長 + 1;
            var l_信頼状況 = new bool[l_窓数];
            for (var l_窓 = 0; l_窓 < l_窓数; l_窓++)
            {
                l_信頼状況[l_窓] = Is信頼窓(p_塩基列, l_窓, p_k長, p_kmerインデックス);
            }

            return l_信頼状況;
        }

        /// <summary>
        /// その窓の k-mer が信頼できる集合にあるか
        /// </summary>
        /// <param name="p_塩基列">リードの塩基 ID 列</param>
        /// <param name="p_窓開始">窓の開始位置</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <returns>信頼できれば true</returns>
        private static bool Is信頼窓(byte[] p_塩基列, int p_窓開始, int p_k長, TrustedKmerIndex p_kmerインデックス)
        {
            for (var l_位置 = p_窓開始; l_位置 < p_窓開始 + p_k長; l_位置++)
            {
                if (p_塩基列[l_位置] == Consts.無効な塩基)
                {
                    return false;
                }
            }

            return p_kmerインデックス.Haskmer(p_塩基列.AsSpan(p_窓開始, p_k長));
        }

        /// <summary>
        /// p_位置 を p_候補 に置換した場合の「信頼できる窓の純増数」を計算する (p_窓開始..p_窓終了 の範囲、すなわち その位置を含みうる窓のみが影響を受けるため、その範囲だけを再評価すれば十分)
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_候補"></param>
        /// <param name="p_窓開始"></param>
        /// <param name="p_窓終了"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_置換前の信頼状況"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <returns></returns>
        private static int Get_置換改善数(byte[] p_塩基列, int p_位置, byte p_候補, int p_窓開始, int p_窓終了, int p_k長, bool[] p_置換前の信頼状況, TrustedKmerIndex p_kmerインデックス)
        {
            var l_元の塩基 = p_塩基列[p_位置];
            p_塩基列[p_位置] = p_候補;
            var l_改善数 = 0;
            for (var l_窓 = p_窓開始; l_窓 <= p_窓終了; l_窓++)
            {
                var l_Is信頼可能 = Is信頼窓(p_塩基列, l_窓, p_k長, p_kmerインデックス);
                if (l_Is信頼可能 && !p_置換前の信頼状況[l_窓])
                {
                    l_改善数++;
                }
                else if (!l_Is信頼可能 && p_置換前の信頼状況[l_窓])
                {
                    l_改善数--;
                }
            }

            p_塩基列[p_位置] = l_元の塩基;
            return l_改善数;
        }

        #endregion
    }
}
