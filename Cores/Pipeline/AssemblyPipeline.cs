using System.Runtime.CompilerServices;
using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Pipeline
{
    /// <summary>
    /// 指定した k 長で、k-mer カウントから scaffold までを一通り実行する
    /// </summary>
    internal static class AssemblyPipeline
    {
        #region 定数

        /// <summary>
        /// 項目 unitigs
        /// </summary>
        private const string C_項目_unitigs = "unitigs";

        /// <summary>
        /// 項目 contigs
        /// </summary>
        private const string C_項目_contigs = "contigs";

        /// <summary>
        /// 項目 scaffolds
        /// </summary>
        private const string C_項目_scaffolds = "scaffolds";

        /// <summary>
        /// 項目 scaffolds  gaps filled
        /// </summary>
        private const string C_項目_scaffolds__gaps_filled = "scaffolds (gaps filled)";

        /// <summary>
        /// 項目 scaffolds  local assembly
        /// </summary>
        private const string C_項目_scaffolds__local_assembly = "scaffolds (local assembly)";

        /// <summary>
        /// r-mer 長を k より長くする量
        /// </summary>
        private const int C_rMer長のk超過分の既定値 = 10;

        /// <summary>
        /// r-mer 検証に必要な窓数
        /// </summary>
        private const int C_rMer検証に必要な窓数 = 20;

        /// <summary>
        /// unitig ファイル名
        /// </summary>
        private const string C_Unitigファイル名 = "unitigs.fasta";

        /// <summary>
        /// contig ファイル名
        /// </summary>
        internal const string C_Contigファイル名 = "contigs.fasta";

        /// <summary>
        /// 最終アセンブリファイル名
        /// </summary>
        private const string C_最終アセンブリファイル名 = "assembly.fasta";

        /// <summary>
        /// unitig 数の上限
        /// </summary>
        private const int C_Unitig数の上限 = 100_000;

        /// <summary>
        /// 合成リードの橋渡し長の上限を見積もる断片長の分位
        /// </summary>
        private const double C_橋渡しに使う断片長の分位 = 0.99D;

        /// <summary>
        /// 重なりを探すオフセットの下限を決める断片長の分位
        /// </summary>
        private const double C_重なりに使う断片長の分位 = 0.01D;

        /// <summary>
        /// 重なりで繋いだ断片を書き出すファイル名
        /// </summary>
        private const string C_合成リードファイル名 = "fragments.fq";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_k長 でアセンブリを実行し、生成物のパスを返す
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_次への引き継ぎ"></param>
        /// <param name="p_合成リードの控え">最初の k で作った合成リードを置く庫、空ならこの k で作って書く</param>
        /// <param name="p_原入力">反復検査に使う、間引いたあと・前処理と訂正の前の入力</param>
        /// <param name="p_引き継ぐ合成リード">p_引き継ぎ に続けてこの k へ引き継ぐ合成リード</param>
        /// <param name="p_k候補">試すすべての k、渡すと合成リードを後の k で新しい部分だけに切り詰める</param>
        /// <returns></returns>
        public static アセンブリ実行結果? Get_実行結果(Parameters p_引数, int p_k長, string p_一時ディレクトリ, int? p_リード長, IReadOnlyList<引き継ぎ配列>? p_引き継ぎ = null, List<引き継ぎ配列>? p_次への引き継ぎ = null, 合成リード庫? p_合成リードの控え = null, Parameters? p_原入力 = null, 合成リード庫? p_引き継ぐ合成リード = null, IReadOnlyList<int>? p_k候補 = null)
        {
            using var l_計測 = new StageTimer($"assembly k={p_k長}");
            if (p_引数.A_k長 != p_k長)
            {
                p_引数.Set_推定k長(p_k長);
            }

            var l_作業ディレクトリ = Path.Combine(p_一時ディレクトリ, $"k{p_k長}");
            _ = Directory.CreateDirectory(l_作業ディレクトリ);
            var l_断片パス = Path.Combine(p_一時ディレクトリ, C_合成リードファイル名);
            if (p_合成リードの控え is not { A_本数: > 0 })
            {
                foreach (var l_パス in Get_断片パス群(l_断片パス, p_引数.A_ライブラリ数).Where(中間データ置き場.Is存在))
                {
                    中間データ置き場.V_削除(l_パス);
                }
            }

            AmbiguityRecorder.V_開始(p_k長);
            var l_unitigパス = Path.Combine(l_作業ディレクトリ, C_Unitigファイル名);
            var l_contigパス = Path.Combine(l_作業ディレクトリ, C_Contigファイル名);
            var l_scaffoldパス = Path.Combine(l_作業ディレクトリ, Consts.Scaffoldファイル名);
            var l_GFAパス = Path.Combine(l_作業ディレクトリ, Consts.GFAファイル名);
            if (File.Exists(l_scaffoldパス))
            {
                File.Delete(l_scaffoldパス);
            }

            Logger.V_出力(メッセージID.kmerインデックス構築開始);
            using var l_kmerインデックス = KmerCounting.Get_カットオフを決めた索引_リードペア(l_作業ディレクトリ, p_k長, p_引数, p_Is進行状況出力: true);
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.kmerカットオフ適用);
            using (new StageTimer($"cutoff k={p_k長}"))
            {
                l_kmerインデックス.V_適用_カットオフ(p_引数.A_kmerカットオフ, LowCoverageBridger.C_控えの最小出現回数);
            }

            KmerHistogram.V_出力_スペクトル(l_kmerインデックス.A_出現回数ヒストグラム, p_k長, p_リード長);
            Logger.V_出力(メッセージID.救済kmerの開始);
            _ = MercyKmerRescuer.Get_救済数(p_引数, l_kmerインデックス, p_k長);
            var l_引き継ぎ総数 = (p_引き継ぎ?.Count ?? 0) + (p_引き継ぐ合成リード?.A_本数 ?? 0);
            if (l_引き継ぎ総数 > 0)
            {
                Logger.V_出力(メッセージID.引き継ぎの統合開始, l_引き継ぎ総数);
                var l_追加数 = KmerCarryOver.V_引き継ぎ((p_引き継ぎ ?? []).Concat(p_引き継ぐ合成リード?.Get_列() ?? []), l_引き継ぎ総数, l_kmerインデックス, p_k長, p_リード長);
                Logger.V_出力(メッセージID.引き継ぎで追加したkmer数, l_追加数);
            }

            Logger.V_出力(メッセージID.低カバレッジ架橋開始);
            var l_延長下限 = ConfigurationManager.A_スペクトルモデル is { } l_モデル && l_モデル.A_カットオフ < p_引数.A_kmerカットオフ ? l_モデル.A_カットオフ : 0UL;
            _ = LowCoverageBridger.Get_架橋kmer数(l_kmerインデックス, p_k長, p_リード長, l_延長下限);
            l_kmerインデックス.V_解放_控え();
            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.tip除去開始);
            List<byte[]> l_開始kmer;
            List<string> l_整理後のunitig群 = [];
            using (new StageTimer($"graph-simplify k={p_k長}"))
            {
                l_開始kmer = GraphSimplifier.V_除去_tip(l_kmerインデックス, p_k長, p_リード長, p_最後のunitig群: l_整理後のunitig群);
            }

            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.Unitig構築開始);
            var l_unitig配列 = Get_Unitig(l_kmerインデックス, l_開始kmer, l_整理後のunitig群, p_k長, l_unitigパス, out var l_上限に達したか);
            AssemblyStatsReporter.V_出力_統計(C_項目_unitigs, l_unitigパス);
            if (l_上限に達したか)
            {
                Logger.V_出力(メッセージID.グラフが複雑すぎる, p_k長, C_Unitig数の上限);
                return null;
            }

            Logger.V_出力(メッセージID.リードのマッピング開始);
            var l_contig構築 = new ContigMaker(l_unitigパス);
            var l_unitig長 = l_unitig配列.ToDictionary(x => x.Key, x => x.Value.Length);
            var l_カバレッジ = CopyNumberEstimator.Get_カバレッジ(l_kmerインデックス, l_unitig配列, p_k長);
            var l_グラフ = l_contig構築.Get_グラフ();
            var l_コピー数推定 = CopyNumberEstimator.Get_推定結果(l_カバレッジ, l_unitig長, l_グラフ);
            CopyNumberEstimator.V_出力_推定結果(l_コピー数推定, l_unitig長);
            Logger.V_出力_タイムスタンプ();
            using (new StageTimer($"read-mapping k={p_k長}"))
            {
                for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
                {
                    var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                    Logger.V_出力(メッセージID.リードファイルのパス, l_順リード);
                    if (string.IsNullOrWhiteSpace(l_逆リード))
                    {
                        l_contig構築.V_マッピング_リード(l_順リード);
                    }
                    else
                    {
                        Logger.V_出力(メッセージID.リードファイルのパス, l_逆リード);
                        l_contig構築.V_マッピング_ペアリード(l_順リード, l_逆リード, l_引);
                    }
                }

                foreach (var l_パス in Get_断片パス群(l_断片パス, p_引数.A_ライブラリ数).Where(中間データ置き場.Is存在))
                {
                    Logger.V_出力(メッセージID.リードファイルのパス, l_パス);
                    l_contig構築.V_マッピング_リード(l_パス);
                }
            }

            Logger.V_出力_タイムスタンプ();
            Logger.V_出力(メッセージID.Unitig結合開始);
            List<string> l_バブル敗者 = [];
            RepeatRMerVerifier? l_r_mer検証器 = null;
            var l_r長 = p_k長 + C_rMer長のk超過分の既定値;
            var l_窓数 = (p_リード長 ?? 0) - l_r長 + 1;
            if (l_窓数 >= C_rMer検証に必要な窓数)
            {
                l_r_mer検証器 = RepeatRMerVerifier.V_構築(Get_全リードパス(p_原入力 ?? p_引数), l_r長, l_kmerインデックス, p_k長);
            }
            else
            {
                Logger.V_出力(メッセージID.rMer検証の見送り, p_k長, l_r長);
            }

            var l_引き継ぎ経路群 = p_引き継ぎ?.Where(x => x.A_Is確定経路).Select(x => x.A_配列).ToList();
            using (new StageTimer($"contig-join k={p_k長}"))
            {
                l_contig構築.V_結合_Contig(l_contigパス, p_引数.A_ペア結合閾値, p_引数.A_ペア支持数閾値, l_コピー数推定.A_コピー数, l_バブル敗者, p_リード長, l_r_mer検証器, l_GFAパス, l_引き継ぎ経路群, l_コピー数推定.A_コピー数区間);
                l_contig構築.V_解放_kmer辞書();
            }

            Logger.V_出力(メッセージID.Contig構築完了);
            AssemblyStatsReporter.V_出力_統計(C_項目_contigs, l_contigパス);
            Logger.V_出力_タイムスタンプ();
            var l_IsScaffold作成済み = false;
            if (p_引数.A_Hasペア)
            {
                Logger.V_出力(メッセージID.Scaffolding開始);
                using (new StageTimer($"scaffolding k={p_k長}"))
                {
                    var l_scaffold構築 = new Scaffolder(l_contig構築, l_contigパス, p_リード長);
                    l_scaffold構築.V_実行(l_scaffoldパス);
                }

                l_IsScaffold作成済み = File.Exists(l_scaffoldパス);
            }

            if (!l_IsScaffold作成済み)
            {
                var l_contig検査 = AssemblyValidator.Get_検査結果(l_contigパス, l_kmerインデックス, p_k長, l_コピー数推定.A_単一コピー基準値);
                AssemblyValidator.V_出力_検査結果(C_項目_contigs, l_contig検査);
                Logger.V_出力_タイムスタンプ();
                V_用意_次段引き継ぎ(p_次への引き継ぎ, l_contigパス, l_kmerインデックス, p_k長, p_引数, l_バブル敗者, p_合成リードの控え, l_contig構築.A_同一unitig標本, l_contig構築.A_分岐の継ぎ目, l_断片パス, p_原入力, p_リード長, p_k候補);
                var l_contigのみの結果 = new アセンブリ実行結果(p_k長, l_unitigパス, l_contigパス, null, p_引数.A_kmerカットオフ, l_コピー数推定.A_単一コピー基準値, l_GFAパス, l_contig検査);
                V_保存_チェックポイント(l_作業ディレクトリ, p_k長);
                return l_contigのみの結果;
            }

            AssemblyStatsReporter.V_出力_統計(C_項目_scaffolds, l_scaffoldパス);
            Logger.V_出力(メッセージID.ギャップ充填開始);
            var l_ギャップ統計 = GapFiller.V_充填_ギャップ(l_scaffoldパス, l_kmerインデックス, p_k長);
            GapFiller.V_出力_充填統計(l_ギャップ統計);
            if (l_ギャップ統計.A_埋めたギャップ数 > 0)
            {
                AssemblyStatsReporter.V_出力_統計(C_項目_scaffolds__gaps_filled, l_scaffoldパス);
            }

            var l_局所統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, p_引数.A_ライブラリ群, p_k長);
            LocalAssembler.V_出力_統計(l_局所統計);
            if (l_局所統計.A_埋めたギャップ数 > 0)
            {
                AssemblyStatsReporter.V_出力_統計(C_項目_scaffolds__local_assembly, l_scaffoldパス);
            }

            var l_scaffoldの検査 = AssemblyValidator.Get_検査結果(l_scaffoldパス, l_kmerインデックス, p_k長, l_コピー数推定.A_単一コピー基準値);
            AssemblyValidator.V_出力_検査結果(C_項目_scaffolds, l_scaffoldの検査);
            Logger.V_出力_タイムスタンプ();
            V_用意_次段引き継ぎ(p_次への引き継ぎ, l_scaffoldパス, l_kmerインデックス, p_k長, p_引数, l_バブル敗者, p_合成リードの控え, l_contig構築.A_同一unitig標本, l_contig構築.A_分岐の継ぎ目, l_断片パス, p_原入力, p_リード長, p_k候補);
            var l_結果 = new アセンブリ実行結果(p_k長, l_unitigパス, l_contigパス, l_scaffoldパス, p_引数.A_kmerカットオフ, l_コピー数推定.A_単一コピー基準値, l_GFAパス, l_scaffoldの検査);
            V_保存_チェックポイント(l_作業ディレクトリ, p_k長);
            return l_結果;
        }

        /// <summary>
        /// 採用した結果を作業ディレクトリの直下へ複製する
        /// </summary>
        /// <param name="p_結果"></param>
        /// <param name="p_出力ディレクトリ"></param>
        /// <returns></returns>
        public static string V_複製_最終成果物(アセンブリ実行結果 p_結果, string p_出力ディレクトリ)
        {
            V_複製(p_結果.A_unitigパス, Path.Combine(p_出力ディレクトリ, C_Unitigファイル名));
            V_複製(p_結果.A_contigパス, Path.Combine(p_出力ディレクトリ, C_Contigファイル名));
            V_複製か削除(p_結果.A_scaffoldパス, Path.Combine(p_出力ディレクトリ, Consts.Scaffoldファイル名));
            V_複製か削除(p_結果.A_GFAパス, Path.Combine(p_出力ディレクトリ, Consts.GFAファイル名));

            var l_最終パス = Path.Combine(p_出力ディレクトリ, C_最終アセンブリファイル名);
            V_複製(p_結果.A_最終パス, l_最終パス);
            return l_最終パス;
        }

        /// <summary>
        /// 元があれば複製し、無ければ前の実行 (再開の元) が残した複製先を消す (古い成果物を今の成果物として使わないため)
        /// </summary>
        /// <param name="p_元">複製元、無ければ null</param>
        /// <param name="p_先">複製先</param>
        private static void V_複製か削除(string? p_元, string p_先)
        {
            if (p_元 is not null)
            {
                V_複製(p_元, p_先);
            }
            else if (File.Exists(p_先))
            {
                File.Delete(p_先);
            }
        }

        /// <summary>
        /// 全ライブラリのリードのパス
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <returns></returns>
        internal static string[] Get_全リードパス(Parameters p_引数)
        {
            return [.. p_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード })];
        }

        /// <summary>
        /// 配列とその逆相補のうち、序数比較で小さいほうを返す (起点の並びに左右されない向きにそろえる)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>正規の向きの配列</returns>
        public static string Get_正規向き(string p_配列)
        {
            var l_逆相補 = Util.V_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆相補) <= 0 ? p_配列 : l_逆相補;
        }

        /// <summary>
        /// 閉路の unitig を、両方の向きのうち序数比較で最小の k-mer から始まる回転にそろえる (起点の k-mer に左右されないようにする)
        /// </summary>
        /// <param name="p_配列">閉路を 1 周した配列 (末尾の k-1 塩基は先頭と同じ)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>正規の回転と向きの配列</returns>
        public static string Get_正規回転(string p_配列, int p_k長)
        {
            var l_周長 = p_配列.Length - (p_k長 - 1);
            if (l_周長 <= 0)
            {
                return Get_正規向き(p_配列);
            }

            string? l_最良 = null;
            foreach (var l_向き in new[] { p_配列, Util.V_逆相補(p_配列), })
            {
                var l_本体 = l_向き[..l_周長];
                var l_二周 = string.Concat(Enumerable.Repeat(l_本体, 2 + ((p_k長 + l_周長 - 1) / l_周長)));
                var l_開始 = 0;
                for (var l_位置 = 1; l_位置 < l_周長; l_位置++)
                {
                    if (l_二周.AsSpan(l_位置, p_k長).SequenceCompareTo(l_二周.AsSpan(l_開始, p_k長)) < 0)
                    {
                        l_開始 = l_位置;
                    }
                }

                var l_候補 = l_二周.Substring(l_開始, l_周長 + p_k長 - 1);
                if (l_最良 is null || string.CompareOrdinal(l_候補, l_最良) < 0)
                {
                    l_最良 = l_候補;
                }
            }

            return l_最良!;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// この k で決めきれなかった箇所を残す
        /// </summary>
        /// <param name="p_作業ディレクトリ"></param>
        /// <param name="p_k長"></param>
        private static void V_保存_チェックポイント(string p_作業ディレクトリ, int p_k長)
        {
            AmbiguityRecorder.V_保存(p_作業ディレクトリ, p_k長);
        }

        /// <summary>
        /// ファイルを複製する
        /// </summary>
        /// <param name="p_元">複製元</param>
        /// <param name="p_先">複製先</param>
        private static void V_複製(string p_元, string p_先)
        {
            if (p_元 != p_先 && File.Exists(p_元))
            {
                File.Copy(p_元, p_先, overwrite: true);
            }
        }

        /// <summary>
        /// 次の k へ渡す配列とカバレッジを用意する
        /// </summary>
        /// <param name="p_次への引き継ぎ"></param>
        /// <param name="p_FASTAパス"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_引数"></param>
        /// <param name="p_バブル敗者"></param>
        /// <param name="p_合成リードの控え">最初の k で作った合成リードを置く庫、null なら作った合成リードを引き継ぎに足す</param>
        /// <param name="p_断片長標本">合成リードの橋渡し長の上限を見積もる断片長</param>
        /// <param name="p_分岐の継ぎ目">この k の contig が分岐のある継ぎ目で通った辺 ( (k+1) -mer、両向き)</param>
        /// <param name="p_断片パス"></param>
        /// <param name="p_原入力">r-mer の裏付けを数える元のリードを持つ設定</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_k候補">試すすべての k、null なら合成リードを切り詰めない</param>
        private static void V_用意_次段引き継ぎ(List<引き継ぎ配列>? p_次への引き継ぎ, string p_FASTAパス, TrustedKmerIndex p_kmerインデックス, int p_k長, Parameters p_引数, IReadOnlyList<string> p_バブル敗者, 合成リード庫? p_合成リードの控え, List<int> p_断片長標本, HashSet<string> p_分岐の継ぎ目, string p_断片パス, Parameters? p_原入力 = null, int? p_リード長 = null, IReadOnlyList<int>? p_k候補 = null)
        {
            if (p_次への引き継ぎ is null)
            {
                return;
            }

            Logger.V_出力(メッセージID.引き継ぎの準備開始);
            RepeatRMerVerifier? l_持ち越し検証器 = null;
            if ((p_リード長 ?? 0) - KmerCarryOver.C_持ち越し検証のr長 + 1 >= C_rMer検証に必要な窓数)
            {
                l_持ち越し検証器 = RepeatRMerVerifier.V_構築(Get_全リードパス(p_原入力 ?? p_引数), KmerCarryOver.C_持ち越し検証のr長, p_問い合わせ配列: Get_配列列(p_FASTAパス));
            }

            p_次への引き継ぎ.Clear();
            p_次への引き継ぎ.AddRange(KmerCarryOver.Get_引き継ぎ配列(p_FASTAパス, p_kmerインデックス, p_k長, p_分岐の継ぎ目, l_持ち越し検証器));
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Carry-over] {p_分岐の継ぎ目.Count / 2:N0} branch junction edge(s) are not carried into longer k-mers"));
            foreach (var l_配列 in p_バブル敗者)
            {
                if (l_配列.Length < p_k長)
                {
                    continue;
                }

                p_次への引き継ぎ.Add(Get_引き継ぎ配列(l_配列, p_kmerインデックス, p_k長));
            }

            Logger.V_出力(メッセージID.引き継ぎの準備完了, p_次への引き継ぎ.Count);
            Logger.V_出力_タイムスタンプ();
            if (!p_引数.A_Hasペア)
            {
                return;
            }

            if (p_合成リードの控え is { A_本数: > 0 })
            {
                Logger.V_出力(メッセージID.合成リードを再利用, p_合成リードの控え.A_本数);
                return;
            }

            var l_整列した断片長 = p_断片長標本.Count > 0 ? p_断片長標本.Order().ToArray() : null;
            int? l_断片長上限 = l_整列した断片長 is null ? null : StatsUtil.Get_分位点(l_整列した断片長, C_橋渡しに使う断片長の分位);
            int? l_断片長下限 = l_整列した断片長 is null ? null : StatsUtil.Get_分位点(l_整列した断片長, C_重なりに使う断片長の分位);
            var l_原入力 = p_原入力 ?? p_引数;
            var l_Is印を付ける = Is合成リードに印を付ける(p_リード長);
            var l_後のk群 = p_k候補?.Where(x => x > p_k長).ToArray() ?? [];
            var l_短縮器 = l_後のk群.Length == 0 ? null : new SuperReadTrimmer(l_後のk群.Min(), l_後のk群.Max());
            if (p_合成リードの控え is not null && (!l_Is印を付ける || RepeatRMerVerifier.Is索引で問い合わせる(Get_全リードパス(l_原入力), KmerCarryOver.C_持ち越し検証のr長)))
            {
                var l_検証器 = l_Is印を付ける ? RepeatRMerVerifier.V_構築(Get_全リードパス(l_原入力), KmerCarryOver.C_持ち越し検証のr長) : null;
                p_合成リードの控え.V_書き込み(Get_印を付けた合成リード列(p_引数, p_kmerインデックス, p_k長, l_断片長上限, l_断片長下限, p_断片パス, l_検証器, l_短縮器));
                V_出力_引き継ぐ部分の数(p_合成リードの控え.A_本数);
                Logger.V_出力_タイムスタンプ();
                return;
            }

            List<引き継ぎ配列> l_作った合成リード = [];
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    continue;
                }

                var l_合成リード = Get_裏付けを記した合成リード(SuperReadJoiner.Get_合成リード(l_順リード, l_逆リード, p_kmerインデックス, p_k長, out var l_統計, l_断片長上限, l_断片長下限, Get_断片パス(p_断片パス, l_引)), l_原入力, p_リード長);
                SuperReadJoiner.V_出力_統計(l_統計);
                l_作った合成リード.AddRange(l_短縮器 is null ? l_合成リード : l_合成リード.SelectMany(x => l_短縮器.Get_新しい部分(x, l_短縮器.Get_窓の値(x.A_配列))));
            }

            V_出力_引き継ぐ部分の数(l_作った合成リード.Count);
            if (p_合成リードの控え is null)
            {
                p_次への引き継ぎ.AddRange(l_作った合成リード);
            }
            else
            {
                p_合成リードの控え.V_書き込み(l_作った合成リード);
            }

            Logger.V_出力_タイムスタンプ();
        }

        /// <summary>
        /// 合成リードのうち、生リードで観測されていない r-mer が続く範囲を記す<br/>
        /// 反復の中を橋渡しすると、k-mer はどれも信頼できても、並びとしては一度も読まれていない経路 (反復単位の数を取り違えたもの等) ができることがある<br/>
        /// 記した範囲は、前段の contig と同じく次の k へ持ち越さない
        /// </summary>
        /// <param name="p_合成リード"></param>
        /// <param name="p_原入力">r-mer の裏付けを数える元のリードを持つ設定</param>
        /// <param name="p_リード長">代表リード長、分からなければ確かめない</param>
        /// <returns></returns>
        private static List<引き継ぎ配列> Get_裏付けを記した合成リード(List<引き継ぎ配列> p_合成リード, Parameters p_原入力, int? p_リード長)
        {
            if (p_合成リード.Count == 0 || !Is合成リードに印を付ける(p_リード長))
            {
                return p_合成リード;
            }

            var l_検証器 = RepeatRMerVerifier.V_構築(Get_全リードパス(p_原入力), KmerCarryOver.C_持ち越し検証のr長, p_問い合わせ配列: p_合成リード.Select(x => x.A_配列));
            var l_結果 = new 引き継ぎ配列[p_合成リード.Count];
            _ = Parallel.For(0, p_合成リード.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i =>
            {
                var l_合成 = p_合成リード[i];
                l_結果[i] = KmerCarryOver.Get_未観測の連続範囲(l_合成.A_配列, l_検証器) is { } l_範囲 ? l_合成 with
                {
                    A_未観測の連続範囲 = l_範囲
                }

                : l_合成;
            });
            V_出力_印を付けた数(l_結果.Count(x => x.A_未観測の連続範囲 is not null), l_結果.Length);
            return [.. l_結果];
        }

        /// <summary>
        /// ライブラリごとに合成リードを束ごとに作り、検証器があれば同じ束の中で生リードで観測されていない r-mer の範囲を記して、作った順に 1 本ずつ返す (全部を一覧に溜めない)<br/>
        /// ライブラリを読み終えるごとに、印を付けた数 (検証器があり 1 本以上あるとき) と統合の内訳をログへ出す。短縮器が無ければ、Get_裏付けを記した合成リード と同じ合成リードを同じ順に返す
        /// </summary>
        /// <param name="p_引数">ライブラリを持つ設定</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_断片長上限">橋渡し長の上限を見積もる断片長、分からなければ null</param>
        /// <param name="p_断片長下限">重なりを探す断片長の下限、分からなければ null</param>
        /// <param name="p_断片パス">重なりで繋いだ断片を書き出す先頭ライブラリのパス</param>
        /// <param name="p_検証器">リードの索引へ問い合わせる r-mer の検証器、null なら記さない</param>
        /// <param name="p_短縮器">渡すと、前の合成リードに無い並びを含む部分だけを返す</param>
        /// <returns>合成リード</returns>
        private static IEnumerable<引き継ぎ配列> Get_印を付けた合成リード列(Parameters p_引数, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_断片長上限, int? p_断片長下限, string p_断片パス, RepeatRMerVerifier? p_検証器, SuperReadTrimmer? p_短縮器)
        {
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    continue;
                }

                var l_統計 = new StrongBox<SuperRead統計>();
                var l_本数 = 0;
                var l_記した数 = 0;
                Func<string, IReadOnlyList<(int A_開始, int A_終了)>?>? l_未観測の範囲 = p_検証器 is null ? null : x =>
                {
                    var l_範囲 = KmerCarryOver.Get_未観測の連続範囲(x, p_検証器);
                    _ = Interlocked.Increment(ref l_本数);
                    _ = l_範囲 is null ? 0 : Interlocked.Increment(ref l_記した数);
                    return l_範囲;
                };
                foreach (var l_合成 in SuperReadJoiner.Get_合成リード列(l_順リード, l_逆リード, p_kmerインデックス, p_k長, l_統計, p_断片長上限, p_断片長下限, Get_断片パス(p_断片パス, l_引), l_未観測の範囲, p_短縮器))
                {
                    yield return l_合成;
                }

                if (p_検証器 is not null && l_本数 > 0)
                {
                    V_出力_印を付けた数(l_記した数, l_本数);
                }

                SuperReadJoiner.V_出力_統計(l_統計.Value);
            }
        }

        /// <summary>
        /// 代表リード長から、合成リードに生リードで観測されていない r-mer の範囲を記すか (r-mer の窓が C_rMer検証に必要な窓数 以上取れるか)
        /// </summary>
        /// <param name="p_リード長">代表リード長、分からなければ null</param>
        /// <returns>記すなら真</returns>
        private static bool Is合成リードに印を付ける(int? p_リード長)
        {
            return (p_リード長 ?? 0) - KmerCarryOver.C_持ち越し検証のr長 + 1 >= C_rMer検証に必要な窓数;
        }

        /// <summary>
        /// 後の k へ引き継ぐために残した合成リードの部分の数をログへ出す
        /// </summary>
        /// <param name="p_数">残した部分の数</param>
        private static void V_出力_引き継ぐ部分の数(int p_数)
        {
            Logger.V_出力_そのまま(FormattableString.Invariant($"[SuperRead] {p_数:N0} synthetic read segment(s) kept for longer k-mers"));
        }

        /// <summary>
        /// 合成リードのうち、生リードで観測されていない r-mer の範囲を記した数をログへ出す
        /// </summary>
        /// <param name="p_記した数">範囲を記した合成リードの数</param>
        /// <param name="p_本数">合成リードの数</param>
        private static void V_出力_印を付けた数(int p_記した数, int p_本数)
        {
            Logger.V_出力_そのまま(FormattableString.Invariant($"[SuperRead] {p_記した数:N0} of {p_本数:N0} synthetic read(s) contain runs of r-mers unseen in the reads; those runs are not carried into longer k-mers"));
        }

        /// <summary>
        /// FASTA の配列を順に返す
        /// </summary>
        /// <param name="p_FASTAパス">読む FASTA</param>
        /// <returns></returns>
        private static IEnumerable<string> Get_配列列(string p_FASTAパス)
        {
            using FastaReader l_読み込み = new(p_FASTAパス);
            while (l_読み込み.Has続き())
            {
                yield return l_読み込み.Get_次の配列().A_配列;
            }
        }

        /// <summary>
        /// ライブラリごとの断片ファイルのパス
        /// </summary>
        /// <param name="p_基準パス">先頭ライブラリのパス</param>
        /// <param name="p_ライブラリ番号">0 起点のライブラリ番号</param>
        /// <returns></returns>
        private static string Get_断片パス(string p_基準パス, int p_ライブラリ番号)
        {
            if (p_ライブラリ番号 == 0)
            {
                return p_基準パス;
            }

            var l_ディレクトリ = Path.GetDirectoryName(p_基準パス) ?? string.Empty;
            var l_幹 = Path.GetFileNameWithoutExtension(p_基準パス);
            return Path.Combine(l_ディレクトリ, FormattableString.Invariant($"{l_幹}.lib{p_ライブラリ番号 + 1}{Path.GetExtension(p_基準パス)}"));
        }

        /// <summary>
        /// ライブラリの数だけ断片ファイルのパスを並べる
        /// </summary>
        /// <param name="p_基準パス">先頭ライブラリのパス</param>
        /// <param name="p_ライブラリ数">ライブラリの数</param>
        /// <returns></returns>
        private static IEnumerable<string> Get_断片パス群(string p_基準パス, int p_ライブラリ数)
        {
            for (var l_ライブラリ = 0; l_ライブラリ < p_ライブラリ数; l_ライブラリ++)
            {
                yield return Get_断片パス(p_基準パス, l_ライブラリ);
            }
        }

        /// <summary>
        /// 配列と各 k-mer のカバレッジから引き継ぎ配列を作る
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static 引き継ぎ配列 Get_引き継ぎ配列(string p_配列, TrustedKmerIndex p_kmerインデックス, int p_k長)
        {
            var l_塩基列 = p_配列.Select(Util.Get_塩基ID).ToArray();
            var l_カバレッジ = new int[p_配列.Length - p_k長 + 1];
            for (var l_カバレッジの番号 = 0; l_カバレッジの番号 < l_カバレッジ.Length; l_カバレッジの番号++)
            {
                l_カバレッジ[l_カバレッジの番号] = (int)Math.Min(int.MaxValue, p_kmerインデックス.Get_カバレッジ(l_塩基列.AsSpan(l_カバレッジの番号, p_k長)));
            }

            return new 引き継ぎ配列(p_配列, l_カバレッジ, p_k長);
        }

        /// <summary>
        /// unitig を構築して FASTA へ書き出し、ID -&gt; 配列 の対応を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_開始kmer"></param>
        /// <param name="p_walk済み">p_開始kmer から walk 済みの unitig (空なら walk し直す)</param>
        /// <param name="p_k長"></param>
        /// <param name="p_出力パス"></param>
        /// <param name="p_Is上限到達"></param>
        /// <returns></returns>
        private static Dictionary<int, string> Get_Unitig(TrustedKmerIndex p_kmerインデックス, List<byte[]> p_開始kmer, List<string> p_walk済み, int p_k長, string p_出力パス, out bool p_Is上限到達)
        {
            IReadOnlyList<string> l_walk結果 = p_walk済み.Count > 0 ? p_walk済み : UnitigMaker.Get_walk結果(p_kmerインデックス, p_開始kmer);
            HashSet<string> l_正規形 = [.. l_walk結果.Select(Get_正規向き)];
            var l_閉路の開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(p_kmerインデックス, l_walk結果, p_k長);
            if (l_閉路の開始kmer.Count > 0)
            {
                Logger.V_出力(メッセージID.分岐のない閉路, l_閉路の開始kmer.Count);
                l_正規形.UnionWith(UnitigMaker.Get_walk結果(p_kmerインデックス, l_閉路の開始kmer).Select(x => Get_正規回転(x, p_k長)));
            }

            Dictionary<int, string> l_unitig配列 = [];
            var l_ID = 1;
            using (var l_書き込み = new FastaWriter(p_出力パス))
            {
                foreach (var l_配列 in l_正規形.Order(StringComparer.Ordinal))
                {
                    l_unitig配列[l_ID] = l_配列;
                    l_書き込み.V_書き込み(l_ID++, l_配列);
                    if (l_ID > C_Unitig数の上限)
                    {
                        break;
                    }
                }
            }

            p_Is上限到達 = l_ID > C_Unitig数の上限;
            return l_unitig配列;
        }

        #endregion
    }
}
