using System.Buffers;
using System.Numerics;
using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Cores.Output;
using Tsumiki.Cores.Polishing;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Polishing;
using Tsumiki.Models.Reporting;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Pipeline
{
    /// <summary>
    /// 最終成果物の仕上げと検査を管理する
    /// </summary>
    internal static class FinalAssemblyPipeline
    {
        #region 定数

        /// <summary>
        /// 見出し agp version 2 1
        /// </summary>
        private const string C_見出し_agp_version_2_1 = "##agp-version	2.1";

        /// <summary>
        /// 項目 U
        /// </summary>
        private const string C_項目_U = "U";

        /// <summary>
        /// 長さ指定ギャップ種別
        /// </summary>
        private const string C_長さ指定ギャップ種別 = "N";

        /// <summary>
        /// ログに k 長群を並べるときの区切り
        /// </summary>
        private const char C_k長の区切り = '/';

        /// <summary>
        /// 余ったリードで端を繋ぐときの、跨ぐリードの必要本数 (N の列を埋めるときの、k-mer の出現数の下限にも使う)<br/>
        /// 余ったリードを含む全リードは間引いたリードより深く、読み誤りや異常なリードも多く跨ぐため、要るリード数を 1 つ上げる
        /// </summary>
        private const int C_余りで要るリード数 = 3;

        /// <summary>
        /// 順リードと逆リードのファイルを並べて読む、1 まとまりのリードの数
        /// </summary>
        private const int C_並べて読むまとまりの大きさ = 8_192;

        /// <summary>
        /// 端として見る窓の長さ（先頭と末尾それぞれ）
        /// </summary>
        private const int C_端の窓長 = 300;

        /// <summary>
        /// 端に触れるかを判定するキーの長さ
        /// </summary>
        private const int C_端の種長 = 25;

        /// <summary>
        /// 端を繋ぐ対象にする配列の最短長
        /// </summary>
        private const int C_端つなぎの最短長 = 150;

        /// <summary>
        /// 項目 contigs
        /// </summary>
        private const string C_項目_contigs = "contigs";

        /// <summary>
        /// 項目 scaffolds
        /// </summary>
        private const string C_項目_scaffolds = "scaffolds";

        /// <summary>
        /// 項目 assembly
        /// </summary>
        private const string C_項目_assembly = "assembly";

        /// <summary>
        /// ファイル名 assembly provenance json
        /// </summary>
        private const string C_ファイル名_assembly_provenance_json = "assembly.provenance.json";

        /// <summary>
        /// 項目 schema version
        /// </summary>
        private const string C_項目_schema_version = "schema_version";

        /// <summary>
        /// 項目 build id
        /// </summary>
        private const string C_項目_build_id = "build_id";

        /// <summary>
        /// 項目 validation source
        /// </summary>
        private const string C_項目_validation_source = "validation_source";

        /// <summary>
        /// 項目 uncorrected reads from t ent holdout data
        /// </summary>
        private const string C_項目_uncorrected_reads_from_t_ent_holdout_data = "uncorrected reads from the assembly library; not independent holdout data";

        /// <summary>
        /// 項目 assembly sha256
        /// </summary>
        private const string C_項目_assembly_sha256 = "assembly_sha256";

        /// <summary>
        /// 項目 thread count
        /// </summary>
        private const string C_項目_thread_count = "thread_count";

        /// <summary>
        /// 項目 settings
        /// </summary>
        private const string C_項目_settings = "settings";

        /// <summary>
        /// 項目 assembly settings
        /// </summary>
        private const string C_項目_assembly_settings = "assembly_settings";

        /// <summary>
        /// 項目 junction risk model
        /// </summary>
        private const string C_項目_junction_risk_model = "junction_risk_model";

        /// <summary>
        /// 項目 name
        /// </summary>
        private const string C_項目_name = "name";

        /// <summary>
        /// 項目 source
        /// </summary>
        private const string C_項目_source = "source";

        /// <summary>
        /// 項目 inputs
        /// </summary>
        private const string C_項目_inputs = "inputs";

        /// <summary>
        /// 項目 thinned inputs
        /// </summary>
        private const string C_項目_thinned_inputs = "thinned_inputs";

        /// <summary>
        /// 項目 thinning fraction
        /// </summary>
        private const string C_項目_thinning_fraction = "thinning_fraction";

        /// <summary>
        /// 項目 path
        /// </summary>
        private const string C_項目_path = "path";

        /// <summary>
        /// 項目 sha256
        /// </summary>
        private const string C_項目_sha256 = "sha256";

        /// <summary>
        /// 項目 corrected read hashes
        /// </summary>
        private const string C_項目_corrected_read_hashes = "corrected_read_hashes";

        /// <summary>
        /// 項目 pipeline fingerprint
        /// </summary>
        private const string C_項目_pipeline_fingerprint = "pipeline_fingerprint";

        /// <summary>
        /// 支持のない箇所のファイル名
        /// </summary>
        private const string C_支持のない箇所ファイル名 = "assembly.unsupported.tsv";

        /// <summary>
        /// リード支持検査の r 長
        /// </summary>
        private const int C_支持検査のr長 = 31;

        /// <summary>
        /// ポリッシュ結果の一時ファイル名
        /// </summary>
        private const string C_ポリッシュ済みファイル名 = "polished.fasta";

        /// <summary>
        /// ロングリードの橋の埋めた配列を直すとき、直す塩基を中心にした k-mer が短いリードに出るのに要る、一意な配列の出現数の目安に対する比
        /// </summary>
        private const double C_直す塩基の確かめに要る出現数の比 = 0.5D;

        /// <summary>
        /// GFA の S 行 (segment) の行頭
        /// </summary>
        private const string C_GFAのS行の頭 = "S\t";

        /// <summary>
        /// 長さが分からない繋ぎ目に入れる N の数 (NCBI の慣例)
        /// </summary>
        public const int C_長さ不明のギャップ長 = 100;

        /// <summary>
        /// 長さ不明のギャップに置き換えるとき、印の左右の片の端を削る長さ (削った分は同じ N 100 個に含める)<br/>
        /// 左右どちらの片も 2 × この長さ + 1 以上のときだけ削る
        /// </summary>
        public const int C_長さ不明のギャップの両側で削る長さ = 30;

        /// <summary>
        /// 長さ不明のギャップに置き換えるとき、右の片の先頭から取る、左の片の末尾の窓で写しを探す種の長さ (A・C・G・T のみ、同じ向きの完全一致だけを数える)
        /// </summary>
        private const int C_写しを探す種の長さ = 25;

        /// <summary>
        /// 長さ不明のギャップに置き換えるとき、写しを探す片の端の長さ (左の片は末尾、右の片は先頭)
        /// </summary>
        private const int C_写しを探す長さ = 300;

        /// <summary>
        /// 写しを数えるとき、一致の途中で許す違いの数 (違いに当たったとき、それまでに許した数がこれ未満のときだけ許す)
        /// </summary>
        private const int C_写しで許す違いの数 = 2;

        /// <summary>
        /// 写しを数えるとき、許した違いの直後に一致が要る塩基の数 (片の端までの残りがこれより短ければ、残りが全部一致すること)
        /// </summary>
        private const int C_違いの後に要る一致の長さ = 10;

        /// <summary>
        /// 最終成果物の構成を書き出す AGP ファイルの拡張子
        /// </summary>
        private const string C_AGP拡張子 = ".agp";

        /// <summary>
        /// ログに並べる、閉じた環と開いた環の区切り
        /// </summary>
        private const string C_環の区切り = ", ";

        /// <summary>
        /// 最終成果物の統計表のファイル名
        /// </summary>
        private const string C_統計表ファイル名 = "stats.md";

        /// <summary>
        /// 最後の報告で、配列の統計に数える最小の長さ
        /// </summary>
        private const int C_統計の最小長 = 500;

        /// <summary>
        /// 最終の配列の合計がこの長さに満たなければ、細菌のゲノムより短いとみる
        /// </summary>
        private const long C_細菌のゲノムの下限 = 100_000;

        /// <summary>
        /// 結果の読み方を書いた文書の置き場
        /// </summary>
        private const string C_結果の読み方の置き場 = "https://github.com/viral8code/Tsumiki/blob/master/docs/outputs.md";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終成果物から、リード長より短い配列を落とす
        /// </summary>
        /// <param name="p_パス">対象の FASTA パス</param>
        /// <param name="p_リード長">下限として使うリード長</param>
        public static void V_除外_短い配列(string p_パス, int? p_リード長)
        {
            if (p_リード長 is not { } l_下限 || l_下限 <= 0 || !File.Exists(p_パス))
            {
                return;
            }

            var l_全件 = FastaReader.Get_全エントリ(p_パス);
            var l_残す = l_全件.Where(x => x.A_配列.Length >= l_下限).ToList();
            if (l_残す.Count == l_全件.Count)
            {
                return;
            }

            var l_落とした延長 = l_全件.Sum(x => (long)x.A_配列.Length) - l_残す.Sum(x => (long)x.A_配列.Length);
            using (var l_書き込み = new FastaWriter(p_パス))
            {
                foreach (var (l_ID, l_配列) in l_残す)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.短い配列を除外, l_全件.Count - l_残す.Count, l_下限, l_落とした延長);
        }

        /// <summary>
        /// 未確認の繋ぎ目のうち、重なりをリードで確かめられるものを畳む
        /// </summary>
        /// <param name="p_パス群">対象の FASTA パス (最初のものの件数をログに出す)</param>
        /// <param name="p_k長">採用した k 長</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_リードパス群">生リードのパス</param>
        public static void V_畳む_リードで確かめた繋ぎ目(string[] p_パス群, int p_k長, int p_リード長, IEnumerable<string> p_リードパス群)
        {
            var l_対象 = p_パス群.Where(File.Exists).Select(x => (A_パス: x, A_全件: FastaReader.Get_全エントリ(x))).Where(x => x.A_全件.Any(y => y.A_配列.Contains(Consts.未確認の繋ぎ目))).ToList();
            if (l_対象.Count == 0 || RepeatRMerVerifier.Get_リード索引(p_リードパス群) is not { } l_索引)
            {
                return;
            }

            var l_一意の出現数 = Scaffolder.Get_一意の出現数(l_索引, l_対象[0].A_全件.Select(x => x.A_配列));
            for (var l_対象の番号 = 0; l_対象の番号 < l_対象.Count; l_対象の番号++)
            {
                var l_総数 = 0;
                var l_畳んだ数 = 0;
                var l_埋めた数 = 0;
                var l_一致で畳んだ数 = 0;
                var l_リードに無い数 = 0;
                using (var l_書き込み = new FastaWriter(l_対象[l_対象の番号].A_パス))
                {
                    foreach (var (l_ID, l_配列) in l_対象[l_対象の番号].A_全件)
                    {
                        l_書き込み.V_書き込み(l_ID, Get_確かめた繋ぎ目を畳んだ配列(l_配列, l_索引, p_k長, p_リード長, l_一意の出現数, ref l_総数, ref l_畳んだ数, ref l_埋めた数, ref l_一致で畳んだ数, ref l_リードに無い数));
                    }
                }

                if (l_対象[l_対象の番号].A_パス == p_パス群[0])
                {
                    Logger.V_出力(メッセージID.未確認の繋ぎ目をリードで畳んだ, l_総数, l_畳んだ数, l_埋めた数, l_一致で畳んだ数, l_リードに無い数);
                }
            }
        }

        /// <summary>
        /// 配列の未確認の繋ぎ目ごとに、次の片との重なりをリードで確かめ、ただ 1 通りに決まれば畳む<br/>
        /// 畳めなければ、両側を跨ぐリードの続きで埋められるか試す<br/>
        /// それもできなければ、両側の配列が長く完全に一致する重なりでただ 1 通りに決まるか試す (繋いだ配列がリードで確かめられる長さなのにリードに無ければ畳まない)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_k長">採用した k 長</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_一意の出現数">一意な配列がリードに出てくる数の目安 (Scaffolder.Get_一意の出現数) 、分からなければ 0</param>
        /// <param name="p_総数">未確認の繋ぎ目の数 (加算する)</param>
        /// <param name="p_畳んだ数">リードで確かめた重なりで畳んだ数 (加算する)</param>
        /// <param name="p_埋めた数">リードの続きで埋めた数 (加算する)</param>
        /// <param name="p_一致で畳んだ数">両側の配列の長い一致で畳んだ数 (加算する)</param>
        /// <param name="p_リードに無い数">両側の配列の長い一致で決まったが、繋いだ配列がリードに無いので畳まなかった数 (加算する)</param>
        /// <returns>畳んだ後の配列</returns>
        public static string Get_確かめた繋ぎ目を畳んだ配列(string p_配列, ReadMinimizerIndex p_索引, int p_k長, int p_リード長, int p_一意の出現数, ref int p_総数, ref int p_畳んだ数, ref int p_埋めた数, ref int p_一致で畳んだ数, ref int p_リードに無い数)
        {
            var l_出力 = new StringBuilder(p_配列.Length);
            var l_インデックス = 0;
            while (l_インデックス < p_配列.Length)
            {
                if (p_配列[l_インデックス] != Consts.未確認の繋ぎ目)
                {
                    _ = l_出力.Append(p_配列[l_インデックス]);
                    l_インデックス++;
                    continue;
                }

                p_総数++;
                var l_次の終わり = l_インデックス + 1;
                while (l_次の終わり < p_配列.Length && !Util.Isギャップ文字(p_配列[l_次の終わり]))
                {
                    l_次の終わり++;
                }

                var l_次の配列 = p_配列[(l_インデックス + 1)..l_次の終わり];
                if (Scaffolder.Get_リードで確かめた重なり長(p_索引, l_出力, l_次の配列, p_k長, p_リード長, p_一意の出現数) is { } l_重なり長)
                {
                    p_畳んだ数++;
                    l_インデックス += 1 + l_重なり長;
                    continue;
                }

                if (Scaffolder.Get_リードで埋めた繋ぎ目(p_索引, l_出力, l_次の配列, p_リード長, p_一意の出現数) is { } l_埋め方)
                {
                    p_埋めた数++;
                    l_出力.Length -= l_埋め方.A_左から削る長さ;
                    _ = l_出力.Append(l_埋め方.A_埋める配列);
                    l_インデックス += 1 + l_埋め方.A_右から削る長さ;
                    continue;
                }

                if (Scaffolder.Get_配列の一致で決めた重なり長(l_出力, l_次の配列, p_k長) is { } l_一致の重なり長)
                {
                    if (!Scaffolder.Isリードに無い一致の重なり(p_索引, l_出力, l_次の配列, l_一致の重なり長, p_リード長))
                    {
                        p_一致で畳んだ数++;
                        l_インデックス += 1 + l_一致の重なり長;
                        continue;
                    }

                    p_リードに無い数++;
                }

                _ = l_出力.Append(Consts.未確認の繋ぎ目);
                l_インデックス++;
            }

            return l_出力.ToString();
        }

        /// <summary>
        /// 未確認の繋ぎ目の印を、長さ不明のギャップ (N を 100 個) に置き換える<br/>
        /// 印の左右の片の端 (左は末尾、右は先頭) を削り、その分は N 100 個に含める
        /// </summary>
        /// <param name="p_パス">対象の FASTA パス</param>
        /// <param name="p_Isログ出力">置き換えた数をログに出すか</param>
        /// <returns>配列 ID ごとの、長さ不明のギャップになった N の連続の番号 (0 始まり)</returns>
        public static Dictionary<string, HashSet<int>> V_置換_未確認の繋ぎ目(string p_パス, bool p_Isログ出力)
        {
            Dictionary<string, HashSet<int>> l_長さ不明の番号 = [];
            if (!File.Exists(p_パス))
            {
                return l_長さ不明の番号;
            }

            var l_全件 = FastaReader.Get_全エントリ(p_パス);
            if (!l_全件.Any(x => x.A_配列.Contains(Consts.未確認の繋ぎ目)))
            {
                return l_長さ不明の番号;
            }

            var l_置換数 = 0;
            using (var l_書き込み = new FastaWriter(p_パス))
            {
                foreach (var (l_ID, l_配列) in l_全件)
                {
                    var l_番号群 = new HashSet<int>();
                    l_書き込み.V_書き込み(l_ID, Get_長さ不明のギャップへ置換(l_配列, l_番号群));
                    if (l_番号群.Count > 0)
                    {
                        l_長さ不明の番号[Util.Get_配列名(l_ID)] = l_番号群;
                        l_置換数 += l_番号群.Count;
                    }
                }
            }

            if (p_Isログ出力)
            {
                Logger.V_出力(メッセージID.長さ不明のギャップへ置換, l_置換数, C_長さ不明のギャップ長);
            }

            return l_長さ不明の番号;
        }

        /// <summary>
        /// 未確認の繋ぎ目の印を長さ不明のギャップに置き換え、それが何番目の N の連続になったかを集める<br/>
        /// 左の片は出力済みの配列のうち最後のギャップ文字より後ろ、右の片は印の次から次のギャップ文字の手前まで
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ不明の番号">長さ不明のギャップになった N の連続の番号 (0 始まり) を足す先</param>
        /// <returns>置き換えた配列</returns>
        public static string Get_長さ不明のギャップへ置換(string p_配列, HashSet<int> p_長さ不明の番号)
        {
            var l_出力 = new StringBuilder(p_配列.Length);
            var l_未確認ギャップ番号 = -1;
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_文字 = p_配列[l_配列の位置];
                if (Util.Isギャップ文字(l_文字) && (l_配列の位置 == 0 || !Util.Isギャップ文字(p_配列[l_配列の位置 - 1])))
                {
                    l_未確認ギャップ番号++;
                }

                if (l_文字 == Consts.未確認の繋ぎ目)
                {
                    var l_要る片の長さ = (2 * C_長さ不明のギャップの両側で削る長さ) + 1;
                    var l_左の片の長さ = Get_末尾の片の長さ(l_出力);
                    var l_右の片の長さ = Get_先頭の片の長さ(p_配列, l_配列の位置 + 1);
                    var l_削る長さ = l_左の片の長さ >= l_要る片の長さ && l_右の片の長さ >= l_要る片の長さ ? C_長さ不明のギャップの両側で削る長さ : 0;
                    l_出力.Length -= l_削る長さ;

                    var l_右の始め = l_配列の位置 + 1 + l_削る長さ;
                    var l_読み飛ばす長さ = Get_右の片の先頭の写しの長さ(l_出力, p_配列, l_右の始め, out var l_畳む);
                    if (l_畳む)
                    {
                        var l_右の片で読み飛ばす長さ = l_読み飛ばす長さ / 2;
                        l_出力.Length -= l_読み飛ばす長さ - l_右の片で読み飛ばす長さ;
                        l_読み飛ばす長さ = l_右の片で読み飛ばす長さ;
                    }

                    l_配列の位置 += l_削る長さ + l_読み飛ばす長さ;
                    if (l_畳む)
                    {
                        l_未確認ギャップ番号--;
                    }
                    else
                    {
                        _ = l_出力.Append('N', C_長さ不明のギャップ長);
                        _ = p_長さ不明の番号.Add(l_未確認ギャップ番号);
                    }
                }
                else
                {
                    _ = l_出力.Append(l_文字);
                }
            }

            return l_出力.ToString();
        }

        /// <summary>
        /// 最終成果物の構成を AGP (v2.1) で書き出す
        /// </summary>
        /// <param name="p_FASTAパス">最終成果物</param>
        /// <param name="p_長さ不明の番号">配列 ID ごとの、長さ不明のギャップの N の連続の番号</param>
        /// <param name="p_AGPパス">書き出す先</param>
        public static void V_書き出し_AGP(string p_FASTAパス, Dictionary<string, HashSet<int>> p_長さ不明の番号, string p_AGPパス)
        {
            if (!File.Exists(p_FASTAパス))
            {
                return;
            }

            using var l_書き込み = new StreamWriter(p_AGPパス);
            l_書き込み.WriteLine(C_見出し_agp_version_2_1);
            foreach (var (l_ID, l_配列) in FastaReader.Get_全エントリ(p_FASTAパス))
            {
                var l_名前 = Util.Get_配列名(l_ID);
                foreach (var l_行 in Get_AGP行(l_名前, l_配列, p_長さ不明の番号.GetValueOrDefault(l_名前)))
                {
                    l_書き込み.WriteLine(l_行);
                }
            }
        }

        /// <summary>
        /// 1 本の配列の AGP の行<br/>
        /// ギャップは、番号にあるものと、長さがちょうど C_長さ不明のギャップ長 のもの (ペアの橋渡しが長さを決めずに置いた N の列) を長さ不明 (U) とする
        /// </summary>
        /// <param name="p_名前">配列名</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ不明の番号">長さ不明のギャップの N の連続の番号、無ければ null</param>
        /// <returns>AGP の行</returns>
        public static IEnumerable<string> Get_AGP行(string p_名前, string p_配列, IReadOnlySet<int>? p_長さ不明の番号)
        {
            var l_部品番号 = 1;
            var l_片番号 = 1;
            var l_連続の番号 = 0;
            var l_位置 = 0;
            while (l_位置 < p_配列.Length)
            {
                var l_終わり = l_位置;
                var l_Isギャップ = p_配列[l_位置] == 'N';
                while (l_終わり < p_配列.Length && (p_配列[l_終わり] == 'N') == l_Isギャップ)
                {
                    l_終わり++;
                }

                var l_長さ = l_終わり - l_位置;
                if (l_Isギャップ)
                {
                    var l_種類 = l_長さ == C_長さ不明のギャップ長 || p_長さ不明の番号?.Contains(l_連続の番号) == true ? C_項目_U : C_長さ指定ギャップ種別;
                    yield return FormattableString.Invariant($"{p_名前}	{l_位置 + 1}	{l_終わり}	{l_部品番号}	{l_種類}	{l_長さ}	scaffold	yes	paired-ends");
                    l_連続の番号++;
                }
                else
                {
                    yield return FormattableString.Invariant($"{p_名前}	{l_位置 + 1}	{l_終わり}	{l_部品番号}	W	{p_名前}_{l_片番号}	1	{l_長さ}	+");
                    l_片番号++;
                }

                l_部品番号++;
                l_位置 = l_終わり;
            }
        }

        /// <summary>
        /// 最終配列を整形して元リードと照合し、レポートを出力する
        /// </summary>
        /// <param name="p_結果">採用したアセンブリ</param>
        /// <param name="p_原入力">間引いたあと、前処理と訂正の前のリードを保持した設定 (間引く前の入力は A_間引き前ライブラリ群)</param>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_処理済み設定">前処理・エラー訂正後のパスを保持した設定、無ければ null</param>
        /// <returns>最終の配列の本数</returns>
        public static int V_実行(アセンブリ実行結果 p_結果, Parameters p_原入力, string p_一時ディレクトリ, int? p_リード長, Parameters? p_処理済み設定 = null)
        {
            var l_最終パス = AssemblyPipeline.V_複製_最終成果物(p_結果, p_一時ディレクトリ);
            V_除外_短い配列(l_最終パス, p_リード長);
            V_繋ぐ_ロングリードの橋(l_最終パス, p_原入力, p_一時ディレクトリ, p_結果.A_k長);
            V_繋ぐ_ペアで橋渡し(l_最終パス, p_原入力, p_リード長 ?? 0, p_結果.A_ほかのkのcontigパス群);
            var l_scaffoldパス = Path.Combine(p_一時ディレクトリ, Consts.Scaffoldファイル名);
            V_畳む_リードで確かめた繋ぎ目([l_最終パス, l_scaffoldパス], p_結果.A_k長, p_リード長 ?? 0, AssemblyPipeline.Get_全リードパス(p_原入力));
            if (p_リード長 > 0)
            {
                var l_一意の出現数 = V_繋ぐ_リードで跨げる端(l_最終パス, p_リード長 ?? 0, AssemblyPipeline.Get_全リードパス(p_原入力));
                if (V_繋ぐ_余ったリードで端(l_最終パス, p_リード長 ?? 0, p_原入力, l_一意の出現数) is { } l_余ったリード)
                {
                    using var l_計測 = new StageTimer("end-extension-surplus");
                    V_伸ばす_端(l_最終パス, p_リード長 ?? 0, l_余ったリード.A_索引, l_余ったリード.A_一意の出現数, メッセージID.端を余ったリードで伸ばした);
                }

                V_伸ばす_端(l_最終パス, p_リード長 ?? 0, AssemblyPipeline.Get_全リードパス(p_原入力), l_一意の出現数);
                V_畳む_端の重なり(l_最終パス, AssemblyPipeline.Get_全リードパス(p_原入力));
            }

            V_繋ぐ_リードを辿って端(l_最終パス, AssemblyPipeline.Get_全リードパス(p_原入力));
            V_繋ぐ_票の少ない辺をペアで(l_最終パス, p_原入力, p_リード長 ?? 0);
            V_繋ぐ_消去法で(l_最終パス, AssemblyPipeline.Get_全リードパス(p_原入力));
            V_埋める_リードの合意で継ぎ目(l_最終パス, p_原入力);
            var l_長さ不明の番号 = V_置換_未確認の繋ぎ目(l_最終パス, p_Isログ出力: true);
            _ = V_置換_未確認の繋ぎ目(l_scaffoldパス, p_Isログ出力: false);
            l_長さ不明の番号 = Get_ほかのkで直した後の番号(l_最終パス, p_結果.A_ほかのkのcontigパス群, p_結果.A_ほかのkのscaffoldパス群, l_長さ不明の番号, p_原入力, p_リード長 ?? 0);
            l_長さ不明の番号 = Get_両脇の余ったリードの道で埋めた後の番号(l_最終パス, l_長さ不明の番号, p_原入力);
            using (new StageTimer("flank-read-path-fill"))
            {
                l_長さ不明の番号 = Get_両脇のリードの道で埋めた後の番号(l_最終パス, l_長さ不明の番号, p_原入力, p_原入力.A_ライブラリ群, 0, メッセージID.両脇のリードの道でNの列を埋めた);
            }

            var l_ポリッシュ統計 = V_磨く(p_原入力, p_一時ディレクトリ, l_最終パス);
            V_削る_リードに無い端(l_最終パス, p_原入力, p_リード長 ?? 0, l_長さ不明の番号);
            using (new StageTimer("final-gfa"))
            {
                FinalGfaWriter.V_出力(l_最終パス, Path.Combine(p_一時ディレクトリ, Consts.最終の配列のGFAファイル名));
            }

            var l_継ぎ目の評価群 = Get_継ぎ目の評価群(p_原入力, p_一時ディレクトリ, l_最終パス);
            var l_閉鎖検証 = V_検証_環状閉鎖(p_原入力, l_最終パス);
            var l_支持検査 = V_検査_リード支持(p_原入力, l_最終パス);
            p_結果 = p_結果 with
            {
                A_整合性検査 = Get_最終整合性(p_原入力, p_結果.A_k長, l_最終パス, p_一時ディレクトリ)
            };
            var l_対照の名前群 = Get_分けた対照の名前群(l_最終パス, p_一時ディレクトリ);
            l_閉鎖検証 = [.. l_閉鎖検証.Where(x => !l_対照の名前群.Contains(x.A_配列ID))];
            V_分ける_短い配列(l_最終パス, p_一時ディレクトリ);
            V_書き出し_AGP(l_最終パス, l_長さ不明の番号, Path.ChangeExtension(l_最終パス, C_AGP拡張子));
            if (l_継ぎ目の評価群 is not null)
            {
                JunctionRiskEvaluator.V_書き出し_切った配列(l_最終パス, l_継ぎ目の評価群, Path.Combine(p_一時ディレクトリ, Consts.安全版ファイル名));
            }

            V_記録_出所(p_原入力, p_結果, l_最終パス, p_一時ディレクトリ, p_処理済み設定);
            V_出力_最終統計(p_一時ディレクトリ, l_最終パス);
            V_出力_完全性レポート(p_結果, p_原入力, l_最終パス, l_ポリッシュ統計, l_閉鎖検証, l_支持検査, p_一時ディレクトリ);
            return V_出力_まとめ(l_最終パス, l_継ぎ目の評価群?.Sum(static x => x.A_誤りの確率));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 出力済みの配列で、最後のギャップ文字より後ろの片の長さ
        /// </summary>
        /// <param name="p_出力">出力済みの配列</param>
        /// <returns>末尾の片の長さ (ギャップ文字が無ければ全体の長さ)</returns>
        private static int Get_末尾の片の長さ(StringBuilder p_出力)
        {
            var l_長さ = 0;
            while (l_長さ < p_出力.Length && !Util.Isギャップ文字(p_出力[p_出力.Length - 1 - l_長さ]))
            {
                l_長さ++;
            }

            return l_長さ;
        }

        /// <summary>
        /// 指定した位置から始まる片の長さ (次のギャップ文字の手前まで)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_始め">片の始まりの位置</param>
        /// <returns>先頭の片の長さ (ギャップ文字が無ければ末尾までの長さ)</returns>
        private static int Get_先頭の片の長さ(string p_配列, int p_始め)
        {
            var l_終わり = p_始め;
            while (l_終わり < p_配列.Length && !Util.Isギャップ文字(p_配列[l_終わり]))
            {
                l_終わり++;
            }

            return l_終わり - p_始め;
        }

        /// <summary>
        /// 出力済みの配列の末尾の片 (最後のギャップ文字より後ろ) の配列
        /// </summary>
        /// <param name="p_出力">出力済みの配列</param>
        /// <returns>末尾の片の配列</returns>
        private static string Get_末尾の片(StringBuilder p_出力)
        {
            var l_長さ = Get_末尾の片の長さ(p_出力);
            return p_出力.ToString(p_出力.Length - l_長さ, l_長さ);
        }

        /// <summary>
        /// 右の片の先頭が、左の片の末尾の配列の写しなら、右の片の先頭から読み飛ばす長さを返す<br/>
        /// 右の片の先頭 C_写しを探す長さ 塩基の中に種が 2 か所以上あるとき (縦列反復) は何もしない<br/>
        /// 左の片の末尾 C_写しを探す長さ 塩基の中に種 (右の片の先頭 C_写しを探す種の長さ 塩基) がちょうど 1 か所だけあり、そこから違いを許して同じ間の長さ ℓ を数えて、右の片の残りが種の長さ以上のときだけ ℓ を返す<br/>
        /// ℓ が左の片の末尾まで届いたときは、N を書かずに畳む (p_畳む を true にする)
        /// </summary>
        /// <param name="p_出力">出力済みの配列 (左の片は末尾の片)</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_右の始め">右の片の始まりの位置</param>
        /// <param name="p_畳む">ℓ が左の片の末尾まで届き、N を書かずに畳むなら true</param>
        /// <returns>読み飛ばす長さ、写しと判らなければ 0</returns>
        private static int Get_右の片の先頭の写しの長さ(StringBuilder p_出力, string p_配列, int p_右の始め, out bool p_畳む)
        {
            p_畳む = false;
            var l_左 = Get_末尾の片(p_出力);
            var l_右 = p_配列.Substring(p_右の始め, Get_先頭の片の長さ(p_配列, p_右の始め));
            if (l_左.Length < C_写しを探す種の長さ || l_右.Length < C_写しを探す種の長さ)
            {
                return 0;
            }

            var l_種 = l_右[..C_写しを探す種の長さ];
            if (!Is_ACGTのみ(l_種))
            {
                return 0;
            }

            if (Get_窓の出現数(l_右[..Math.Min(C_写しを探す長さ, l_右.Length)], l_種) >= 2)
            {
                return 0;
            }

            var l_窓の始め = Math.Max(0, l_左.Length - C_写しを探す長さ);
            var l_位置 = Get_窓で一意の位置(l_左[l_窓の始め..], l_種);
            if (l_位置 < 0)
            {
                return 0;
            }

            var l_左の始め = l_窓の始め + l_位置;
            var l_一致の長さ = Get_違いを許す一致の長さ(l_左, l_左の始め, l_右, 0, 1);
            if (l_右.Length - l_一致の長さ < C_写しを探す種の長さ)
            {
                return 0;
            }

            p_畳む = l_左の始め + l_一致の長さ == l_左.Length;
            return l_一致の長さ;
        }

        /// <summary>
        /// 2 つの配列を、指定した位置から同じ向きに 1 塩基ずつ比べ、一致の長さ ℓ を返す<br/>
        /// 違う塩基に当たったとき、それまでに許した違いが C_写しで許す違いの数 未満で、その直後の C_違いの後に要る一致の長さ 塩基がすべて一致するなら、その違いを許して数え続ける (片の端までの残りがそれより短ければ、残りがすべて一致すること。残りが 0 なら許さない)<br/>
        /// 満たさなければ、その違いの手前で止める (ℓ は最後に一致した塩基までの長さ)
        /// </summary>
        /// <param name="p_左">左の配列</param>
        /// <param name="p_左の始め">左の配列で比べ始める位置</param>
        /// <param name="p_右">右の配列</param>
        /// <param name="p_右の始め">右の配列で比べ始める位置</param>
        /// <param name="p_向き">比べる向き (1 は後ろ、-1 は前)</param>
        /// <returns>一致の長さ ℓ、比べ始めで一致しなければ 0</returns>
        private static int Get_違いを許す一致の長さ(string p_左, int p_左の始め, string p_右, int p_右の始め, int p_向き)
        {
            var l_一致の長さ = 0;
            var l_違いの数 = 0;
            var l_左 = p_左の始め;
            var l_右 = p_右の始め;
            while (Is_範囲内(p_左, l_左) && Is_範囲内(p_右, l_右))
            {
                if (p_左[l_左] == p_右[l_右])
                {
                    l_一致の長さ = ((l_左 - p_左の始め) * p_向き) + 1;
                }
                else if (l_違いの数 < C_写しで許す違いの数 && Is_違いの後が一致(p_左, l_左 + p_向き, p_右, l_右 + p_向き, p_向き))
                {
                    l_違いの数++;
                }
                else
                {
                    break;
                }

                l_左 += p_向き;
                l_右 += p_向き;
            }

            return l_一致の長さ;
        }

        /// <summary>
        /// 違いの直後から、C_違いの後に要る一致の長さ 塩基 (片の端で尽きれば残り全部) が一致するか
        /// </summary>
        /// <param name="p_左">左の配列</param>
        /// <param name="p_左の始め">左の配列で、違いの直後の位置</param>
        /// <param name="p_右">右の配列</param>
        /// <param name="p_右の始め">右の配列で、違いの直後の位置</param>
        /// <param name="p_向き">比べる向き (1 は後ろ、-1 は前)</param>
        /// <returns>一致するなら true (比べられる塩基が 0 個なら false)</returns>
        private static bool Is_違いの後が一致(string p_左, int p_左の始め, string p_右, int p_右の始め, int p_向き)
        {
            var l_数 = 0;
            while (l_数 < C_違いの後に要る一致の長さ && Is_範囲内(p_左, p_左の始め + (p_向き * l_数)) && Is_範囲内(p_右, p_右の始め + (p_向き * l_数)))
            {
                if (p_左[p_左の始め + (p_向き * l_数)] != p_右[p_右の始め + (p_向き * l_数)])
                {
                    return false;
                }

                l_数++;
            }

            return l_数 > 0;
        }

        /// <summary>
        /// 位置が配列の中にあるか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">位置</param>
        /// <returns>中にあれば true</returns>
        private static bool Is_範囲内(string p_配列, int p_位置)
        {
            return p_位置 >= 0 && p_位置 < p_配列.Length;
        }

        /// <summary>
        /// 窓の中に種がちょうど 1 か所だけ出てくるとき、その位置を返す (重なる出現も数える)
        /// </summary>
        /// <param name="p_窓">探す範囲</param>
        /// <param name="p_種">探す配列</param>
        /// <returns>窓の中の位置、出現が 1 か所でなければ -1</returns>
        private static int Get_窓で一意の位置(string p_窓, string p_種)
        {
            var l_位置 = -1;
            var l_数 = 0;
            for (var l_種の位置 = 0; l_種の位置 + p_種.Length <= p_窓.Length; l_種の位置++)
            {
                if (string.CompareOrdinal(p_窓, l_種の位置, p_種, 0, p_種.Length) == 0)
                {
                    l_位置 = l_種の位置;
                    l_数++;
                }
            }

            return l_数 == 1 ? l_位置 : -1;
        }

        /// <summary>
        /// 窓の中に種が出てくる数 (重なる出現も数える)
        /// </summary>
        /// <param name="p_窓">探す範囲</param>
        /// <param name="p_種">探す配列</param>
        /// <returns>出現数</returns>
        private static int Get_窓の出現数(string p_窓, string p_種)
        {
            var l_数 = 0;
            for (var l_種の位置 = 0; l_種の位置 + p_種.Length <= p_窓.Length; l_種の位置++)
            {
                if (string.CompareOrdinal(p_窓, l_種の位置, p_種, 0, p_種.Length) == 0)
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 配列が A・C・G・T だけからなるか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>A・C・G・T だけなら true</returns>
        private static bool Is_ACGTのみ(string p_配列)
        {
            return p_配列.All(x => x is 'A' or 'C' or 'G' or 'T');
        }

        /// <summary>
        /// 配列の端どうしを、跨ぐリード 2 本以上で繋ぐ<br/>
        /// 繋いだ数が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_リードパス群">生リードのパス</param>
        /// <returns>算出した一意の出現数、索引が作れなければ 0</returns>
        private static int V_繋ぐ_リードで跨げる端(string p_最終パス, int p_リード長, IEnumerable<string> p_リードパス群)
        {
            if (RepeatRMerVerifier.Get_リード索引(p_リードパス群) is not { } l_索引)
            {
                return 0;
            }

            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_一意の出現数 = Scaffolder.Get_一意の出現数(l_索引, l_配列群.Select(x => x.A_配列));
            var l_繋いだ配列群 = ReadEndJoiner.Get_繋いだ配列群(l_配列群, l_索引, p_リード長, l_一意の出現数, out var l_候補数, out var l_繋いだ数);
            if (l_繋いだ数 >= 1)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.リードで端を繋いだ, l_候補数, l_繋いだ数, l_配列群.Count, l_繋いだ配列群.Count);
            return l_一意の出現数;
        }

        /// <summary>
        /// 間引く前の全リードのうち、配列の端に触れるものだけで、もう一度端をつなぐ<br/>
        /// 間引いたときだけ行う。繋いだ数が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_原入力">間引く前のライブラリ群と採用割合を保持した設定</param>
        /// <param name="p_一意の出現数">間引いたリードから算出した一意の出現数</param>
        /// <returns>端に触れるリードの索引と、そのリードでの一意の出現数の目安、間引いていないか端に触れるリードが無ければ null</returns>
        internal static (ReadMinimizerIndex A_索引, int A_一意の出現数)? V_繋ぐ_余ったリードで端(string p_最終パス, int p_リード長, Parameters p_原入力, int p_一意の出現数)
        {
            var l_採用割合 = p_原入力.A_間引きの採用割合;
            if (p_原入力.A_間引き前ライブラリ群.Count == 0 || l_採用割合 <= 0 || l_採用割合 >= 1 || p_一意の出現数 <= 0)
            {
                return null;
            }

            using var l_計測 = new StageTimer("read-join-surplus");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_種集合 = Get_端の種集合(l_配列群.Where(x => x.A_配列.Length >= C_端つなぎの最短長 && !Util.Is環状の名前(x.A_ID)).Select(x => x.A_配列));
            if (l_種集合.Count == 0)
            {
                return null;
            }

            string[] l_パス群 = [.. p_原入力.A_間引き前ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード }).Where(static x => !string.IsNullOrWhiteSpace(x))];
            var l_ファイルごと = new List<string>[l_パス群.Length];
            _ = Parallel.For(0, l_パス群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, x => l_ファイルごと[x] = Get_端に触れるリード(l_種集合, FastqReader.Get_生リード列(l_パス群[x])));
            List<string> l_端リード群 = [.. l_ファイルごと.SelectMany(static x => x)];
            if (l_端リード群.Count == 0)
            {
                return null;
            }

            var l_索引 = ReadMinimizerIndex.V_構築(() => l_端リード群);
            var l_目安 = (int)Math.Round(p_一意の出現数 / l_採用割合);
            var l_繋いだ配列群 = ReadEndJoiner.Get_繋いだ配列群(l_配列群, l_索引, p_リード長, l_目安, out var l_候補数, out var l_繋いだ数, p_要るリード数: C_余りで要るリード数);
            if (l_繋いだ数 >= 1)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.余ったリードで端を繋いだ, l_端リード群.Count, l_候補数, l_繋いだ数, l_配列群.Count, l_繋いだ配列群.Count);
            return (l_索引, l_目安);
        }

        /// <summary>
        /// 配列の端を、端の手前の錨を含むリードの続きの合意で伸ばす<br/>
        /// 伸ばした端が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_リードパス群">生リードのパス</param>
        /// <param name="p_一意の出現数">一意な配列がリードに出てくる数の目安</param>
        private static void V_伸ばす_端(string p_最終パス, int p_リード長, IEnumerable<string> p_リードパス群, int p_一意の出現数)
        {
            using var l_計測 = new StageTimer("end-extension");
            if (RepeatRMerVerifier.Get_リード索引(p_リードパス群) is { } l_索引)
            {
                V_伸ばす_端(p_最終パス, p_リード長, l_索引, p_一意の出現数, メッセージID.端をリードで伸ばした);
            }
        }

        /// <summary>
        /// 配列の端を、索引のリードの続きの合意で伸ばす<br/>
        /// 伸ばした端が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_一意の出現数">一意な配列が索引のリードに出てくる数の目安</param>
        /// <param name="p_知らせ">伸ばした端の数と塩基数を出すメッセージ</param>
        private static void V_伸ばす_端(string p_最終パス, int p_リード長, ReadMinimizerIndex p_索引, int p_一意の出現数, メッセージID p_知らせ)
        {
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_伸ばした配列群 = ReadEndExtender.Get_伸ばした配列群(l_配列群, p_索引, p_リード長, p_一意の出現数, out var l_伸ばした端の数, out var l_伸ばした塩基数);
            if (l_伸ばした端の数 >= 1)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_伸ばした配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }

                Logger.V_出力(p_知らせ, l_伸ばした端の数, l_伸ばした塩基数);
            }
        }

        /// <summary>
        /// 最終配列の端どうしが互いにただ 1 つの相手と短く完全に重なり、重なりを越えて別の配列へ続くリードが無い組を、重なりを畳んで繋ぐ (EndOverlapJoiner)。繋いだときだけ同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リードパス群">リードのパス</param>
        private static void V_畳む_端の重なり(string p_最終パス, IEnumerable<string> p_リードパス群)
        {
            using var l_計測 = new StageTimer("end-overlap-join");
            if (RepeatRMerVerifier.Get_リード索引(p_リードパス群) is not { } l_索引)
            {
                return;
            }

            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_最短長 = EndOverlapJoiner.Get_重なりの最短長(l_配列群);
            if (l_最短長 > EndOverlapJoiner.C_重なりの最短長)
            {
                Logger.V_出力(メッセージID.端の重なりの最短長を伸ばした, EndOverlapJoiner.C_重なりの最短長, l_最短長);
            }

            var l_繋いだ配列群 = EndOverlapJoiner.Get_繋いだ配列群(l_配列群, l_索引, out var l_候補数, out var l_長くて調べない数, out var l_続くリードで除いた数, out var l_繋いだ数, l_最短長);
            Logger.V_出力(メッセージID.端の重なりで繋いだ, l_候補数, l_繋いだ数, l_長くて調べない数, l_続くリードで除いた数, l_配列群.Count, l_繋いだ配列群.Count);
            if (l_繋いだ数 == 0)
            {
                return;
            }

            using var l_書き込み = new FastaWriter(p_最終パス);
            foreach (var (l_ID, l_配列) in l_繋いだ配列群)
            {
                l_書き込み.V_書き込み(l_ID, l_配列);
            }
        }

        /// <summary>
        /// 最終配列の継ぎ目 (未確認の繋ぎ目の印と N の連続) を、両側を跨ぐリードの品質を見た多数決で埋める<br/>
        /// リードは、間引いたときは間引く前の全リードを使う<br/>
        /// 埋めた継ぎ目が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_原入力">ライブラリ群 (間引いたときは間引く前のものも) と Phred オフセットを保持した設定</param>
        private static void V_埋める_リードの合意で継ぎ目(string p_最終パス, Parameters p_原入力)
        {
            using var l_計測 = new StageTimer("junction-consensus");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_ライブラリ群 = p_原入力.A_間引き前ライブラリ群.Count > 0 ? p_原入力.A_間引き前ライブラリ群 : p_原入力.A_ライブラリ群;
            var l_埋めた配列群 = JunctionConsensusFiller.Get_埋めた配列群(l_配列群, Get_ファイルごとの品質付きリード列(l_ライブラリ群, p_原入力), out var l_統計);
            if (l_統計.A_対象数 == 0)
            {
                return;
            }

            if (l_統計.A_埋めた数 + l_統計.A_長さを決めた数 >= 1)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_埋めた配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.継ぎ目をリードの合意で埋めた, l_統計.A_対象数, l_統計.A_埋めた数, l_統計.A_跨ぐリード無し数, l_統計.A_票が足りない数, l_統計.A_票が割れた数, l_統計.A_合意が弱い数, l_統計.A_縦列反復数, l_統計.A_食い違い数, l_統計.A_片が収まる数, l_統計.A_長さを決めた数);
        }

        /// <summary>
        /// 最終配列を、ほかの k の contig の配列で、リードに確かめて直す<br/>
        /// 残った N の列を contig で埋め (OtherKGapFiller)、両脇の片が完全に重なる N の列を畳み (OverlapGapFolder)、<br/>
        /// そのあと錨の間の長さが食い違う区間を contig と scaffold の形に差し替える (OtherKRepeatReplacer)<br/>
        /// ほかの k の contig が無いときは、リードだけで確かめる段 (ReadGraphGapFiller・OverlapGapFolder・TandemCopyAdder) だけを通す<br/>
        /// リード長が分からないとき、リードの索引が使えないときは何もしない。変えたときだけ同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_ほかのkのcontigパス群">マルチ k で採用しなかった k の contig の FASTA パス</param>
        /// <param name="p_ほかのkのscaffoldパス群">マルチ k で採用しなかった k の scaffold の FASTA パス</param>
        /// <param name="p_長さ不明の番号">配列名ごとの、長さ不明のギャップの N の列の番号 (埋める前)</param>
        /// <param name="p_原入力">リードのパスを保持した設定</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        /// <returns>配列名ごとの、長さ不明のギャップの N の列の番号 (埋めた後)</returns>
        private static Dictionary<string, HashSet<int>> Get_ほかのkで直した後の番号(string p_最終パス, IReadOnlyList<string> p_ほかのkのcontigパス群, IReadOnlyList<string> p_ほかのkのscaffoldパス群, Dictionary<string, HashSet<int>> p_長さ不明の番号, Parameters p_原入力, int p_リード長)
        {
            var l_パス群 = p_ほかのkのcontigパス群.Where(File.Exists).ToList();
            if (p_リード長 <= 0 || !File.Exists(p_最終パス) || RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(p_原入力)) is not { } l_索引)
            {
                return p_長さ不明の番号;
            }

            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_ほかのk = l_パス群.SelectMany(FastaReader.Get_全エントリ).Select(static x => x.A_配列.ToUpperInvariant()).ToList();
            var l_長さ不明の番号 = p_長さ不明の番号;
            var l_Is変えた = false;
            if (l_ほかのk.Count > 0 && l_配列群.Any(static x => x.A_配列.Contains(Consts.塩基コード.N)))
            {
                ほかのkで埋めた統計 l_統計;
                Dictionary<string, HashSet<int>> l_埋めた番号;
                using (new StageTimer("other-k-gap-fill"))
                {
                    l_配列群 = OtherKGapFiller.Get_埋めた配列群(l_配列群, l_ほかのk, l_索引, p_リード長, out l_統計, out l_埋めた番号);
                }

                Logger.V_出力(メッセージID.ほかのkでNの列を埋めた, l_統計.A_対象数, l_統計.A_埋めた数, l_統計.A_錨が取れない数, l_統計.A_反復の端の数, l_統計.A_ほかのkに無い数, l_統計.A_リードに無い数);
                if (l_統計.A_埋めた数 > 0)
                {
                    l_長さ不明の番号 = Get_埋めた後の長さ不明の番号(p_長さ不明の番号, l_埋めた番号);
                    l_Is変えた = true;
                }
            }

            if (l_ほかのk.Count > 0 && l_配列群.Any(static x => x.A_配列.Contains(Consts.塩基コード.N)))
            {
                深い錨で繋いだ統計 l_繋いだ統計;
                Dictionary<string, HashSet<int>> l_繋いだ番号;
                using (new StageTimer("other-k-deep-gap-bridge"))
                {
                    l_配列群 = OtherKDeepGapBridger.Get_繋いだ配列群(l_配列群, l_ほかのk, l_索引, p_リード長, out l_繋いだ統計, out l_繋いだ番号);
                }

                Logger.V_出力(メッセージID.深い錨でNの列を繋いだ, l_繋いだ統計.A_対象数, l_繋いだ統計.A_繋いだ数, l_繋いだ統計.A_畳んだ数, l_繋いだ統計.A_決まらない数, l_繋いだ統計.A_リードで確かめられない数);
                if (l_繋いだ統計.A_繋いだ数 > 0)
                {
                    l_長さ不明の番号 = Get_埋めた後の長さ不明の番号(l_長さ不明の番号, l_繋いだ番号);
                    l_Is変えた = true;
                }
            }

            if (l_配列群.Any(static x => x.A_配列.Contains(Consts.塩基コード.N)))
            {
                リードの道で埋めた統計 l_道の統計;
                Dictionary<string, HashSet<int>> l_道で埋めた番号;
                using (new StageTimer("read-graph-gap-fill"))
                {
                    l_配列群 = ReadGraphGapFiller.Get_埋めた配列群(l_配列群, l_索引, p_リード長, out l_道の統計, out l_道で埋めた番号);
                }

                Logger.V_出力(メッセージID.リードの道でNの列を埋めた, string.Join(C_k長の区切り, l_道の統計.A_k長群), l_道の統計.A_対象数, l_道の統計.A_埋めた数, l_道の統計.A_畳んだ数, l_道の統計.A_小さいkで埋めた数, l_道の統計.A_片が短い数, l_道の統計.A_端がリードに無い数, l_道の統計.A_道が無い数, l_道の統計.A_道が決まらない数, l_道の統計.A_畳む形を確かめられない数, l_道の統計.A_錨から錨までを確かめられない数, l_道の統計.A_窓で選んだ数);
                if (l_道の統計.A_埋めた数 > 0)
                {
                    l_長さ不明の番号 = Get_埋めた後の長さ不明の番号(l_長さ不明の番号, l_道で埋めた番号);
                    l_Is変えた = true;
                }
            }

            if (l_配列群.Any(static x => x.A_配列.Contains(Consts.塩基コード.N)))
            {
                Nの列を畳んだ統計 l_畳んだ統計;
                Dictionary<string, HashSet<int>> l_畳んだ番号;
                using (new StageTimer("overlap-gap-fold"))
                {
                    l_配列群 = OverlapGapFolder.Get_畳んだ配列群(l_配列群, l_索引, p_リード長, out l_畳んだ統計, out l_畳んだ番号);
                }

                Logger.V_出力(メッセージID.重なりでNの列を畳んだ, l_畳んだ統計.A_対象数, l_畳んだ統計.A_畳んだ数, l_畳んだ統計.A_片が短い数, l_畳んだ統計.A_重なりが無い数, l_畳んだ統計.A_反復の端の数, l_畳んだ統計.A_リードに無い数, l_畳んだ統計.A_決まらない数);
                if (l_畳んだ統計.A_畳んだ数 > 0)
                {
                    l_長さ不明の番号 = Get_埋めた後の長さ不明の番号(l_長さ不明の番号, l_畳んだ番号);
                    l_Is変えた = true;
                }
            }

            var l_差し替えた統計 = new ほかのkで差し替えた統計();
            if (l_ほかのk.Count > 0)
            {
                using var l_計時 = new StageTimer("other-k-repeat-replace");
                var l_ほかのkのscaffold = p_ほかのkのscaffoldパス群.Where(File.Exists).SelectMany(FastaReader.Get_全エントリ).Select(static x => x.A_配列.ToUpperInvariant());
                l_配列群 = OtherKRepeatReplacer.Get_差し替えた配列群(l_配列群, [.. l_ほかのk, .. l_ほかのkのscaffold], l_索引, p_リード長, out l_差し替えた統計);
            }

            縦の反復に写しを足した統計 l_写しの統計;
            using (new StageTimer("tandem-copy-add"))
            {
                l_配列群 = TandemCopyAdder.Get_写しを足した配列群(l_配列群, l_索引, p_リード長, out l_写しの統計);
            }

            Logger.V_出力(メッセージID.ほかのkで差し替えた, l_差し替えた統計.A_対象数, l_差し替えた統計.A_差し替えた数, l_差し替えた統計.A_片が短い数, l_差し替えた統計.A_骨格がリードにある数, l_差し替えた統計.A_決まらない数, l_差し替えた統計.A_錨を確かめられない数, l_差し替えた統計.A_窓で選んだ数);
            Logger.V_出力(メッセージID.縦の反復に写しを足した, l_写しの統計.A_反復の数, l_写しの統計.A_足した数, l_写しの統計.A_足した長さ, l_写しの統計.A_候補の数, l_写しの統計.A_写しが少ない数, l_写しの統計.A_位相がそろう数, l_写しの統計.A_単純な配列の数, l_写しの統計.A_片が短い数, l_写しの統計.A_決まらない数, l_写しの統計.A_近すぎる数);
            if (!l_Is変えた && l_差し替えた統計.A_差し替えた数 == 0 && l_写しの統計.A_足した数 == 0)
            {
                return p_長さ不明の番号;
            }

            using (var l_書き込み = new FastaWriter(p_最終パス))
            {
                foreach (var (l_ID, l_配列) in l_配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            return l_長さ不明の番号;
        }

        /// <summary>
        /// 最後まで残った N の列を、両脇に触れるリードとその相方の k-mer の道で埋める<br/>
        /// 変えたときだけ同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_長さ不明の番号">配列名ごとの、長さ不明のギャップの N の列の番号 (埋める前)</param>
        /// <param name="p_原入力">Phred オフセットを保持した設定</param>
        /// <param name="p_ライブラリ群">読むライブラリ群</param>
        /// <param name="p_出現数の下限">1 以上なら、この数以上出る k-mer の道だけで埋める (FlankReadPathFiller)</param>
        /// <param name="p_知らせ">埋めた結果を出すメッセージ</param>
        /// <returns>配列名ごとの、長さ不明のギャップの N の列の番号 (埋めた後)</returns>
        private static Dictionary<string, HashSet<int>> Get_両脇のリードの道で埋めた後の番号(string p_最終パス, Dictionary<string, HashSet<int>> p_長さ不明の番号, Parameters p_原入力, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_出現数の下限, メッセージID p_知らせ)
        {
            if (!File.Exists(p_最終パス))
            {
                return p_長さ不明の番号;
            }

            var l_埋めた配列群 = FlankReadPathFiller.Get_埋めた配列群(FastaReader.Get_全エントリ(p_最終パス), () => Get_品質付きペア列(p_原入力, p_ライブラリ群), out var l_統計, out var l_残る列の数, p_出現数の下限);
            if (l_統計.A_対象数 == 0)
            {
                return p_長さ不明の番号;
            }

            Logger.V_出力(p_知らせ, l_統計.A_対象数, l_統計.A_埋めた数, l_統計.A_一部を埋めた数, l_統計.A_道が無い数, l_統計.A_道が多い数, l_統計.A_食い違う数, l_統計.A_確かな塩基だけの数);
            if (l_統計.A_埋めた数 + l_統計.A_一部を埋めた数 + l_統計.A_確かな塩基だけの数 == 0)
            {
                return p_長さ不明の番号;
            }

            using (var l_書き込み = new FastaWriter(p_最終パス))
            {
                foreach (var (l_ID, l_配列) in l_埋めた配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            var l_名前ごとの列の数 = l_残る列の数.ToDictionary(static x => Util.Get_配列名(x.Key), static x => x.Value);
            return p_長さ不明の番号.ToDictionary(static x => x.Key, x => l_名前ごとの列の数.TryGetValue(x.Key, out var l_列の数) ? FlankReadPathFiller.Get_変えた後の番号(x.Value, l_列の数) : x.Value);
        }

        /// <summary>
        /// 残った N の列を、間引く前の全リードのうち両脇に触れるものの道で埋める<br/>
        /// 間引いたときだけ行う。続く k-mer は、間引いた深さでの 1 回に当たる数より少なければ使わない
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_長さ不明の番号">配列名ごとの、長さ不明のギャップの N の列の番号 (埋める前)</param>
        /// <param name="p_原入力">間引く前のライブラリ群と採用割合を保持した設定</param>
        /// <returns>配列名ごとの、長さ不明のギャップの N の列の番号 (埋めた後)</returns>
        internal static Dictionary<string, HashSet<int>> Get_両脇の余ったリードの道で埋めた後の番号(string p_最終パス, Dictionary<string, HashSet<int>> p_長さ不明の番号, Parameters p_原入力)
        {
            var l_採用割合 = p_原入力.A_間引きの採用割合;
            if (p_原入力.A_間引き前ライブラリ群.Count == 0 || l_採用割合 <= 0 || l_採用割合 >= 1)
            {
                return p_長さ不明の番号;
            }

            using var l_計測 = new StageTimer("flank-read-path-fill-surplus");
            return Get_両脇のリードの道で埋めた後の番号(p_最終パス, p_長さ不明の番号, p_原入力, p_原入力.A_間引き前ライブラリ群, Get_余ったリードでの出現数の下限(l_採用割合), メッセージID.両脇の余ったリードの道でNの列を埋めた);
        }

        /// <summary>
        /// 間引く前の全リードで、道に使う k-mer の出現数の下限を求める
        /// </summary>
        /// <param name="p_採用割合">間引きで採ったリードの割合 (0 より大きく 1 以下)</param>
        /// <returns>間引いた深さでの 1 回に当たる数 (切り上げ) と、決まった下限の大きいほう</returns>
        internal static int Get_余ったリードでの出現数の下限(double p_採用割合)
        {
            return Math.Max(C_余りで要るリード数, (int)Math.Ceiling(1D / p_採用割合));
        }

        /// <summary>
        /// ライブラリ群のリードを、組ごとに配列と Phred 値で順に流す (順リードと逆リードのファイルは、まとまりごとに並べて読む)
        /// </summary>
        /// <param name="p_原入力">Phred オフセットを保持した設定</param>
        /// <param name="p_ライブラリ群">流すライブラリ群 (Phred オフセットの番号と同じ並び)</param>
        /// <returns>順リードと逆リード (無ければ空) の配列と Phred 値</returns>
        private static IEnumerable<(string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質)> Get_品質付きペア列(Parameters p_原入力, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            var l_並列設定 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
            for (var l_ライブラリの番号 = 0; l_ライブラリの番号 < p_ライブラリ群.Count; l_ライブラリの番号++)
            {
                var l_オフセット = p_原入力.Get_Phredオフセット(l_ライブラリの番号);
                var (l_順リード, l_逆リード) = p_ライブラリ群[l_ライブラリの番号];
                using var l_順の読み込み = new FastqReader(l_順リード);
                using var l_逆の読み込み = string.IsNullOrWhiteSpace(l_逆リード) ? null : new FastqReader(l_逆リード);
                List<(string A_配列, byte[] A_品質)> l_順のまとまり = [];
                List<(string A_配列, byte[] A_品質)> l_逆のまとまり = [];
                do
                {
                    Parallel.Invoke(l_並列設定, () => V_読む_まとまり(l_順の読み込み, l_オフセット, l_順のまとまり), () => V_読む_まとまり(l_逆の読み込み, l_オフセット, l_逆のまとまり));
                    for (var l_番号 = 0; l_番号 < l_順のまとまり.Count; l_番号++)
                    {
                        var (l_逆, l_逆の品質) = l_番号 < l_逆のまとまり.Count ? l_逆のまとまり[l_番号] : (string.Empty, []);
                        yield return (l_順のまとまり[l_番号].A_配列, l_順のまとまり[l_番号].A_品質, l_逆, l_逆の品質);
                    }
                }
                while (l_順のまとまり.Count == C_並べて読むまとまりの大きさ);
            }
        }

        /// <summary>
        /// ファイルの続きから、1 まとまりのリードを配列と Phred 値で読む
        /// </summary>
        /// <param name="p_読み込み">読み手、無ければ null</param>
        /// <param name="p_オフセット">Phred オフセット</param>
        /// <param name="p_まとまり">読んだリードを入れる先 (空にしてから入れる)</param>
        private static void V_読む_まとまり(FastqReader? p_読み込み, int p_オフセット, List<(string A_配列, byte[] A_品質)> p_まとまり)
        {
            p_まとまり.Clear();
            while (p_まとまり.Count < C_並べて読むまとまりの大きさ && p_読み込み?.Has続き() == true)
            {
                var (_, l_配列, l_品質) = p_読み込み.Get_次のレコード();
                p_まとまり.Add((l_配列, Get_Phred値(l_品質, p_オフセット)));
            }
        }

        /// <summary>
        /// 品質の文字列を Phred 値にする
        /// </summary>
        /// <param name="p_品質">品質の文字列</param>
        /// <param name="p_オフセット">Phred オフセット</param>
        /// <returns>Phred 値</returns>
        private static byte[] Get_Phred値(string p_品質, int p_オフセット)
        {
            var l_値 = new byte[p_品質.Length];
            var l_位置 = 0;
            if (Ascii.FromUtf16(p_品質, l_値, out _) == OperationStatus.Done)
            {
                var l_引く値 = new Vector<byte>((byte)p_オフセット);
                for (; l_位置 <= l_値.Length - Vector<byte>.Count; l_位置 += Vector<byte>.Count)
                {
                    var l_並び = new Vector<byte>(l_値, l_位置);
                    (Vector.Max(l_並び, l_引く値) - l_引く値).CopyTo(l_値, l_位置);
                }
            }

            for (; l_位置 < l_値.Length; l_位置++)
            {
                l_値[l_位置] = (byte)Math.Max(0, p_品質[l_位置] - p_オフセット);
            }

            return l_値;
        }

        /// <summary>
        /// 一部の N の列を埋めたあとの、配列名ごとの長さ不明のギャップの N の列の番号を求める<br/>
        /// 埋めた番号は FASTA の ID 行ごとなので、配列名 (Get_配列名) に揃えてから OtherKGapFiller.Get_埋めた後の番号 で詰める
        /// </summary>
        /// <param name="p_長さ不明の番号">配列名ごとの、長さ不明のギャップの N の列の番号 (埋める前)</param>
        /// <param name="p_埋めた番号">FASTA の ID 行ごとの、埋めた N の列の番号 (埋める前の配列での番号)</param>
        /// <returns>配列名ごとの、長さ不明のギャップの N の列の番号 (埋めた後)</returns>
        internal static Dictionary<string, HashSet<int>> Get_埋めた後の長さ不明の番号(Dictionary<string, HashSet<int>> p_長さ不明の番号, Dictionary<string, HashSet<int>> p_埋めた番号)
        {
            var l_名前ごとの埋めた番号 = p_埋めた番号.ToDictionary(static x => Util.Get_配列名(x.Key), static x => x.Value);
            return p_長さ不明の番号.ToDictionary(static x => x.Key, x => l_名前ごとの埋めた番号.TryGetValue(x.Key, out var l_埋めた) ? OtherKGapFiller.Get_埋めた後の番号(x.Value, l_埋めた) : x.Value);
        }

        /// <summary>
        /// ライブラリ群のファイルごとに、リードを配列・品質・そのライブラリの Phred オフセットの組で順に流す関数を作る
        /// </summary>
        /// <param name="p_ライブラリ群">ライブラリごとのリードのパス (逆リードが無ければ空)</param>
        /// <param name="p_原入力">Phred オフセットを保持した設定</param>
        /// <returns>ファイルごとの、リードの配列・品質・Phred オフセットを流す関数 (ライブラリの順、順リード・逆リードの順)</returns>
        private static List<Func<IEnumerable<(string A_配列, string A_品質, int A_Phredオフセット)>>> Get_ファイルごとの品質付きリード列(IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, Parameters p_原入力)
        {
            return [.. p_ライブラリ群.SelectMany((x, i) => new[] { x.A_順リード, x.A_逆リード }.Where(static y => !string.IsNullOrWhiteSpace(y)).Select(y => (Func<IEnumerable<(string A_配列, string A_品質, int A_Phredオフセット)>>)(() => Get_品質付きリード列(y, p_原入力.Get_Phredオフセット(i)))))];
        }

        /// <summary>
        /// 1 つのファイルのリードを、配列・品質・Phred オフセットの組で順に流す
        /// </summary>
        /// <param name="p_パス">リードのパス</param>
        /// <param name="p_オフセット">Phred オフセット</param>
        /// <returns>リードの配列・品質・Phred オフセット</returns>
        private static IEnumerable<(string A_配列, string A_品質, int A_Phredオフセット)> Get_品質付きリード列(string p_パス, int p_オフセット)
        {
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                var (_, l_配列, l_品質) = l_読み込み.Get_次のレコード();
                yield return (l_配列, l_品質, p_オフセット);
            }
        }

        /// <summary>
        /// ロングリードがあれば、最終配列に当てて互いに一意な端の組 (橋) を決め、間を重なりか組み立てグラフの経路で埋めて繋ぐ<br/>
        /// 橋と埋め方は TSV とログに出す。配列の数が減ったときだけ、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_原入力">ロングリードのパスを保持した設定</param>
        /// <param name="p_出力ディレクトリ">TSV の出力先 (組み立てグラフの GFA もここから読む)</param>
        /// <param name="p_k長">選ばれた k (経路を探す k-mer の長さ)</param>
        private static void V_繋ぐ_ロングリードの橋(string p_最終パス, Parameters p_原入力, string p_出力ディレクトリ, int p_k長)
        {
            if (p_原入力.A_ロングリードのパス群.Count == 0)
            {
                return;
            }

            using var l_計測 = new StageTimer("long-read-bridge");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_橋群 = LongReadBridger.Get_決めた橋(l_配列群, FastqReader.Get_生リード列([.. p_原入力.A_ロングリードのパス群]), true, out var l_統計, out var l_区間群);
            var l_パス = Path.Combine(p_出力ディレクトリ, Consts.ロングリードの橋ファイル名);
            Logger.V_出力(メッセージID.ロングリードの橋を決めた, l_統計.A_リード数, l_統計.A_当たり数, l_統計.A_錨数, l_統計.A_多コピーの錨数, l_統計.A_候補数, l_統計.A_橋数, l_パス);
            var l_GFAパス = Path.Combine(p_出力ディレクトリ, Consts.GFAファイル名);
            var l_材料 = File.Exists(l_GFAパス) ? Get_GFAの短いsegment群(l_GFAパス) : null;
            var l_繋いだ配列群 = LongReadBridger.Get_繋いだ配列群(l_配列群, l_橋群, l_材料, l_区間群, Get_短いリードの確かめ(p_原入力, l_配列群), p_k長, out var l_繋ぎ方群, out var l_繋ぎ統計);
            LongReadBridger.V_書き出し_橋(l_パス, l_配列群, l_橋群, l_繋ぎ方群);
            if (!l_繋いだ配列群.SequenceEqual(l_配列群))
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.ロングリードの橋で繋いだ, l_繋ぎ統計.A_重なりで畳んだ数, l_繋ぎ統計.A_経路で埋めた数, l_繋ぎ統計.A_ロングリードで選んだ数, l_繋ぎ統計.A_決まらなかった数, l_繋ぎ統計.A_前の本数, l_繋ぎ統計.A_後の本数, l_繋ぎ統計.A_直した塩基数, l_繋ぎ統計.A_環状にした数);
        }

        /// <summary>
        /// 直す塩基を中心にした k-mer が、短いリードに一意な配列の出現数の目安の C_直す塩基の確かめに要る出現数の比 倍以上で出るかを判定する関数を作る<br/>
        /// リードの索引が使えなければ null (直さない)
        /// </summary>
        /// <param name="p_原入力">ライブラリ群を保持した設定</param>
        /// <param name="p_配列群">最終配列 (一意な配列の出現数の目安を測る)</param>
        /// <returns>判定する関数、使えなければ null</returns>
        private static Func<string, bool>? Get_短いリードの確かめ(Parameters p_原入力, IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            if (RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(p_原入力)) is not { } l_索引)
            {
                return null;
            }

            var l_一意の出現数 = Scaffolder.Get_一意の出現数(l_索引, p_配列群.Select(x => x.A_配列));
            if (l_一意の出現数 <= 0)
            {
                return null;
            }

            var l_下限 = (int)Math.Ceiling(C_直す塩基の確かめに要る出現数の比 * l_一意の出現数);
            return x => l_索引.Get_出現数(x, l_下限) >= l_下限;
        }

        /// <summary>
        /// GFA の S 行のうち、長さが LongReadBridger.C_材料にするsegmentの長さの上限 未満の配列を流す
        /// </summary>
        /// <param name="p_GFAパス">GFA のパス</param>
        /// <returns>segment の配列</returns>
        private static IEnumerable<string> Get_GFAの短いsegment群(string p_GFAパス)
        {
            foreach (var l_行 in File.ReadLines(p_GFAパス))
            {
                if (!l_行.StartsWith(C_GFAのS行の頭, StringComparison.Ordinal))
                {
                    continue;
                }

                var l_列 = l_行.Split('\t', 4);
                if (l_列.Length >= 3 && l_列[2].Length < LongReadBridger.C_材料にするsegmentの長さの上限)
                {
                    yield return l_列[2];
                }
            }
        }

        /// <summary>
        /// ペアで端どうしの相手を決め、間を局所組み立てで埋めて繋ぐ。埋まらなくても票が多ければ未確認の繋ぎ目で繋ぐ<br/>
        /// 反復の端と見なした辺は、ほかの k の contig が両端の一意な錨の間を繋げば、その配列で繋ぐ<br/>
        /// ライブラリは間引く前の群があればそれ、無ければ間引かないライブラリ群を使う<br/>
        /// 配列の数が減ったときだけ、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_原入力">ライブラリ群を保持した設定</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        /// <param name="p_ほかのkのcontigパス群">マルチ k で採用しなかった k の contig の FASTA パス</param>
        private static void V_繋ぐ_ペアで橋渡し(string p_最終パス, Parameters p_原入力, int p_リード長, IReadOnlyList<string> p_ほかのkのcontigパス群)
        {
            var l_ライブラリ群 = p_原入力.A_間引き前ライブラリ群.Count > 0 ? p_原入力.A_間引き前ライブラリ群 : p_原入力.A_ライブラリ群;
            if (l_ライブラリ群.Count == 0)
            {
                return;
            }

            using var l_計測 = new StageTimer("pair-bridge");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_ほかのk = p_ほかのkのcontigパス群.Where(File.Exists).SelectMany(FastaReader.Get_全エントリ).Select(static x => x.A_配列.ToUpperInvariant()).ToList();
            var l_繋いだ配列群 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ群, out var l_統計, () => RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(p_原入力)), p_リード長, l_ほかのk);
            if (l_繋いだ配列群.Count < l_配列群.Count)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.ペアで橋渡しした, l_統計.A_挿入長, l_統計.A_候補の辺の数, l_統計.A_埋めて繋いだ辺の数, l_統計.A_一意でなかった数, l_統計.A_届かなかった数, l_配列群.Count, l_繋いだ配列群.Count, l_統計.A_印で繋いだ辺の数, l_統計.A_反復の端で除いた数, l_統計.A_重なりで畳んだ辺の数, l_統計.A_多コピーの端で除いた数, l_統計.A_短い反復を印で繋いだ数, l_統計.A_リードに無い重なりを印で繋いだ数, l_統計.A_重なりと食い違う埋め方の数, l_統計.A_端の重なりを削って埋めた数, l_統計.A_写しをリードで選んで繋いだ数, l_統計.A_ほかのkで繋いだ数, l_統計.A_縦の反復の片で繋いだ数, l_統計.A_反復を越えて繋いだ数, l_統計.A_入り組んだ反復の端で繋いだ数, l_統計.A_片端だけ濃い端を多コピーとしなかった数);
        }

        /// <summary>
        /// 端をリードで繋いだあと、票が N の列で繋ぐ下限に届かず両端に競う相手がほぼ無い候補の辺だけを、もう一度ペアで橋渡しする<br/>
        /// 埋めるか畳めればそうし、埋まらなければ N の列か長さ不明のギャップで繋ぐ<br/>
        /// 配列の数が減ったときだけ、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_原入力">ライブラリ群を保持した設定</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        private static void V_繋ぐ_票の少ない辺をペアで(string p_最終パス, Parameters p_原入力, int p_リード長)
        {
            var l_ライブラリ群 = p_原入力.A_間引き前ライブラリ群.Count > 0 ? p_原入力.A_間引き前ライブラリ群 : p_原入力.A_ライブラリ群;
            if (l_ライブラリ群.Count == 0)
            {
                return;
            }

            using var l_計測 = new StageTimer("pair-bridge-low-vote");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_繋いだ配列群 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ群, out var l_統計, () => RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(p_原入力)), p_リード長, p_Is票の少ない辺だけ: true);
            if (l_繋いだ配列群.Count < l_配列群.Count)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.票の少ない辺をペアで橋渡しした, l_統計.A_候補の辺の数, l_統計.A_埋めて繋いだ辺の数 + l_統計.A_端の重なりを削って埋めた数 + l_統計.A_写しをリードで選んで繋いだ数, l_統計.A_重なりで畳んだ辺の数 + l_統計.A_リードに無い重なりを印で繋いだ数, l_統計.A_票の少ない辺を印で繋いだ数, l_統計.A_多コピーの端で除いた数, l_統計.A_反復の端で除いた数, l_配列群.Count, l_繋いだ配列群.Count);
        }

        /// <summary>
        /// 2 コピーの反復の片方の組がすでに繋がっているとき、残った入口と出口を反復の配列で繋ぐ (EliminationJoiner)<br/>
        /// 繋いだ組が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リードパス群">生リードのパス</param>
        private static void V_繋ぐ_消去法で(string p_最終パス, IEnumerable<string> p_リードパス群)
        {
            if (!File.Exists(p_最終パス))
            {
                return;
            }

            using var l_計測 = new StageTimer("elimination-join");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_繋いだ配列群 = EliminationJoiner.Get_繋いだ配列群(l_配列群, () => RepeatRMerVerifier.Get_リード索引(p_リードパス群), out var l_候補数, out var l_繋いだ数);
            Logger.V_出力(メッセージID.消去法で繋いだ, l_候補数, l_繋いだ数, l_配列群.Count, l_繋いだ配列群.Count);
            if (l_繋いだ数 == 0)
            {
                return;
            }

            using var l_書き込み = new FastaWriter(p_最終パス);
            foreach (var (l_ID, l_配列) in l_繋いだ配列群)
            {
                l_書き込み.V_書き込み(l_ID, l_配列);
            }
        }

        /// <summary>
        /// 1 本の配列の両端が同じ 2 コピーの反復に入る所を、反復の配列で前後と繋ぐ (RepeatLoopJoiner)<br/>
        /// 繋いだ配列は N の列の番号がずれるので、長さ不明の番号から外す (長さ不明のギャップは長さで見分けられる)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号</param>
        /// <returns>繋いだ後の配列の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_反復の輪を繋いだ配列群(List<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_リード長, Dictionary<string, HashSet<int>> p_長さ不明の番号)
        {
            using var l_計測 = new StageTimer("repeat-loop-join");
            var l_繋いだ配列群 = RepeatLoopJoiner.Get_繋いだ配列群(p_配列群, p_索引, p_リード長, out var l_統計);
            Logger.V_出力(メッセージID.両端が同じ反復の配列を繋いだ, l_統計.A_候補数, l_統計.A_繋いだ組数, l_統計.A_深い数, p_配列群.Count, l_繋いだ配列群.Count, l_統計.A_違う数, l_統計.A_浅い数);
            foreach (var (l_ID, _) in p_配列群.Except(l_繋いだ配列群))
            {
                _ = p_長さ不明の番号.Remove(Util.Get_配列名(l_ID));
            }

            return l_繋いだ配列群;
        }

        /// <summary>
        /// 縦列反復などで切れた両端を、長さ不明のギャップで繋ぐ (TandemEndJoiner)<br/>
        /// 繋いだ配列は N の列の番号がずれるので、長さ不明の番号から外す (長さ不明のギャップは長さで見分けられる)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号</param>
        /// <returns>繋いだ後の配列の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_縦列反復の端を繋いだ配列群(List<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_リード長, Dictionary<string, HashSet<int>> p_長さ不明の番号)
        {
            using var l_計測 = new StageTimer("tandem-end-join");
            var l_繋いだ配列群 = TandemEndJoiner.Get_繋いだ配列群(p_配列群, p_索引, p_リード長, ConfigurationManager.A_実行時引数.A_スレッド数, out var l_統計);
            Logger.V_出力(メッセージID.縦列反復の端を繋いだ, l_統計.A_対象の端数, l_統計.A_候補の組数, l_統計.A_繋いだ組数, l_統計.A_輪の無い組数, l_統計.A_深い組数, p_配列群.Count, l_繋いだ配列群.Count, string.Join(C_k長の区切り, l_統計.A_辿ったk長群), l_統計.A_食い違う組数);
            foreach (var (l_ID, _) in p_配列群.Except(l_繋いだ配列群))
            {
                _ = p_長さ不明の番号.Remove(Util.Get_配列名(l_ID));
            }

            return l_繋いだ配列群;
        }

        /// <summary>
        /// 配列の端どうしを、リードの 31-mer を 1 塩基ずつ辿った道で繋ぐ (ReadWalkJoiner)<br/>
        /// 繋いだ組が 1 以上なら、同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_リードパス群">生リードのパス</param>
        private static void V_繋ぐ_リードを辿って端(string p_最終パス, IEnumerable<string> p_リードパス群)
        {
            if (!File.Exists(p_最終パス) || RepeatRMerVerifier.Get_小窓リード索引(p_リードパス群) is not { } l_索引)
            {
                return;
            }

            using var l_計測 = new StageTimer("read-walk-join");
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_繋いだ配列群 = ReadWalkJoiner.Get_繋いだ配列群(l_配列群, l_索引, ConfigurationManager.A_実行時引数.A_スレッド数, out var l_統計);
            if (l_統計.A_繋いだ組数 >= 1)
            {
                using var l_書き込み = new FastaWriter(p_最終パス);
                foreach (var (l_ID, l_配列) in l_繋いだ配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            Logger.V_出力(メッセージID.リードを辿って端を繋いだ, l_統計.A_対象の端数, l_統計.A_着いた端数, l_統計.A_繋いだ組数, l_統計.A_Nにした塩基数, l_統計.A_端がリードに無い数, l_統計.A_道が無い数, l_統計.A_道が2本以上の数, l_統計.A_ある配列に入った数, l_統計.A_作り物の連なりの数, l_統計.A_打ち切りの数, l_統計.A_戻らない数, l_配列群.Count, l_繋いだ配列群.Count, l_統計.A_外した短い配列数);
        }

        /// <summary>
        /// 配列の先頭と末尾（各 300 bp、配列が 600 bp 未満なら全体）から、長さ 25 の正準キーの集合を作る
        /// </summary>
        /// <param name="p_配列群">端を見る配列の列</param>
        /// <returns>正準キーの集合</returns>
        internal static HashSet<ulong> Get_端の種集合(IEnumerable<string> p_配列群)
        {
            HashSet<ulong> l_種集合 = [];
            foreach (var l_配列 in p_配列群)
            {
                string[] l_区間群 = l_配列.Length < 2 * C_端の窓長 ? [l_配列] : [l_配列[..C_端の窓長], l_配列[^C_端の窓長..]];
                foreach (var l_区間 in l_区間群)
                {
                    var l_窓 = new RollingKmer(C_端の種長);
                    foreach (var l_塩基 in l_区間)
                    {
                        if (l_窓.Is成功_追加(l_塩基, out var l_キー))
                        {
                            _ = l_種集合.Add((ulong)l_キー.A_下位);
                        }
                    }
                }
            }

            return l_種集合;
        }

        /// <summary>
        /// リードのうち、端の種集合と 25 塩基を共有するものを読み順のまま集める
        /// </summary>
        /// <param name="p_種集合">端の正準キーの集合</param>
        /// <param name="p_リード群">調べるリードの列</param>
        /// <returns>端に触れるリードの列</returns>
        internal static List<string> Get_端に触れるリード(HashSet<ulong> p_種集合, IEnumerable<string> p_リード群)
        {
            var l_ふるい = new SeedSieve(p_種集合);
            return [.. p_リード群.Where(x => Has端の種(x, p_種集合, l_ふるい))];
        }

        /// <summary>
        /// リードが端の種を 1 つでも持つか
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種集合">端の正準キーの集合</param>
        /// <param name="p_ふるい">種集合のふるい</param>
        /// <returns>持てば true</returns>
        private static bool Has端の種(string p_リード, HashSet<ulong> p_種集合, SeedSieve p_ふるい)
        {
            var l_種の列 = new CanonicalSeedScanner(p_リード, C_端の種長);
            while (l_種の列.Is成功_次(out var l_種))
            {
                if (p_ふるい.Isありうる(l_種) && p_種集合.Contains(l_種))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 作業ディレクトリ直下に出した最終成果物の統計をログに出す
        /// </summary>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        /// <param name="p_最終パス">除外・ポリッシュを終えた assembly.fasta</param>
        private static void V_出力_最終統計(string p_一時ディレクトリ, string p_最終パス)
        {
            Logger.V_出力_空行();
            foreach (var (l_ラベル, l_パス) in Get_最終成果物群(p_一時ディレクトリ, p_最終パス))
            {
                if (File.Exists(l_パス))
                {
                    AssemblyStatsReporter.V_出力_統計($"final {l_ラベル}", l_パス);
                }
            }
        }

        /// <summary>
        /// 統計を出す最終成果物のラベルとパス
        /// </summary>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        /// <param name="p_最終パス">除外・ポリッシュを終えた assembly.fasta</param>
        /// <returns></returns>
        private static (string A_ラベル, string A_FASTAパス)[] Get_最終成果物群(string p_一時ディレクトリ, string p_最終パス)
        {
            return [
                (C_項目_contigs, Path.Combine(p_一時ディレクトリ, AssemblyPipeline.C_Contigファイル名)),
                (C_項目_scaffolds, Path.Combine(p_一時ディレクトリ, Consts.Scaffoldファイル名)),
                (C_項目_assembly, p_最終パス),
            ];
        }

        /// <summary>
        /// 前処理と訂正の前のリード (間引いたときは間引いたリード) から最終配列の整合性を再計算する
        /// </summary>
        /// <param name="p_原入力">間引いたあと、前処理と訂正の前の設定</param>
        /// <param name="p_k長">採用された k 長</param>
        /// <param name="p_最終パス">最終配列</param>
        /// <param name="p_作業パス">検査用ファイルの親ディレクトリ</param>
        /// <returns>基準値を推定できた場合の整合性</returns>
        private static 整合性検査結果? Get_最終整合性(Parameters p_原入力, int p_k長, string p_最終パス, string p_作業パス)
        {
            var l_元設定 = ConfigurationManager.A_実行時引数;
            var l_元モデル = ConfigurationManager.A_スペクトルモデル;
            var l_設定 = p_原入力.Get_複製();
            l_設定.Set_推定k長(p_k長);
            try
            {
                ConfigurationManager.A_実行時引数 = l_設定;
                var l_検査パス = Path.Combine(p_作業パス, AssemblyWorkspace.C_検査ディレクトリ名);
                _ = Directory.CreateDirectory(l_検査パス);
                using var l_索引 = KmerCounting.Get_カットオフを決めた索引(l_検査パス, p_k長, KmerCounting.Get_ファイル群(l_設定), l_設定);
                var l_分布 = l_索引.Get_出現回数ヒストグラム();
                var l_基準 = KmerSpectrumMixtureModel.Get_解析結果(l_分布)?.A_単一コピー平均 ?? KmerHistogram.Get_解析結果(l_分布)?.A_単一コピー基準値 ?? 0D;
                l_索引.V_適用_カットオフ(l_設定.A_kmerカットオフ);
                return l_基準 > 0D ? AssemblyValidator.Get_検査結果(p_最終パス, l_索引, p_k長, l_基準) : null;
            }
            finally
            {
                ConfigurationManager.A_実行時引数 = l_元設定;
                ConfigurationManager.A_スペクトルモデル = l_元モデル;
            }
        }

        /// <summary>
        /// 検査に使った原入力と最終配列の出所を記録する (間引いたときは、元の入力を inputs に、間引いたリードを thinned_inputs に書く)
        /// </summary>
        /// <param name="p_原入力">間引いたあと、前処理と訂正の前の設定 (間引く前の入力は A_間引き前ライブラリ群)</param>
        /// <param name="p_結果"></param>
        /// <param name="p_最終パス">最終配列</param>
        /// <param name="p_作業パス">出力先</param>
        /// <param name="p_処理済み設定">前処理・エラー訂正後のパスを保持した設定、無ければ null</param>
        private static void V_記録_出所(Parameters p_原入力, アセンブリ実行結果 p_結果, string p_最終パス, string p_作業パス, Parameters? p_処理済み設定)
        {
            using var l_計測 = new StageTimer("provenance");
            var l_ハッシュ群 = StageCheckpoint.Get_ハッシュ群([.. new[] { p_原入力.A_間引き前ライブラリ群, p_原入力.A_ライブラリ群, p_処理済み設定?.A_ライブラリ群 ?? [] }.SelectMany(static x => x).SelectMany(static x => new[] { x.A_順リード, x.A_逆リード }).Where(static x => !string.IsNullOrWhiteSpace(x) && 中間データ置き場.Is存在(x))], p_原入力.A_スレッド数);
            using var l_出力 = File.Create(Path.Combine(p_作業パス, C_ファイル名_assembly_provenance_json));
            using var l_JSON = new System.Text.Json.Utf8JsonWriter(l_出力, new System.Text.Json.JsonWriterOptions { Indented = true });
            l_JSON.WriteStartObject();
            l_JSON.WriteNumber(C_項目_schema_version, 1);
            l_JSON.WriteString(C_項目_build_id, typeof(FinalAssemblyPipeline).Assembly.ManifestModule.ModuleVersionId);
            l_JSON.WriteString(C_項目_validation_source, C_項目_uncorrected_reads_from_t_ent_holdout_data);
            l_JSON.WriteString(C_項目_assembly_sha256, StageCheckpoint.Get_ハッシュ(p_最終パス));
            l_JSON.WriteNumber(C_項目_thread_count, p_原入力.A_スレッド数);
            l_JSON.WriteString(C_項目_settings, p_原入力.ToString());
            l_JSON.WriteStartObject(C_項目_assembly_settings);
            l_JSON.WriteStartObject(C_項目_junction_risk_model);
            l_JSON.WriteString(C_項目_name, p_原入力.A_継ぎ目モデル.A_名前);
            l_JSON.WriteString(C_項目_source, p_原入力.A_継ぎ目モデル.A_出所);
            l_JSON.WriteString(C_項目_sha256, p_原入力.A_継ぎ目モデル.A_SHA256);
            l_JSON.WriteEndObject();
            l_JSON.WriteEndObject();
            var l_Is間引いた = p_原入力.A_間引き前ライブラリ群.Count > 0;
            V_書く_入力群(l_JSON, C_項目_inputs, l_Is間引いた ? p_原入力.A_間引き前ライブラリ群 : p_原入力.A_ライブラリ群, l_ハッシュ群);
            if (l_Is間引いた)
            {
                l_JSON.WriteNumber(C_項目_thinning_fraction, p_原入力.A_間引きの採用割合);
                V_書く_入力群(l_JSON, C_項目_thinned_inputs, p_原入力.A_ライブラリ群, l_ハッシュ群);
            }
            if (p_処理済み設定 is { } l_処理済み設定)
            {
                l_JSON.WriteStartArray(C_項目_corrected_read_hashes);
                foreach (var l_入力 in l_処理済み設定.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード }))
                {
                    if (!中間データ置き場.Is存在(l_入力))
                    {
                        continue;
                    }

                    l_JSON.WriteStartObject();
                    l_JSON.WriteString(C_項目_path, Path.GetFullPath(l_入力));
                    l_JSON.WriteString(C_項目_sha256, StageCheckpoint.Get_ハッシュ(l_入力, l_ハッシュ群));
                    l_JSON.WriteEndObject();
                }

                l_JSON.WriteEndArray();
                l_JSON.WriteString(C_項目_pipeline_fingerprint, StageCheckpoint.Get_入力署名(l_処理済み設定, l_ハッシュ群));
            }

            l_JSON.WriteEndObject();
        }

        /// <summary>
        /// リードのファイルのパスとハッシュを、名前を付けた配列として書く
        /// </summary>
        /// <param name="p_JSON">書く先</param>
        /// <param name="p_名前">配列の名前</param>
        /// <param name="p_ライブラリ群">書くライブラリ群</param>
        /// <param name="p_ハッシュ群">先に求めたパスごとの SHA-256 値</param>
        private static void V_書く_入力群(System.Text.Json.Utf8JsonWriter p_JSON, string p_名前, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, IReadOnlyDictionary<string, string> p_ハッシュ群)
        {
            p_JSON.WriteStartArray(p_名前);
            foreach (var l_入力 in p_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード }))
            {
                if (string.IsNullOrWhiteSpace(l_入力))
                {
                    continue;
                }

                p_JSON.WriteStartObject();
                p_JSON.WriteString(C_項目_path, Path.GetFullPath(l_入力));
                p_JSON.WriteString(C_項目_sha256, StageCheckpoint.Get_ハッシュ(l_入力, p_ハッシュ群));
                p_JSON.WriteEndObject();
            }

            p_JSON.WriteEndArray();
        }

        /// <summary>
        /// 最終成果物の各位置がリードに裏付けられているかを調べる
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_最終パス">検査対象の最終成果物パス</param>
        /// <returns>支持検査の結果</returns>
        private static 支持検査結果? V_検査_リード支持(Parameters p_引数, string p_最終パス)
        {
            Logger.V_出力_空行();
            Logger.V_出力(メッセージID.支持検査の開始, C_支持検査のr長);
            using var l_計測 = new StageTimer("read-support");
            var l_結果 = ReadSupportChecker.Get_検査結果(p_最終パス, p_引数.A_ライブラリ群, C_支持検査のr長);
            ReadSupportChecker.V_出力_検査結果(l_結果);
            return l_結果;
        }

        /// <summary>
        /// 最終成果物にリードを貼り直して磨く
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_最終パス">磨く対象の最終成果物パス</param>
        /// <returns>ポリッシュ統計、磨けなければ null</returns>
        private static ポリッシュ統計? V_磨く(Parameters p_引数, string p_一時ディレクトリ, string p_最終パス)
        {
            Logger.V_出力_空行();
            Logger.V_出力(メッセージID.ポリッシュ開始);
            var l_出力先 = Path.Combine(p_一時ディレクトリ, C_ポリッシュ済みファイル名);
            var l_統計 = Polisher.Get_磨いた結果(p_最終パス, p_引数.A_ライブラリ群, l_出力先);
            Polisher.V_出力_統計(l_統計);
            if (l_統計 is not null)
            {
                File.Copy(l_出力先, p_最終パス, overwrite: true);
            }

            Logger.V_出力_タイムスタンプ();
            return l_統計;
        }

        /// <summary>
        /// 磨いた最終配列の端から、リードに無い形を削り (UnsupportedEndTrimmer)、読み誤りだけの短い配列を除き (ErrorFragmentRemover)、両端が重なる深い配列を環に閉じ (OverlapCircleCloser)、裏付けの無い環を開き (UnsupportedCircleOpener。ロングリードで閉じた環は調べない)、両端が同じ反復に入る配列を前後と繋ぎ (RepeatLoopJoiner)、縦列反復で切れた両端を長さ不明のギャップで繋ぐ (TandemEndJoiner。N を埋める段がこのギャップを埋めないよう、ここで繋ぐ)。<br/>
        /// 端どうしが重なるのに繋がなかった組と閉じなかった環の候補を TSV に書く (UnjoinedEndReporter)。リード長が分からないとき、リードの索引が使えないときは、見出しだけの TSV を書いてほかは何もしない。配列が変わったときだけ同じパスに書き戻す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_原入力">リードのパスを保持した設定</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号。環を閉じた・開いた配列は、新しい名前と回した位置に写し替える</param>
        private static void V_削る_リードに無い端(string p_最終パス, Parameters p_原入力, int p_リード長, Dictionary<string, HashSet<int>> p_長さ不明の番号)
        {
            if (p_リード長 <= 0 || !File.Exists(p_最終パス) || RepeatRMerVerifier.Get_リード索引(AssemblyPipeline.Get_全リードパス(p_原入力)) is not { } l_索引)
            {
                V_書き出し_繋がなかった端(p_最終パス, []);
                return;
            }

            List<(string A_ID, string A_配列)> l_削った配列群;
            List<(string A_ID, string A_配列)> l_配列群;
            端を削った統計 l_統計;
            端の連なりを外した統計 l_連なりの統計;
            using (new StageTimer("unsupported-end-trim"))
            {
                var l_外した配列群 = EndHomopolymerTrimmer.Get_外した配列群(FastaReader.Get_全エントリ(p_最終パス), p_長さ不明の番号, l_索引, p_リード長, out l_連なりの統計);
                l_削った配列群 = UnsupportedEndTrimmer.Get_削った配列群(l_外した配列群, l_索引, p_リード長, out l_統計);
                l_配列群 = ErrorFragmentRemover.Get_残した配列群(l_削った配列群, l_索引, p_リード長);
            }

            var l_閉じた配列群 = OverlapCircleCloser.Get_閉じた配列群(l_配列群, l_索引, p_リード長);
            var l_閉じた環 = l_閉じた配列群.Except(l_配列群).ToList();
            if (l_閉じた環.Count > 0)
            {
                Logger.V_出力(メッセージID.両端が重なる配列を閉じた, l_閉じた環.Count, string.Join(C_環の区切り, l_閉じた環.Select(x => $"{x.A_ID} {x.A_配列.Length}bp")));
            }

            var l_開いた配列群 = p_原入力.A_ロングリードのパス群.Count > 0 ? l_閉じた配列群 : UnsupportedCircleOpener.Get_開いた配列群(l_閉じた配列群, l_索引, p_リード長);
            var l_開いた環 = l_閉じた配列群.Except(l_開いた配列群).ToList();
            if (l_開いた環.Count > 0)
            {
                Logger.V_出力(メッセージID.裏付けの無い環を開いた, l_開いた環.Count, string.Join(C_環の区切り, l_開いた環.Select(x => $"{x.A_ID} {x.A_配列.Length}bp")));
            }

            for (var l_配列の番号 = 0; l_配列の番号 < l_配列群.Count; l_配列の番号++)
            {
                V_写し替え_長さ不明の番号(p_長さ不明の番号, l_配列群[l_配列の番号], l_開いた配列群[l_配列の番号]);
            }

            var l_繋いだ配列群 = Get_縦列反復の端を繋いだ配列群(Get_反復の輪を繋いだ配列群(l_開いた配列群, l_索引, p_リード長, p_長さ不明の番号), l_索引, p_リード長, p_長さ不明の番号);
            List<繋がなかった端> l_繋がなかった端群;
            using (new StageTimer("unjoined-end-report"))
            {
                l_繋がなかった端群 = UnjoinedEndReporter.Get_繋がなかった端群(l_繋いだ配列群, l_索引, p_リード長);
            }

            V_書き出し_繋がなかった端(p_最終パス, l_繋がなかった端群);
            RepeatRMerVerifier.V_解放_共有索引();
            if (l_連なりの統計.A_所の数 > 0)
            {
                Logger.V_出力(メッセージID.端の連なりを外した, l_連なりの統計.A_所の数, l_連なりの統計.A_長さ);
            }

            Logger.V_出力(メッセージID.端のリードに無い形を削った, l_統計.A_調べた端の数, l_統計.A_削った端の数, l_統計.A_削った長さ, l_統計.A_除いた数, l_統計.A_Nで削らなかった数);
            if (l_配列群.Count < l_削った配列群.Count)
            {
                Logger.V_出力(メッセージID.読み誤りの断片を除いた, l_削った配列群.Count - l_配列群.Count, l_削った配列群.Sum(x => (long)x.A_配列.Length) - l_配列群.Sum(x => (long)x.A_配列.Length));
            }
            else if (l_連なりの統計.A_所の数 == 0 && l_統計.A_削った端の数 == 0 && l_閉じた環.Count == 0 && l_開いた環.Count == 0 && l_繋いだ配列群.Count == l_開いた配列群.Count)
            {
                return;
            }

            using var l_書き込み = new FastaWriter(p_最終パス);
            foreach (var (l_ID, l_配列) in l_繋いだ配列群)
            {
                l_書き込み.V_書き込み(l_ID, l_配列);
            }
        }

        /// <summary>
        /// 環を閉じた・開いた配列の、長さ不明のギャップの N の連続の番号を、新しい名前と回した位置に写し替える
        /// </summary>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号</param>
        /// <param name="p_元">閉じる・開く前の配列</param>
        /// <param name="p_新">閉じた・開いたあとの配列 (元の先頭を回したもの)</param>
        internal static void V_写し替え_長さ不明の番号(Dictionary<string, HashSet<int>> p_長さ不明の番号, (string A_ID, string A_配列) p_元, (string A_ID, string A_配列) p_新)
        {
            if (p_元 == p_新 || !p_長さ不明の番号.Remove(Util.Get_配列名(p_元.A_ID), out var l_元の番号))
            {
                return;
            }

            var l_新しい番号 = Get_回した配列の長さ不明の番号(p_元.A_配列, p_新.A_配列, l_元の番号);
            if (l_新しい番号.Count > 0)
            {
                p_長さ不明の番号[Util.Get_配列名(p_新.A_ID)] = l_新しい番号;
            }
        }

        /// <summary>
        /// 元の配列の先頭を回した配列で、長さ不明のギャップになる N の連続の番号
        /// </summary>
        /// <param name="p_元配列">回す前の配列 (閉じたときは、末尾の重なりを含む)</param>
        /// <param name="p_新配列">元の配列の先頭の、新配列と同じ長さを回した配列</param>
        /// <param name="p_元の番号">元の配列で長さ不明のギャップになる N の連続の番号</param>
        /// <returns>新配列の N の連続の番号、回したものと見なせなければ空</returns>
        internal static HashSet<int> Get_回した配列の長さ不明の番号(string p_元配列, string p_新配列, IReadOnlySet<int> p_元の番号)
        {
            var l_長さ = p_新配列.Length;
            if (l_長さ == 0 || l_長さ > p_元配列.Length)
            {
                return [];
            }

            var l_土台 = p_元配列[..l_長さ];
            var l_ずれ = string.Concat(l_土台, l_土台).IndexOf(p_新配列, StringComparison.Ordinal);
            if (l_ずれ < 0)
            {
                return [];
            }

            var l_元の連続番号 = new int[l_長さ];
            var l_番号 = -1;
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                if (l_土台[l_位置] == 'N' && (l_位置 == 0 || l_土台[l_位置 - 1] != 'N'))
                {
                    l_番号++;
                }

                l_元の連続番号[l_位置] = l_土台[l_位置] == 'N' ? l_番号 : -1;
            }

            HashSet<int> l_結果 = [];
            var l_新しい番号 = -1;
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                if (p_新配列[l_位置] != 'N' || (l_位置 > 0 && p_新配列[l_位置 - 1] == 'N'))
                {
                    continue;
                }

                l_新しい番号++;
                if (p_元の番号.Contains(l_元の連続番号[(l_位置 + l_ずれ) % l_長さ]))
                {
                    _ = l_結果.Add(l_新しい番号);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 繋がなかった端の組を、最終成果物と同じディレクトリの TSV に書き出す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_繋がなかった端群">繋がなかった端の組</param>
        private static void V_書き出し_繋がなかった端(string p_最終パス, IReadOnlyList<繋がなかった端> p_繋がなかった端群)
        {
            var l_パス = Path.Combine(Path.GetDirectoryName(p_最終パス) ?? string.Empty, Consts.繋がなかった端ファイル名);
            ReportWriter.V_書き出し_繋がなかった端(l_パス, p_繋がなかった端群);
            Logger.V_出力(メッセージID.繋がなかった端を書き出した, p_繋がなかった端群.Count(x => x.A_種類 == 繋がなかった端の種類.別の配列), p_繋がなかった端群.Count(x => x.A_種類 == 繋がなかった端の種類.分かれる端), p_繋がなかった端群.Count(x => x.A_種類 == 繋がなかった端の種類.同じ配列), l_パス);
        }

        /// <summary>
        /// 最終成果物の継ぎ目ごとに、繋ぐ相手を誤っている確率を出す
        /// </summary>
        /// <param name="p_引数">間引いたあと、前処理と訂正の前のリードを保持した設定</param>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        /// <param name="p_最終パス">評価する最終成果物パス</param>
        /// <returns>継ぎ目ごとの評価、評価できなければ null</returns>
        private static IReadOnlyList<継ぎ目の評価>? Get_継ぎ目の評価群(Parameters p_引数, string p_一時ディレクトリ, string p_最終パス)
        {
            Logger.V_出力_空行();
            var l_評価群 = JunctionRiskEvaluator.Get_評価結果(p_最終パス, p_引数.A_ライブラリ群, Path.Combine(p_一時ディレクトリ, Consts.継ぎ目ファイル名), p_引数.A_継ぎ目モデル);
            Logger.V_出力_タイムスタンプ();
            return l_評価群;
        }

        /// <summary>
        /// 検査を終えた最終の配列から、Illumina の対照の PhiX174 を別のファイルに分ける
        /// </summary>
        /// <param name="p_最終パス">最終成果物</param>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        /// <returns>分けた配列の ID</returns>
        private static HashSet<string> Get_分けた対照の名前群(string p_最終パス, string p_一時ディレクトリ)
        {
            using var l_計測 = new StageTimer("control-split");
            var l_分けた配列群 = ControlSequenceSplitter.V_分ける(p_最終パス, Path.Combine(p_一時ディレクトリ, Consts.対照の配列ファイル名));
            if (l_分けた配列群.Count > 0)
            {
                Logger.V_出力(メッセージID.対照の配列を分けた, l_分けた配列群.Count, l_分けた配列群.Sum(static x => (long)x.A_配列.Length), Consts.対照の配列ファイル名);
            }

            return [.. l_分けた配列群.Select(static x => x.A_ID)];
        }

        /// <summary>
        /// 検査を終えた最終の配列から、短い配列を別のファイルに分ける
        /// </summary>
        /// <param name="p_最終パス">最終成果物</param>
        /// <param name="p_一時ディレクトリ">成果物の出力先</param>
        private static void V_分ける_短い配列(string p_最終パス, string p_一時ディレクトリ)
        {
            using var l_計測 = new StageTimer("short-split");
            var (l_本数, l_総延長) = ShortSequenceSplitter.V_分ける(p_最終パス, Path.Combine(p_一時ディレクトリ, Consts.短い配列ファイル名));
            if (l_本数 > 0)
            {
                Logger.V_出力(メッセージID.短い配列を分けた, l_本数, l_総延長, ShortSequenceSplitter.C_残す最短長, Consts.短い配列ファイル名);
            }
        }

        /// <summary>
        /// 最終の配列の合計が、細菌のゲノムとして短すぎるか
        /// </summary>
        /// <param name="p_総延長">統計に数える配列の長さの合計</param>
        /// <returns>短すぎれば true</returns>
        internal static bool Is細菌のゲノムより短い(long p_総延長)
        {
            return p_総延長 < C_細菌のゲノムの下限;
        }

        /// <summary>
        /// 終わりに、使う人が最初に見る数だけをまとめて出す
        /// </summary>
        /// <param name="p_最終パス">最終アセンブリの FASTA パス</param>
        /// <param name="p_繋ぎ間違いの見込み">継ぎ目ごとの確率の合計、評価できなければ null</param>
        /// <returns>最終の配列の本数、短いものも含む</returns>
        private static int V_出力_まとめ(string p_最終パス, double? p_繋ぎ間違いの見込み)
        {
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス).Select(static x => x.A_配列).ToList();
            if (l_配列群.Count == 0)
            {
                return 0;
            }

            var l_統計 = AssemblyStatsReporter.Get_統計(l_配列群.Where(static x => x.Length >= C_統計の最小長));
            Logger.V_出力_空行();
            Logger.V_出力(メッセージID.結果_見出し, p_最終パス);
            Logger.V_出力(メッセージID.結果_配列, l_統計.A_配列数, C_統計の最小長, l_統計.A_総延長, l_統計.A_N50, l_統計.A_最大長);
            if (Is細菌のゲノムより短い(l_統計.A_総延長))
            {
                Logger.V_出力(メッセージID.結果_短すぎる, C_細菌のゲノムの下限);
            }

            if (p_繋ぎ間違いの見込み is { } l_見込み)
            {
                Logger.V_出力(メッセージID.結果_繋ぎ間違い, l_見込み, Consts.継ぎ目ファイル名);
            }

            Logger.V_出力(メッセージID.結果_環状, CompletenessValidator.Get_環状本数(p_最終パス));
            Logger.V_出力(メッセージID.結果_案内, C_結果の読み方の置き場);
            return l_配列群.Count;
        }

        /// <summary>
        /// 環状の閉じ目を元リードで確かめる
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_最終パス">検証対象の最終成果物パス</param>
        /// <returns>検証結果</returns>
        private static IReadOnlyList<環状閉鎖検証結果> V_検証_環状閉鎖(Parameters p_引数, string p_最終パス)
        {
            Logger.V_出力_空行();
            using var l_計測 = new StageTimer("closure-check");
            var l_検証 = CircularClosureVerifier.Get_検証結果(p_最終パス, p_引数.A_ライブラリ群);
            CircularClosureVerifier.V_出力_検証結果(l_検証);
            Logger.V_出力_タイムスタンプ();
            return l_検証;
        }

        /// <summary>
        /// 完全長かどうかを判定し、根拠ごとレポートへ残す
        /// </summary>
        /// <param name="p_結果">アセンブリ実行結果</param>
        /// <param name="p_原入力"></param>
        /// <param name="p_最終パス">最終成果物パス</param>
        /// <param name="p_ポリッシュ統計">ポリッシュ統計、実行していなければ null</param>
        /// <param name="p_閉鎖検証">環状閉鎖の検証結果、実行していなければ null</param>
        /// <param name="p_支持検査">リード支持の検査結果</param>
        /// <param name="p_出力ディレクトリ">レポートの出力先ディレクトリ</param>
        private static void V_出力_完全性レポート(アセンブリ実行結果 p_結果, Parameters p_原入力, string p_最終パス, ポリッシュ統計? p_ポリッシュ統計, IReadOnlyList<環状閉鎖検証結果>? p_閉鎖検証, 支持検査結果? p_支持検査, string p_出力ディレクトリ)
        {
            var l_曖昧箇所 = AmbiguityRecorder.Get_記録(p_結果.A_k長);
            var l_未解決ギャップ数 = CompletenessValidator.Get_未解決ギャップ数(p_最終パス);
            var l_環状本数 = CompletenessValidator.Get_環状本数(p_最終パス);
            var l_判定 = CompletenessValidator.Get_判定結果(l_未解決ギャップ数, p_結果.A_整合性検査, p_閉鎖検証, p_ポリッシュ統計, l_曖昧箇所, p_支持検査);
            CompletenessValidator.V_出力_判定結果(l_判定);
            var l_レポートパス = Path.Combine(p_出力ディレクトリ, Consts.レポートファイル名);
            var l_曖昧箇所パス = Path.Combine(p_出力ディレクトリ, Consts.曖昧箇所ファイル名);
            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス).Select(x => x.A_配列).ToList();
            ReportWriter.V_書き出し_レポート(l_レポートパス, p_結果.A_k長, AssemblyStatsReporter.Get_統計(l_配列群), l_未解決ギャップ数, l_環状本数, l_判定, p_結果.A_整合性検査, p_閉鎖検証, p_ポリッシュ統計, l_曖昧箇所, AssemblyStatsReporter.Get_N分割統計(l_配列群, C_統計の最小長), C_統計の最小長, AssemblyStatsReporter.Get_統計(l_配列群.Where(x => x.Length >= C_統計の最小長)), p_結果.A_固定アンカー評価, PhaseTimingRecorder.Get_記録());
            Logger.V_出力(メッセージID.レポートを書き出した, l_レポートパス);
            var l_Markdownパス = Path.Combine(p_出力ディレクトリ, C_統計表ファイル名);
            ReportWriter.V_書き出し_Markdownレポート(l_Markdownパス, p_結果.A_k長, AssemblyStatsReporter.Get_統計表(Get_最終成果物群(p_出力ディレクトリ, p_最終パス)), l_判定, l_未解決ギャップ数, l_環状本数, l_曖昧箇所.Count, p_結果.A_整合性検査, p_結果.A_固定アンカー評価, p_ポリッシュ統計, p_支持検査, p_閉鎖検証, PhaseTimingRecorder.Get_記録());
            Logger.V_出力(メッセージID.統計表を書き出した, l_Markdownパス);
            ReportWriter.V_書き出し_曖昧箇所(l_曖昧箇所パス, l_曖昧箇所);
            Logger.V_出力(メッセージID.曖昧箇所を書き出した, l_曖昧箇所.Count, l_曖昧箇所パス);
            AmbiguityRecorder.V_保存_履歴(p_出力ディレクトリ);
            if (p_支持検査 is { } l_支持検査)
            {
                var l_支持パス = Path.Combine(p_出力ディレクトリ, C_支持のない箇所ファイル名);
                ReportWriter.V_書き出し_未支持箇所(l_支持パス, l_支持検査.A_区間, l_支持検査.A_r長);
                Logger.V_出力(メッセージID.支持のない箇所を書き出した, l_支持検査.A_区間.Count, l_支持パス);
            }
        }

        #endregion
    }
}
