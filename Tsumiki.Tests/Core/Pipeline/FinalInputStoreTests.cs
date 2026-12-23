using System.Text.Json;
using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終段の入力の書き出しと読み戻し (FinalInputStore) と、そこから最終段だけを流した結果の検証
    /// </summary>
    public class FinalInputStoreTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 断片の長さ
        /// </summary>
        private const int C_断片長 = 400;

        /// <summary>
        /// ペアの本数
        /// </summary>
        private const int C_ペア数 = 4_000;

        /// <summary>
        /// 時間を書く欄の名前
        /// </summary>
        private const string C_項目_phase_timings = "phase_timings";

        #endregion

        #region 内部変数

        /// <summary>
        /// テストごとの作業場所
        /// </summary>
        private readonly string _作業パス = Path.Combine(Path.GetTempPath(), "tsumiki_final_input_" + Guid.NewGuid().ToString("N"));

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業場所を作る
        /// </summary>
        public FinalInputStoreTests()
        {
            _ = Directory.CreateDirectory(this._作業パス);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 片付ける
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業パス, recursive: true);
        }

        /// <summary>
        /// 結果の値・FASTA の中身・k 長が、書いて読んでも変わらない。フォルダを移しても読める
        /// </summary>
        /// <param name="p_ほかのkの数">採らなかった k の数</param>
        /// <param name="p_Is全部あり">scaffold・GFA・整合性の検査・アンカーの評価を持たせるか</param>
        [Theory]
        [InlineData(0, false)]
        [InlineData(2, true)]
        public void 読込_書き出した結果と同じ(int p_ほかのkの数, bool p_Is全部あり)
        {
            var l_原入力 = this.Get_原入力("ACGT");
            var l_結果 = new アセンブリ実行結果(63, this.V_書く("u.fa", ">u\nAC\n"), this.V_書く("c.fa", ">c\nACG\n"), p_Is全部あり ? this.V_書く("s.fa", ">s\nACNG\n") : null, 7UL, 1D / 3D, p_Is全部あり ? this.V_書く("g.gfa", "H\n") : null, p_Is全部あり ? new 整合性検査結果(1L, 2L, 3L, 4L, 5L, 6L) : null, コピー数基準の出所.Weighted, p_Is全部あり ? new アセンブリ評価(10L, 1L, 2L, 30L, 4, 50L, 6, 0.7D) : null)
            {
                A_ほかのkのcontigパス群 = [.. Enumerable.Range(0, p_ほかのkの数).Select(x => this.V_書く($"oc{x}.fa", $">oc{x}\nA\n"))],
                A_ほかのkのscaffoldパス群 = [.. Enumerable.Range(0, p_ほかのkの数).Select(x => this.V_書く($"os{x}.fa", $">os{x}\nC\n"))]
            };
            var l_書く設定 = new Parameters();
            l_書く設定.Set_推定k長(19);
            var (l_初め, l_後) = (Path.Combine(this._作業パス, "store"), Path.Combine(this._作業パス, "moved"));

            FinalInputStore.V_書き出し(l_初め, l_結果, l_書く設定, l_原入力);
            Directory.Move(l_初め, l_後);
            var l_読む設定 = new Parameters();
            var l_読んだ結果 = FinalInputStore.Get_読込(l_後, l_読む設定, l_原入力);

            Assert.Equal(19, l_読む設定.A_k長);
            Assert.Equal((l_結果.A_k長, l_結果.A_kmerカットオフ, l_結果.A_単一コピー基準値, l_結果.A_整合性検査, l_結果.A_実際のコピー数基準, l_結果.A_固定アンカー評価), (l_読んだ結果.A_k長, l_読んだ結果.A_kmerカットオフ, l_読んだ結果.A_単一コピー基準値, l_読んだ結果.A_整合性検査, l_読んだ結果.A_実際のコピー数基準, l_読んだ結果.A_固定アンカー評価));
            Assert.Equal(Get_中身群(l_結果), Get_中身群(l_読んだ結果));
            Assert.All(Get_パス群(l_読んだ結果).OfType<string>(), x => Assert.StartsWith(l_後, x, StringComparison.Ordinal));
        }

        /// <summary>
        /// リードが違えば止める。記録の無いフォルダも止める
        /// </summary>
        [Fact]
        public void 読込_リードが違うか記録が無ければ止める()
        {
            var l_置き場 = Path.Combine(this._作業パス, "store");
            var l_結果 = new アセンブリ実行結果(21, this.V_書く("u.fa", ">u\nAC\n"), this.V_書く("c.fa", ">c\nACG\n"), null, 2UL, 1D);
            FinalInputStore.V_書き出し(l_置き場, l_結果, new Parameters(), this.Get_原入力("ACGT"));

            _ = Assert.Throws<InvalidDataException>(() => FinalInputStore.Get_読込(l_置き場, new Parameters(), this.Get_原入力("ACGA")));
            _ = Assert.Throws<FileNotFoundException>(() => FinalInputStore.Get_読込(this._作業パス, new Parameters(), this.Get_原入力("ACGT")));
        }

        /// <summary>
        /// 前の書き出しがあるフォルダには書かない
        /// </summary>
        [Fact]
        public void 書き出し_前の書き出しがあれば止める()
        {
            var l_置き場 = Path.Combine(this._作業パス, "store");
            var l_原入力 = this.Get_原入力("ACGT");
            var l_結果 = new アセンブリ実行結果(21, this.V_書く("u.fa", ">u\nAC\n"), this.V_書く("c.fa", ">c\nACG\n"), null, 2UL, 1D);
            FinalInputStore.V_書き出し(l_置き場, l_結果, new Parameters(), l_原入力);

            _ = Assert.Throws<IOException>(() => FinalInputStore.V_書き出し(l_置き場, l_結果, new Parameters(), l_原入力));
        }

        /// <summary>
        /// 20 kb の乱数の配列 (800 bp の反復が 2 か所) を -wf 付きで組み、-ff で最終段だけを流し直すと、最終成果物が同じになる
        /// </summary>
        [Fact]
        public void 最終段だけ_初めから流した結果と同じ()
        {
            var (l_順, l_逆) = this.V_書く_ペア();
            var (l_初めから, l_最終段だけ, l_置き場) = (Path.Combine(this._作業パス, "full"), Path.Combine(this._作業パス, "final"), Path.Combine(this._作業パス, "store"));
            string[] l_共通 = [Consts.引数キー.リード1のパス, l_順, Consts.引数キー.リード2のパス, l_逆, Consts.引数キー.k長, "21,61", Consts.引数キー.マージ, Consts.引数キー.スレッド数, "2"];

            Assert.Equal(0, AssemblyApplication.Get_終了コード([.. l_共通, Consts.引数キー.一時ディレクトリ, l_初めから, Consts.引数キー.最終段の入力の書き出し, l_置き場]));
            Assert.Equal(0, AssemblyApplication.Get_終了コード([.. l_共通, Consts.引数キー.一時ディレクトリ, l_最終段だけ, Consts.引数キー.最終段の入力元, l_置き場]));

            string[] l_名前群 = [.. Directory.GetFiles(l_初めから, "assembly.*").Select(Path.GetFileName).OfType<string>().Where(static x => !x.EndsWith("provenance.json", StringComparison.Ordinal) && !x.EndsWith("report.json", StringComparison.Ordinal)).Order(StringComparer.Ordinal)];
            Assert.Contains("assembly.fasta", l_名前群);
            Assert.True(new FileInfo(Path.Combine(l_初めから, "assembly.fasta")).Length > 15_000);
            Assert.All(l_名前群, x => Assert.Equal(File.ReadAllText(Path.Combine(l_初めから, x)), File.ReadAllText(Path.Combine(l_最終段だけ, x))));
            Assert.Equal(Get_時間を除いた報告(l_初めから), Get_時間を除いた報告(l_最終段だけ));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 結果が持つファイルのパス
        /// </summary>
        /// <param name="p_結果">結果</param>
        /// <returns>パス (無いものは null)</returns>
        private static string?[] Get_パス群(アセンブリ実行結果 p_結果)
        {
            return [p_結果.A_unitigパス, p_結果.A_contigパス, p_結果.A_scaffoldパス, p_結果.A_GFAパス, .. p_結果.A_ほかのkのcontigパス群, .. p_結果.A_ほかのkのscaffoldパス群];
        }

        /// <summary>
        /// 結果が持つファイルの中身
        /// </summary>
        /// <param name="p_結果">結果</param>
        /// <returns>中身 (無いものは null)</returns>
        private static string?[] Get_中身群(アセンブリ実行結果 p_結果)
        {
            return [.. Get_パス群(p_結果).Select(static x => x is null ? null : File.ReadAllText(x))];
        }

        /// <summary>
        /// 報告の JSON から、時間の欄を除いた項目と値
        /// </summary>
        /// <param name="p_出力先">出力先</param>
        /// <returns>項目と値</returns>
        private static string[] Get_時間を除いた報告(string p_出力先)
        {
            using var l_文書 = JsonDocument.Parse(File.ReadAllText(Path.Combine(p_出力先, "assembly.report.json")));
            return [.. l_文書.RootElement.EnumerateObject().Where(static x => x.Name != C_項目_phase_timings).Select(static x => $"{x.Name}={x.Value.GetRawText()}")];
        }

        /// <summary>
        /// 作業場所にファイルを書く
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_中身">中身</param>
        /// <returns>パス</returns>
        private string V_書く(string p_名前, string p_中身)
        {
            var l_パス = Path.Combine(this._作業パス, p_名前);
            File.WriteAllText(l_パス, p_中身);
            return l_パス;
        }

        /// <summary>
        /// 1 本のリードを持つ設定を作る
        /// </summary>
        /// <param name="p_リード">リードの塩基</param>
        /// <returns>設定</returns>
        private Parameters Get_原入力(string p_リード)
        {
            return new Parameters { A_順リードのパス = this.V_書く($"{p_リード}.fq", $"@r\n{p_リード}\n+\n{new string('I', p_リード.Length)}\n") };
        }

        /// <summary>
        /// 反復を 2 か所に持つ 20 kb の配列を、誤りの無いペアで覆って書く
        /// </summary>
        /// <returns>リード 1 とリード 2 のパス</returns>
        private (string A_順, string A_逆) V_書く_ペア()
        {
            var l_乱数 = new Random(11);
            string Get_配列(int p_長さ) => string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
            var l_反復 = Get_配列(800);
            var l_ゲノム = Get_配列(6_000) + l_反復 + Get_配列(7_000) + l_反復 + Get_配列(5_400);
            var (l_順, l_逆) = (Path.Combine(this._作業パス, "r_1.fq"), Path.Combine(this._作業パス, "r_2.fq"));
            using var l_書き込み1 = new StreamWriter(l_順);
            using var l_書き込み2 = new StreamWriter(l_逆);
            var l_品質 = new string('I', C_リード長);
            for (var l_番号 = 0; l_番号 < C_ペア数; l_番号++)
            {
                var l_断片長 = C_断片長 + l_乱数.Next(-60, 61);
                var l_断片 = l_ゲノム.Substring(l_乱数.Next(l_ゲノム.Length - l_断片長), l_断片長);
                var l_逆相補 = Util.V_逆相補(l_断片);
                var (l_前, l_後) = l_乱数.Next(2) == 0 ? (l_断片, l_逆相補) : (l_逆相補, l_断片);
                l_書き込み1.Write($"@p{l_番号}/1\n{l_前[..C_リード長]}\n+\n{l_品質}\n");
                l_書き込み2.Write($"@p{l_番号}/2\n{l_後[..C_リード長]}\n+\n{l_品質}\n");
            }

            return (l_順, l_逆);
        }

        #endregion
    }
}
