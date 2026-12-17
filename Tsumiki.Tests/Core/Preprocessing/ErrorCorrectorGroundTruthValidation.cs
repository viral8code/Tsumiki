using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 合成データに対してエラー訂正を実際に走らせ、その効き目を測る
    /// </summary>
    public class ErrorCorrectorGroundTruthValidation
    {
        #region 定数

        /// <summary>
        /// ファイル名 reference fasta
        /// </summary>
        private const string C_ファイル名_reference_fasta = "reference.fasta";

        /// <summary>
        /// ファイル名 reads 1 fq
        /// </summary>
        private const string C_ファイル名_reads_1_fq = "reads.1.fq";

        /// <summary>
        /// ファイル名 reads 2 fq
        /// </summary>
        private const string C_ファイル名_reads_2_fq = "reads.2.fq";

        /// <summary>
        /// ファイル名 errors tsv
        /// </summary>
        private const string C_ファイル名_errors_tsv = "errors.tsv";

        /// <summary>
        /// 項目 tsumiki ec validation
        /// </summary>
        private const string C_項目_tsumiki_ec_validation = "tsumiki_ec_validation_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 corrected 1 fq
        /// </summary>
        private const string C_ファイル名_corrected_1_fq = "corrected.1.fq";

        /// <summary>
        /// ファイル名 corrected 2 fq
        /// </summary>
        private const string C_ファイル名_corrected_2_fq = "corrected.2.fq";

        #endregion

        /// <summary>
        /// 合成するゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 20_000;

        /// <summary>
        /// 合成するリードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// 合成する断片の長さ
        /// </summary>
        private const int C_断片長 = 300;

        /// <summary>
        /// 合成するペアの数 (深さ 40x)
        /// </summary>
        private const int C_ペア数 = 4_000;

        /// <summary>
        /// 1 塩基あたりの置換の誤りの率
        /// </summary>
        private const double C_誤り率 = 0.005D;

        /// <summary>
        /// 誤り訂正の k
        /// </summary>
        private const int C_訂正のk長 = 31;

        #region 公開メソッド

        /// <summary>
        /// テストの中で作った正解つきの合成データ (一様な深さ 40x、置換の誤り 0.5%) に対して、エラー訂正の recall と誤訂正率を測る
        /// </summary>
        [Fact]
        public void V_正解データに対して訂正精度を測定する()
        {
            var l_出力ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_ec_validation + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_出力ディレクトリ);
            var l_参照パス = Path.Combine(l_出力ディレクトリ, C_ファイル名_reference_fasta);
            var l_順リードパス = Path.Combine(l_出力ディレクトリ, C_ファイル名_reads_1_fq);
            var l_逆リードパス = Path.Combine(l_出力ディレクトリ, C_ファイル名_reads_2_fq);
            var l_エラーパス = Path.Combine(l_出力ディレクトリ, C_ファイル名_errors_tsv);
            V_作成_合成データ(l_参照パス, l_順リードパス, l_逆リードパス, l_エラーパス);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_訂正のk長,
                A_エラー訂正k長 = C_訂正のk長,
                A_kmerカットオフ = 2UL,
                A_スレッド数 = 8
            };
            var l_訂正済み1 = Path.Combine(l_出力ディレクトリ, C_ファイル名_corrected_1_fq);
            var l_訂正済み2 = Path.Combine(l_出力ディレクトリ, C_ファイル名_corrected_2_fq);
            try
            {
                ErrorCorrector.V_訂正_リードファイル(l_順リードパス, l_逆リードパス, l_出力ディレクトリ, l_訂正済み1, l_訂正済み2, ConfigurationManager.A_実行時引数.A_Phredオフセット);
                var l_正解エラー = new Dictionary<(string A_リードID, int A_ペア番号, int A_位置), char>();
                foreach (var l_行 in File.ReadLines(l_エラーパス).Skip(1))
                {
                    var l_列 = l_行.Split('\t');
                    var l_リードID = l_列[0];
                    var l_ペア番号 = int.Parse(l_列[1]);
                    var l_位置 = int.Parse(l_列[2]);
                    var l_正解塩基 = l_列[3][0];
                    l_正解エラー[(l_リードID, l_ペア番号, l_位置)] = l_正解塩基;
                }

                var l_元のリード = V_読み込み_リードID別(l_順リードパス, 1);
                foreach (var l_組 in V_読み込み_リードID別(l_逆リードパス, 2))
                {
                    l_元のリード[l_組.Key] = l_組.Value;
                }

                var l_訂正数 = 0;
                var l_未訂正数 = 0;
                var l_誤訂正数 = 0;
                var l_変更位置総数 = 0;
                V_検証_ファイル(l_訂正済み1, 1, l_元のリード, l_正解エラー, ref l_訂正数, ref l_未訂正数, ref l_誤訂正数, ref l_変更位置総数);
                V_検証_ファイル(l_訂正済み2, 2, l_元のリード, l_正解エラー, ref l_訂正数, ref l_未訂正数, ref l_誤訂正数, ref l_変更位置総数);
                var l_注入エラー総数 = l_正解エラー.Count;
                var l_recall = l_注入エラー総数 == 0 ? 0.0D : (double)l_訂正数 / l_注入エラー総数;
                var l_誤訂正率 = l_変更位置総数 == 0 ? 0.0D : (double)l_誤訂正数 / l_変更位置総数;
                Console.WriteLine($"Injected errors: {l_注入エラー総数}");
                Console.WriteLine($"Fixed back to true base (recall): {l_訂正数} ({l_recall:P2})");
                Console.WriteLine($"Still wrong (not fixed, or fixed to a different wrong base): {l_未訂正数}");
                Console.WriteLine($"Total positions changed by corrector: {l_変更位置総数}");
                Console.WriteLine($"Of those, changed a previously-CORRECT base to something wrong (false corrections): {l_誤訂正数} ({l_誤訂正率:P2})");
                Assert.True(l_recall > 0.9D, $"Expected recall > 90%, got {l_recall:P2}");
                Assert.True(l_誤訂正率 < 0.01D, $"Expected false-correction rate < 1%, got {l_誤訂正率:P2}");
            }
            finally
            {
                if (Directory.Exists(l_出力ディレクトリ))
                {
                    Directory.Delete(l_出力ディレクトリ, recursive: true);
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ランダムなゲノムから、一様にペアを取り、置換の誤りを入れたリードと、入れた誤りの正解を書く (乱数の種は固定)
        /// </summary>
        /// <param name="p_参照パス">ゲノムの書き先</param>
        /// <param name="p_順リードパス">R1 の書き先</param>
        /// <param name="p_逆リードパス">R2 の書き先</param>
        /// <param name="p_エラーパス">入れた誤りの書き先 (リード ID、ペア番号、リード上の位置、正しい塩基)</param>
        private static void V_作成_合成データ(string p_参照パス, string p_順リードパス, string p_逆リードパス, string p_エラーパス)
        {
            var l_乱数 = new Random(20261216);
            var l_ゲノム = new string([.. Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            File.WriteAllText(p_参照パス, $">genome\n{l_ゲノム}\n");
            using var l_順 = new StreamWriter(p_順リードパス);
            using var l_逆 = new StreamWriter(p_逆リードパス);
            using var l_誤り = new StreamWriter(p_エラーパス);
            l_誤り.WriteLine("read_id\tpair\tpos\ttrue_base");
            var l_品質 = new string('I', C_リード長);
            for (var l_ペア = 0; l_ペア < C_ペア数; l_ペア++)
            {
                var l_開始 = l_乱数.Next(C_ゲノム長 - C_断片長 + 1);
                var l_断片 = l_ゲノム.Substring(l_開始, C_断片長);
                var l_ID = $"r{l_ペア}";
                foreach (var (l_ペア番号, l_真の配列, l_書き先) in new[] { (1, l_断片[..C_リード長], l_順), (2, Util.V_逆相補(l_断片[^C_リード長..]), l_逆) })
                {
                    var l_文字 = l_真の配列.ToCharArray();
                    for (var l_位置 = 0; l_位置 < l_文字.Length; l_位置++)
                    {
                        if (l_乱数.NextDouble() >= C_誤り率)
                        {
                            continue;
                        }

                        var l_正しい塩基 = l_文字[l_位置];
                        l_文字[l_位置] = Consts.塩基文字[(Consts.塩基文字.IndexOf(l_正しい塩基) + 1 + l_乱数.Next(3)) % 4];
                        l_誤り.WriteLine($"{l_ID}\t{l_ペア番号}\t{l_位置}\t{l_正しい塩基}");
                    }

                    l_書き先.Write($"@{l_ID}/{l_ペア番号}\n{new string(l_文字)}\n+\n{l_品質}\n");
                }
            }
        }

        /// <summary>
        /// リードを ID から引ける形で読み込む
        /// </summary>
        /// <param name="p_パス">読み込むパス</param>
        /// <param name="p_ペア番号">ペアのどちら側か</param>
        /// <returns>ID から引けるリード</returns>
        private static Dictionary<(string, int), string> V_読み込み_リードID別(string p_パス, int p_ペア番号)
        {
            var l_結果 = new Dictionary<(string, int), string>();
            using var l_リーダー = new 簡易FASTQ読み込み(p_パス);
            while (l_リーダー.Has続き())
            {
                var (l_生ID, l_配列) = l_リーダー.Get_次のリード();
                var l_ID = l_生ID.TrimStart('@').Split('/')[0];
                l_結果[(l_ID, p_ペア番号)] = l_配列;
            }

            return l_結果;
        }

        /// <summary>
        /// 訂正済みのリードが真の配列へ近づいているかを確かめる
        /// </summary>
        /// <param name="p_訂正済みパス">訂正済みリードのパス</param>
        /// <param name="p_ペア番号">ペアのどちら側か</param>
        /// <param name="p_元のリード">訂正前のリード</param>
        /// <param name="p_正解エラー">真の配列</param>
        /// <param name="p_訂正数">正しく訂正できた位置数の累計</param>
        /// <param name="p_未訂正数">訂正できなかった位置数の累計</param>
        /// <param name="p_誤訂正数">正しかった塩基を誤って書き換えた位置数の累計</param>
        /// <param name="p_変更位置総数">訂正で書き換わった位置数の累計</param>
        private static void V_検証_ファイル(string p_訂正済みパス, int p_ペア番号, Dictionary<(string, int), string> p_元のリード, Dictionary<(string A_リードID, int A_ペア番号, int A_位置), char> p_正解エラー, ref int p_訂正数, ref int p_未訂正数, ref int p_誤訂正数, ref int p_変更位置総数)
        {
            using var l_リーダー = new 簡易FASTQ読み込み(p_訂正済みパス);
            while (l_リーダー.Has続き())
            {
                var (l_生ID, l_訂正済み配列) = l_リーダー.Get_次のリード();
                var l_リードID = l_生ID.TrimStart('@').Split('/')[0];
                if (!p_元のリード.TryGetValue((l_リードID, p_ペア番号), out var l_元の配列))
                {
                    continue;
                }

                for (var l_位置 = 0; l_位置 < l_訂正済み配列.Length && l_位置 < l_元の配列.Length; l_位置++)
                {
                    var l_エラーだったか = p_正解エラー.TryGetValue((l_リードID, p_ペア番号, l_位置), out var l_正解塩基);
                    var l_変更されたか = l_訂正済み配列[l_位置] != l_元の配列[l_位置];
                    if (l_変更されたか)
                    {
                        p_変更位置総数++;
                    }

                    if (l_エラーだったか)
                    {
                        if (l_訂正済み配列[l_位置] == l_正解塩基)
                        {
                            p_訂正数++;
                        }
                        else
                        {
                            p_未訂正数++;
                        }
                    }
                    else if (l_変更されたか)
                    {
                        p_誤訂正数++;
                    }
                }
            }
        }

        #endregion
    }

    /// <summary>
    /// FASTQ を「id, 配列」の 2 行単位として読むだけの軽量リーダー (品質行は無視)
    /// </summary>
    /// <param name="p_パス"></param>
    internal sealed class 簡易FASTQ読み込み(string p_パス) : IDisposable
    {
        #region 内部変数

        /// <summary>
        /// 読み込み中のストリーム
        /// </summary>
        private readonly StreamReader _読み込み = new(p_パス);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// まだ読めるリードがあるか
        /// </summary>
        /// <returns>続きがあれば true</returns>
        public bool Has続き() => !this._読み込み.EndOfStream;

        /// <summary>
        /// 次のリードの ID と配列を返す
        /// </summary>
        /// <returns></returns>
        public (string A_ID, string A_配列) Get_次のリード()
        {
            var l_ID = this._読み込み.ReadLine()!;
            var l_配列 = this._読み込み.ReadLine()!;
            _ = this._読み込み.ReadLine();
            _ = this._読み込み.ReadLine();
            return (l_ID, l_配列);
        }

        /// <summary>
        /// 読み込みストリームを解放する
        /// </summary>
        public void Dispose() => this._読み込み.Dispose();

        #endregion
    }
}
