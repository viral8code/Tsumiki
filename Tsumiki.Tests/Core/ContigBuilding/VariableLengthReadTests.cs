using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// リード長が k より短いリードが混ざっていても処理が破綻しないことを固定する
    /// </summary>
    public class VariableLengthReadTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki varlen tests
        /// </summary>
        private const string C_項目_tsumiki_varlen_tests = "tsumiki_varlen_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 unitigs fasta
        /// </summary>
        private const string C_ファイル名_unitigs_fasta = "unitigs.fasta";

        /// <summary>
        /// ファイル名 short 1 fq
        /// </summary>
        private const string C_ファイル名_short_1_fq = "short.1.fq";

        /// <summary>
        /// ファイル名 short 2 fq
        /// </summary>
        private const string C_ファイル名_short_2_fq = "short.2.fq";

        /// <summary>
        /// ファイル名 unitigs single fasta
        /// </summary>
        private const string C_ファイル名_unitigs_single_fasta = "unitigs_single.fasta";

        /// <summary>
        /// ファイル名 short single fq
        /// </summary>
        private const string C_ファイル名_short_single_fq = "short_single.fq";

        /// <summary>
        /// ファイル名 unitigs allshort fasta
        /// </summary>
        private const string C_ファイル名_unitigs_allshort_fasta = "unitigs_allshort.fasta";

        /// <summary>
        /// ファイル名 allshort 1 fq
        /// </summary>
        private const string C_ファイル名_allshort_1_fq = "allshort.1.fq";

        /// <summary>
        /// ファイル名 allshort 2 fq
        /// </summary>
        private const string C_ファイル名_allshort_2_fq = "allshort.2.fq";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// この検証で使う k 長
        /// </summary>
        private const int C_k長 = 31;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public VariableLengthReadTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_varlen_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }
        }

        /// <summary>
        /// k より短いリードと十分長いリードが混ざったペアエンド入力
        /// </summary>
        [Fact]
        public void V_k未満のペアリードは失敗せずに読み飛ばされる()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 4
            };
            var l_unitig配列 = V_生成_ランダム配列(600, p_シード: 987);
            var l_unitigパス = Path.Combine(this._作業ディレクトリ, C_ファイル名_unitigs_fasta);
            File.WriteAllText(l_unitigパス, $">1\n{l_unitig配列}\n");
            var l_長さ一覧 = new[]
            {
                19,
                30,
                C_k長 - 1,
                C_k長,
                C_k長 + 1,
                120,
                200
            };
            var l_先行リード群 = new List<(string, string)>();
            var l_後続リード群 = new List<(string, string)>();
            for (var l_長さ一覧の番号 = 0; l_長さ一覧の番号 < l_長さ一覧.Length; l_長さ一覧の番号++)
            {
                var l_長さ = l_長さ一覧[l_長さ一覧の番号];
                l_先行リード群.Add(($"pair{l_長さ一覧の番号}/1", l_unitig配列[..l_長さ]));
                l_後続リード群.Add(($"pair{l_長さ一覧の番号}/2", Util.V_逆相補(l_unitig配列[^l_長さ..])));
            }

            var l_先行パス = this.V_書き出し_FASTQ(C_ファイル名_short_1_fq, l_先行リード群);
            var l_後続パス = this.V_書き出し_FASTQ(C_ファイル名_short_2_fq, l_後続リード群);
            var l_contig構築 = new ContigMaker(l_unitigパス);
            l_contig構築.V_マッピング_ペアリード(l_先行パス, l_後続パス);
            Assert.NotEmpty(l_contig構築.A_インサートサイズ標本);
        }

        /// <summary>
        /// k 未満のリードが混ざっていても、失敗せずに読み飛ばされる
        /// </summary>
        [Fact]
        public void V_k未満の単一リードは失敗せずに読み飛ばされる()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 4
            };
            var l_unitig配列 = V_生成_ランダム配列(400, p_シード: 654);
            var l_unitigパス = Path.Combine(this._作業ディレクトリ, C_ファイル名_unitigs_single_fasta);
            File.WriteAllText(l_unitigパス, $">1\n{l_unitig配列}\n");
            var l_リード群 = new List<(string, string)>();
            for (var l_インデックス = 0; l_インデックス < 50; l_インデックス++)
            {
                var l_長さ = l_インデックス % 2 == 0 ? 19 : 150;
                l_リード群.Add(($"read{l_インデックス}", l_unitig配列[..l_長さ]));
            }

            var l_パス = this.V_書き出し_FASTQ(C_ファイル名_short_single_fq, l_リード群);
            var l_contig構築 = new ContigMaker(l_unitigパス);
            l_contig構築.V_マッピング_リード(l_パス);
        }

        /// <summary>
        /// すべてのリードが k 未満でも、例外にならず単に何も得られないこと
        /// </summary>
        [Fact]
        public void V_すべてのリードがk未満のときは例外にならず標本が空になる()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 4
            };
            var l_unitig配列 = V_生成_ランダム配列(400, p_シード: 321);
            var l_unitigパス = Path.Combine(this._作業ディレクトリ, C_ファイル名_unitigs_allshort_fasta);
            File.WriteAllText(l_unitigパス, $">1\n{l_unitig配列}\n");
            var l_先行リード群 = Enumerable.Range(0, 40).Select(i => ($"pair{i}/1", l_unitig配列[..19]));
            var l_後続リード群 = Enumerable.Range(0, 40).Select(i => ($"pair{i}/2", l_unitig配列[..20]));
            var l_先行パス = this.V_書き出し_FASTQ(C_ファイル名_allshort_1_fq, l_先行リード群);
            var l_後続パス = this.V_書き出し_FASTQ(C_ファイル名_allshort_2_fq, l_後続リード群);
            var l_contig構築 = new ContigMaker(l_unitigパス);
            l_contig構築.V_マッピング_ペアリード(l_先行パス, l_後続パス);
            Assert.Empty(l_contig構築.A_インサートサイズ標本);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string V_生成_ランダム配列(int p_長さ, int p_シード)
        {
            var l_乱数 = new Random(p_シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// リードを FASTQ として書き出す
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_リード列">書き出すリード</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ(string p_ファイル名, IEnumerable<(string A_ID, string A_配列)> p_リード列)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using var l_書き込み = new StreamWriter(l_パス);
            foreach (var (l_ID, l_配列)in p_リード列)
            {
                l_書き込み.WriteLine($"@{l_ID}");
                l_書き込み.WriteLine(l_配列);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(new string('I', l_配列.Length));
            }

            return l_パス;
        }

        #endregion
    }
}
