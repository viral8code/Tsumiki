using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// アセンブリが観測された k-mer とその出現回数に対して辻褄が合っているかを確かめる自己検査の検証
    /// </summary>
    public class AssemblyValidatorTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki validator tests
        /// </summary>
        private const string C_項目_tsumiki_validator_tests = "tsumiki_validator_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 perfect fasta
        /// </summary>
        private const string C_ファイル名_perfect_fasta = "perfect.fasta";

        /// <summary>
        /// ファイル名 truncated fasta
        /// </summary>
        private const string C_ファイル名_truncated_fasta = "truncated.fasta";

        /// <summary>
        /// 項目 truncated assembly should report missing k mers
        /// </summary>
        private const string C_項目_truncated_assembly_should_report_missing_k_mers = "truncated assembly should report missing k-mers";

        /// <summary>
        /// ファイル名 duplicated fasta
        /// </summary>
        private const string C_ファイル名_duplicated_fasta = "duplicated.fasta";

        /// <summary>
        /// ファイル名 revcomp fasta
        /// </summary>
        private const string C_ファイル名_revcomp_fasta = "revcomp.fasta";

        /// <summary>
        /// 欠けや余分な写しを混ぜた FASTA のファイル名
        /// </summary>
        private const string C_ファイル名_mixed_fasta = "mixed.fasta";

        /// <summary>
        /// 反復を 2 回出した FASTA のファイル名
        /// </summary>
        private const string C_ファイル名_repeat_twice_fasta = "repeat_twice.fasta";

        /// <summary>
        /// この検証で使う k 長
        /// </summary>
        private const int C_k長 = 21;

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
        public AssemblyValidatorTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_validator_tests + Guid.NewGuid().ToString(C_GUID書式));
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
        /// 入力を過不足なく再現したアセンブリは取りこぼしも出しすぎも報告しないことを確かめる
        /// </summary>
        [Fact]
        public void V_入力を過不足なく再現したアセンブリは取りこぼしも出しすぎも報告しない()
        {
            var l_正解 = V_乱数配列(600, p_シード: 101);
            using var l_インデックス = this.V_構築_索引(p_深さ: 20, l_正解);
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_perfect_fasta, l_正解);
            var l_結果 = AssemblyValidator.Get_検査結果(l_パス, l_インデックス, C_k長, p_単一コピー基準値: 20D)!.Value;
            Assert.Equal(0L, l_結果.A_取りこぼし数);
            Assert.Equal(0L, l_結果.A_余分な延べ数);
        }

        /// <summary>
        /// 配列の後半を欠いたアセンブリは取りこぼした kmer を報告することを確かめる
        /// </summary>
        [Fact]
        public void V_配列の後半を欠いたアセンブリは取りこぼしたkmerを報告する()
        {
            var l_正解 = V_乱数配列(600, p_シード: 102);
            using var l_インデックス = this.V_構築_索引(p_深さ: 20, l_正解);
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_truncated_fasta, l_正解[..300]);
            var l_結果 = AssemblyValidator.Get_検査結果(l_パス, l_インデックス, C_k長, p_単一コピー基準値: 20D)!.Value;
            Assert.True(l_結果.A_取りこぼし数 > 0L, C_項目_truncated_assembly_should_report_missing_k_mers);
            Assert.Equal(580 - 280, l_結果.A_取りこぼし数);
            Assert.InRange(l_結果.A_取りこぼし率, 45D, 55D);
        }

        /// <summary>
        /// 単一コピーの配列を 2 回出力してしまった場合、カバレッジは 1 コピー分しか無いので「出しすぎ」として検出されなければならない
        /// </summary>
        [Fact]
        public void V_単一コピーの配列を2回出力すると出しすぎとして検出される()
        {
            var l_正解 = V_乱数配列(600, p_シード: 103);
            using var l_インデックス = this.V_構築_索引(p_深さ: 20, l_正解);
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_duplicated_fasta, l_正解, l_正解);
            var l_結果 = AssemblyValidator.Get_検査結果(l_パス, l_インデックス, C_k長, p_単一コピー基準値: 20D)!.Value;
            Assert.Equal(0L, l_結果.A_取りこぼし数);
            Assert.Equal(580L, l_結果.A_出しすぎkmer種類数);
            Assert.Equal(580L, l_結果.A_余分な延べ数);
            Assert.InRange(l_結果.A_出しすぎ率, 45D, 55D);
        }

        /// <summary>
        /// 逆相補で出力されていても同じ配列とみなされること (正規化の確認) を確かめる
        /// </summary>
        [Fact]
        public void V_逆相補で出力しても同じ配列とみなされる()
        {
            var l_正解 = V_乱数配列(600, p_シード: 104);
            using var l_インデックス = this.V_構築_索引(p_深さ: 20, l_正解);
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_revcomp_fasta, Util.V_逆相補(l_正解));
            var l_結果 = AssemblyValidator.Get_検査結果(l_パス, l_インデックス, C_k長, p_単一コピー基準値: 20D)!.Value;
            Assert.Equal(0L, l_結果.A_取りこぼし数);
            Assert.Equal(0L, l_結果.A_余分な延べ数);
        }

        /// <summary>
        /// 2 コピー分のカバレッジがある反復配列を 2 回出力するのは正しいことを確かめる
        /// </summary>
        [Fact]
        public void V_二コピー分のカバレッジがある反復配列を2回出力しても出しすぎにならない()
        {
            var l_single = V_乱数配列(600, p_シード: 105);
            var l_反復配列 = V_乱数配列(200, p_シード: 106);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_複数(l_インデックス, l_single, 20);
            V_登録_複数(l_インデックス, l_反復配列, 40);
            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_repeat_twice_fasta, l_single, l_反復配列, l_反復配列);
            var l_結果 = AssemblyValidator.Get_検査結果(l_パス, l_インデックス, C_k長, p_単一コピー基準値: 20D)!.Value;
            Assert.Equal(0L, l_結果.A_取りこぼし数);
            Assert.Equal(0L, l_結果.A_余分な延べ数);
        }

        /// <summary>
        /// 欠け、余分な写し、N、集合に無い配列が混ざったアセンブリで、5 つの数が辞書で数えた値と同じになる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(55)]
        [InlineData(97)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_混ざったアセンブリの検査結果は辞書で数えた値と同じ(int p_k長)
        {
            var l_正解 = V_乱数配列(1_500, p_シード: 111);
            var l_反復 = V_乱数配列(500, p_シード: 112);
            var l_無い配列 = V_乱数配列(400, p_シード: 113);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 3
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, p_k長);
            foreach (var (l_配列, l_深さ) in new[] { (l_正解, 20), (l_反復, 41) })
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < l_深さ; l_回++)
                    {
                        l_インデックス.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                    }
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            string[] l_アセンブリ = [l_正解[..900] + "NNN" + l_無い配列, Util.V_逆相補(l_正解[..600]), l_反復, l_反復, l_反復, "ACGT"];
            Dictionary<UInt128, int> l_観測 = [];
            foreach (var l_配列 in l_アセンブリ)
            {
                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    if (KmerPacking.Is成功_正規化キー(l_配列, l_位置, p_k長, out var l_鍵))
                    {
                        l_観測[l_鍵] = l_観測.GetValueOrDefault(l_鍵) + 1;
                    }
                }
            }

            var l_信頼群 = l_インデックス.Get_信頼kmer一覧().Select(x => (A_出現数: l_観測.GetValueOrDefault(KmerPacking.Get_正規化キー(x)), A_期待: Math.Max(1, (int)Math.Round(l_インデックス.Get_カバレッジ(x) / 20D)))).ToList();
            var l_期待 = new 整合性検査結果(l_信頼群.Count, l_観測.Values.Sum(), l_観測.Count, l_信頼群.Count(static x => x.A_出現数 == 0), l_信頼群.Count(static x => x.A_出現数 > x.A_期待), l_信頼群.Sum(static x => (long)Math.Max(0, x.A_出現数 - x.A_期待)));
            var l_パス = this.V_書き出し_Fasta(C_ファイル名_mixed_fasta, l_アセンブリ);
            Assert.Equal(l_期待, AssemblyValidator.Get_検査結果(l_パス, l_インデックス, p_k長, p_単一コピー基準値: 20D));
            Assert.True(l_期待.A_取りこぼし数 > 0L && l_期待.A_余分な延べ数 > 0L);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string V_乱数配列(int p_長さ, int p_シード)
        {
            var l_乱数生成器 = new Random(p_シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数生成器.Next(4)]));
        }

        /// <summary>
        /// 与えた配列から信頼できる k-mer 集合を組み立てる
        /// </summary>
        /// <param name="p_深さ">登録する深さ</param>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex V_構築_索引(int p_深さ, params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + C_k長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    for (var l_反復回数 = 0; l_反復回数 < p_深さ; l_反復回数++)
                    {
                        l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, C_k長));
                    }
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        /// <summary>
        /// 配列を FASTA として書き出す
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_配列群">書き出す配列</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_Fasta(string p_ファイル名, params string[] p_配列群)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using var l_書き込み = new FastaWriter(l_パス);
            var l_ID = 1;
            foreach (var l_配列 in p_配列群)
            {
                l_書き込み.V_書き込み($"NODE{l_ID++}", l_配列);
            }

            return l_パス;
        }

        /// <summary>
        /// 与えた深さで k-mer 集合へ配列を登録する
        /// </summary>
        /// <param name="p_インデックス">登録先の k-mer 集合</param>
        /// <param name="p_配列">登録する配列</param>
        /// <param name="p_深さ">登録する深さ</param>
        private static void V_登録_複数(TrustedKmerIndex p_インデックス, string p_配列, int p_深さ)
        {
            var l_バイト列 = p_配列.Select(Util.Get_塩基ID).ToArray();
            for (var l_バイト列の位置 = 0; l_バイト列の位置 + C_k長 <= l_バイト列.Length; l_バイト列の位置++)
            {
                for (var l_反復回数 = 0; l_反復回数 < p_深さ; l_反復回数++)
                {
                    p_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, C_k長));
                }
            }
        }

        #endregion
    }
}
