using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 環状の閉じ目を元リードで裏付けられるかの判定を固定する
    /// </summary>
    public class CircularClosureVerifierTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki closure
        /// </summary>
        private const string C_項目_tsumiki_closure = "tsumiki_closure_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 項目 scaffold1 circular
        /// </summary>
        private const string C_項目_scaffold1_circular = "scaffold1_circular";

        /// <summary>
        /// 項目 scaffold1
        /// </summary>
        private const string C_項目_scaffold1 = "scaffold1";

        /// <summary>
        /// 項目 plasmid circular
        /// </summary>
        private const string C_項目_plasmid_circular = "plasmid_circular";

        /// <summary>
        /// ファイル名 assembly fasta
        /// </summary>
        private const string C_ファイル名_assembly_fasta = "assembly.fasta";

        /// <summary>
        /// ファイル名 reads fq
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = Consts.塩基文字;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリ
        /// </summary>
        private readonly string _一時ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public CircularClosureVerifierTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_closure + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_スレッド数 = 2
            };
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._一時ディレクトリ))
            {
                Directory.Delete(this._一時ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 閉じ目を跨ぐリードが必要本数以上あれば支持されることを確かめる
        /// </summary>
        [Fact]
        public void Get_検証結果_閉じ目を跨ぐリードが足りていれば支持される()
        {
            var l_配列 = Get_乱数配列(500, 11);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_scaffold1_circular, l_配列);
            var l_跨ぐリード = Get_閉じ目を跨ぐリード(l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ(Enumerable.Repeat(l_跨ぐリード, 6));
            var l_結果 = CircularClosureVerifier.Get_検証結果(l_FASTA, [(l_FASTQ, string.Empty)]);
            var l_1件 = Assert.Single(l_結果);
            Assert.Equal(6, l_1件.A_跨いだリード数);
            Assert.True(l_1件.A_Has支持);
        }

        /// <summary>
        /// 逆相補で読まれたリードも跨いだものとして数えることを確かめる
        /// </summary>
        [Fact]
        public void Get_検証結果_逆相補で読まれたリードも跨いだものとして数える()
        {
            var l_配列 = Get_乱数配列(500, 12);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_scaffold1_circular, l_配列);
            var l_跨ぐリード = Util.V_逆相補(Get_閉じ目を跨ぐリード(l_配列));
            var l_FASTQ = this.V_書き出し_FASTQ(Enumerable.Repeat(l_跨ぐリード, 6));
            var l_結果 = CircularClosureVerifier.Get_検証結果(l_FASTA, [(l_FASTQ, string.Empty)]);
            Assert.True(Assert.Single(l_結果).A_Has支持);
        }

        /// <summary>
        /// 閉じ目を跨がないリードだけなら支持されないことを確かめる
        /// </summary>
        [Fact]
        public void Get_検証結果_閉じ目を跨がないリードだけなら支持されない()
        {
            var l_配列 = Get_乱数配列(500, 13);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_scaffold1_circular, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ(Enumerable.Range(0, 20).Select(i => l_配列.Substring(i * 10, 100)));
            var l_結果 = CircularClosureVerifier.Get_検証結果(l_FASTA, [(l_FASTQ, string.Empty)]);
            var l_1件 = Assert.Single(l_結果);
            Assert.Equal(0, l_1件.A_跨いだリード数);
            Assert.False(l_1件.A_Has支持);
        }

        /// <summary>
        /// 環状でない配列は検証の対象にしないことを確かめる
        /// </summary>
        [Fact]
        public void Get_検証結果_環状でない配列は検証の対象にしない()
        {
            var l_配列 = Get_乱数配列(500, 14);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_scaffold1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ([Get_閉じ目を跨ぐリード(l_配列)]);
            Assert.Empty(CircularClosureVerifier.Get_検証結果(l_FASTA, [(l_FASTQ, string.Empty)]));
        }

        /// <summary>
        /// 同じリードが何度跨いで見えても 1 本と数えることを確かめる
        /// </summary>
        [Fact]
        public void Get_検証結果_同じリードが何度跨いで見えても1本と数える()
        {
            var l_配列 = Get_乱数配列(120, 15);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_plasmid_circular, l_配列);
            var l_2周 = l_配列 + l_配列 + l_配列;
            var l_FASTQ = this.V_書き出し_FASTQ([l_2周]);
            Assert.Equal(1, Assert.Single(CircularClosureVerifier.Get_検証結果(l_FASTA, [(l_FASTQ, string.Empty)])).A_跨いだリード数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => C_塩基[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列を FASTA として書き出す
        /// </summary>
        /// <param name="p_ID">配列 ID</param>
        /// <param name="p_配列">書き出す配列</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTA(string p_ID, string p_配列)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, C_ファイル名_assembly_fasta);
            using var l_書き込み = new FastaWriter(l_パス);
            l_書き込み.V_書き込み(p_ID, p_配列);
            return l_パス;
        }

        /// <summary>
        /// リードを FASTQ として書き出す
        /// </summary>
        /// <param name="p_リード群">書き出すリード</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ(IEnumerable<string> p_リード群)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, C_ファイル名_reads_fq);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_番号 = 0;
            foreach (var l_リード in p_リード群)
            {
                l_書き込み.WriteLine($"@read{l_番号++}");
                l_書き込み.WriteLine(l_リード);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(new string('I', l_リード.Length));
            }

            return l_パス;
        }

        /// <summary>
        /// 末尾と先頭を跨ぐリード
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static string Get_閉じ目を跨ぐリード(string p_配列)
        {
            return string.Concat(p_配列.AsSpan(p_配列.Length - 50), p_配列.AsSpan(0, 50));
        }

        #endregion
    }
}
