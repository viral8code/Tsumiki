using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// ペアのリードの本数が違う入力を、前処理が黙って切り捨てずに止めることの検証
    /// </summary>
    public class ペアの本数の食い違いTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの名前の頭
        /// </summary>
        private const string C_作業ディレクトリの頭 = "tsumiki_pair_mismatch_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 60;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public ペアの本数の食い違いTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 1 };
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

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// read1 と read2 のどちらが多くても、前処理は例外で止める
        /// </summary>
        /// <param name="p_read1の本数">read1 の本数</param>
        /// <param name="p_read2の本数">read2 の本数</param>
        [Theory]
        [InlineData(5, 4)]
        [InlineData(4, 5)]
        public void V_本数が違えば前処理が止まる(int p_read1の本数, int p_read2の本数)
        {
            var l_順 = this.V_書く_FASTQ("r_1.fq", p_read1の本数);
            var l_逆 = this.V_書く_FASTQ("r_2.fq", p_read2の本数);
            var l_例外 = Assert.ThrowsAny<Exception>(() => Preprocessor.V_前処理_リードファイル(l_順, l_逆, Path.Combine(this._作業ディレクトリ, "p_1.fq"), Path.Combine(this._作業ディレクトリ, "p_2.fq"), 33));
            Assert.Contains(l_例外 is AggregateException l_束 ? l_束.Flatten().InnerExceptions : [l_例外], x => x is InvalidDataException);
        }

        /// <summary>
        /// 本数が同じなら、前処理は全部のペアを書き出す
        /// </summary>
        [Fact]
        public void V_本数が同じなら全部を書き出す()
        {
            var l_出力1 = Path.Combine(this._作業ディレクトリ, "p_1.fq");
            _ = Preprocessor.V_前処理_リードファイル(this.V_書く_FASTQ("r_1.fq", 5), this.V_書く_FASTQ("r_2.fq", 5), l_出力1, Path.Combine(this._作業ディレクトリ, "p_2.fq"), 33);
            Assert.Equal(5, File.ReadLines(l_出力1).Count() / 4);
        }

        /// <summary>
        /// 途中から順がずれたペアは、本数が同じでも前処理が止める
        /// </summary>
        [Fact]
        public void V_途中から順がずれていれば前処理が止まる()
        {
            var l_順 = this.V_書く_FASTQ("r_1.fq", 300);
            var l_逆 = this.V_書く_FASTQ("r_2.fq", 301);
            var l_行群 = File.ReadAllLines(l_逆);
            File.WriteAllLines(l_逆, l_行群[..800].Concat(l_行群[804..]));
            var l_例外 = Assert.ThrowsAny<Exception>(() => Preprocessor.V_前処理_リードファイル(l_順, l_逆, Path.Combine(this._作業ディレクトリ, "p_1.fq"), Path.Combine(this._作業ディレクトリ, "p_2.fq"), 33));
            var l_文言 = Messages.Get_文言(メッセージID.入力_ペアの名前が違う, l_順, l_逆, 201, "@read200", "@read201");
            Assert.Contains(l_例外 is AggregateException l_束 ? l_束.Flatten().InnerExceptions : [l_例外], x => x.Message == l_文言);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 重ならないランダムなリードを本数ぶん書いた FASTQ を作る
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_本数">リードの本数</param>
        /// <returns>書いたパス</returns>
        private string V_書く_FASTQ(string p_名前, int p_本数)
        {
            var l_乱数 = new Random(p_名前.Length + p_本数);
            var l_パス = Path.Combine(this._作業ディレクトリ, p_名前);
            File.WriteAllText(l_パス, string.Concat(Enumerable.Range(0, p_本数).Select(i => $"@read{i}\n{new string([.. Enumerable.Range(0, C_リード長).Select(_ => "ACGT"[l_乱数.Next(4)])])}\n+\n{new string('I', C_リード長)}\n")));
            return l_パス;
        }

        #endregion
    }
}
