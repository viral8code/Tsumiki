using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.IO
{
    /// <summary>
    /// 組み立ての前の、リードのファイルの確かめ
    /// </summary>
    public class InputReadCheckerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 1 本だけのリード
        /// </summary>
        private const string C_リード1 = "@r1\nACGT\n+\nIIII\n";

        /// <summary>
        /// 配列の違う 1 本だけのリード
        /// </summary>
        private const string C_リード2 = "@r1\nTTGA\n+\nIIII\n";

        #endregion

        #region 内部変数

        /// <summary>
        /// ファイルを置くディレクトリ
        /// </summary>
        private readonly string _ディレクトリ = Directory.CreateTempSubdirectory().FullName;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 使えないファイルは、理由の分かる文で止める
        /// </summary>
        /// <param name="p_中身">リード 1 のファイルの中身</param>
        /// <param name="p_理由の値">出るはずの文言の ID</param>
        [Theory]
        [InlineData("", (int)メッセージID.入力_リードが無い)]
        [InlineData("\n\n", (int)メッセージID.入力_リードが無い)]
        [InlineData(">s1\nACGT\n>s2\nACGT\n", (int)メッセージID.入力_FASTA)]
        [InlineData("id,seq\n1,ACGT\n", (int)メッセージID.入力_FASTQでない)]
        public void V_使えないファイルは理由を付けて止める(string p_中身, int p_理由の値)
        {
            var l_悪い = this.Get_ファイル("a.fq", p_中身);
            var l_良い = this.Get_ファイル("b.fq", C_リード2);
            var l_理由 = Messages.Get_文言((メッセージID)p_理由の値, l_悪い);

            Assert.Equal(l_理由, Assert.Throws<InvalidDataException>(() => InputReadChecker.V_確かめる([(l_悪い, string.Empty)])).Message);
            Assert.Equal(l_理由, Assert.Throws<InvalidDataException>(() => InputReadChecker.V_確かめる([(l_良い, l_悪い)])).Message);
        }

        /// <summary>
        /// 名前だけを変えた同じ中身のペアは止め、中身の違うペアとシングルエンドは通す
        /// </summary>
        [Fact]
        public void V_同じ中身のペアだけを止める()
        {
            var l_順 = this.Get_ファイル("a.fq", C_リード1 + C_リード2);
            var l_写し = this.Get_ファイル("b.fq", C_リード1 + C_リード2);
            var l_逆 = this.Get_ファイル("c.fq", C_リード1 + C_リード1);

            var l_例外 = Assert.Throws<InvalidDataException>(() => InputReadChecker.V_確かめる([(l_順, l_写し)]));
            Assert.Equal(Messages.Get_文言(メッセージID.入力_ペアが同じ中身, l_順, l_写し), l_例外.Message);
            InputReadChecker.V_確かめる([(l_順, l_逆), (l_写し, string.Empty)]);
        }

        /// <summary>
        /// 同じ位置のリードの名前が合わないペアは、何本目かを付けて止める
        /// </summary>
        [Fact]
        public void V_順がずれたペアは止める()
        {
            var l_順 = this.Get_ファイル("a.fq", "@r1/1\nACGT\n+\nIIII\n@r2/1\nACCC\n+\nIIII\n");
            var l_逆 = this.Get_ファイル("b.fq", "@r1/2\nTTGA\n+\nIIII\n@r3/2\nTTTT\n+\nIIII\n");

            var l_例外 = Assert.Throws<InvalidDataException>(() => InputReadChecker.V_確かめる([(l_順, l_逆)]));
            Assert.Equal(Messages.Get_文言(メッセージID.入力_ペアの名前が違う, l_順, l_逆, 2, "@r2/1", "@r3/2"), l_例外.Message);
        }

        /// <summary>
        /// 使ったファイルを片付ける
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._ディレクトリ, recursive: true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 中身を書いたファイルを作る
        /// </summary>
        /// <param name="p_名前">ファイルの名前</param>
        /// <param name="p_中身">ファイルの中身</param>
        /// <returns>ファイルのパス</returns>
        private string Get_ファイル(string p_名前, string p_中身)
        {
            var l_パス = Path.Combine(this._ディレクトリ, p_名前);
            File.WriteAllText(l_パス, p_中身);
            return l_パス;
        }

        #endregion
    }
}
