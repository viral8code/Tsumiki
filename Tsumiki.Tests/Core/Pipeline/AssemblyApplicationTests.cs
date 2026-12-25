using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core.Pipeline
{
    /// <summary>
    /// コマンドラインの入口で止まるときの、終了コードと画面の文
    /// </summary>
    public class AssemblyApplicationTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// スタックトレースの行の頭
        /// </summary>
        private const string C_スタックトレースの頭 = "   at ";

        /// <summary>
        /// 使い方の誤りで画面に出してよい行数
        /// </summary>
        private const int C_使い方の誤りの行数 = 2;

        /// <summary>
        /// 実在するリードのファイルに置き換える印
        /// </summary>
        private const string C_リードの印 = "READ";

        #endregion

        #region 内部変数

        /// <summary>
        /// ファイルを置くディレクトリ
        /// </summary>
        private readonly string _ディレクトリ = Directory.CreateTempSubdirectory().FullName;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 引数の誤りは、理由と使い方の見方の 2 行だけを出して 1 で終える
        /// </summary>
        /// <param name="p_引数">渡す引数 (空白区切り)</param>
        /// <param name="p_理由に含む">理由に含まれるはずの語</param>
        [Theory]
        [InlineData("-th 4", "-1")]
        [InlineData("-1 no_such_file.fq", "no_such_file.fq")]
        [InlineData("-1 READ -2 READ", "READ")]
        [InlineData("-1 READ -s READ", "READ")]
        [InlineData("-1 READ -foo", "-foo")]
        [InlineData("-1 READ -t", "-t")]
        [InlineData("-1 READ -th abc", "abc")]
        [InlineData("-1 READ -th 99999999999", "99999999999")]
        [InlineData("-1 READ -th 0", "-th")]
        [InlineData("-1 READ -k 21,32", "-k")]
        [InlineData("-1 READ -mem 4X", "4X")]
        [InlineData("-1 READ -lang fr", "fr")]
        public void V_引数の誤りは短い文だけで止まる(string p_引数, string p_理由に含む)
        {
            var l_リード = Path.Combine(this._ディレクトリ, C_リードの印);
            File.WriteAllText(l_リード, string.Empty);
            var (l_終了コード, l_行群) = Get_実行結果([.. p_引数.Split(' ').Select(x => x == C_リードの印 ? l_リード : x)]);

            Assert.Equal(1, l_終了コード);
            Assert.Equal(C_使い方の誤りの行数, l_行群.Length);
            Assert.Contains(p_理由に含む, l_行群[0], StringComparison.Ordinal);
            Assert.Contains(Consts.引数キー.ヘルプ, l_行群[1], StringComparison.Ordinal);
        }

        /// <summary>
        /// 引数を読み終える前の誤りも、-lang で選んだ言語で出す
        /// </summary>
        [Fact]
        public void V_引数の誤りも選んだ言語で出す()
        {
            var (_, l_行群) = Get_実行結果(["-foo", Consts.引数キー.言語, Consts.言語名.英語]);
            Messages.A_言語 = 言語.英語;
            var l_理由 = Messages.Get_文言(メッセージID.停止_見出し, Messages.Get_文言(メッセージID.引数_知らない引数, "-foo"));

            Assert.Equal(l_理由, l_行群[0]);
        }

        /// <summary>
        /// 中身の無いリードは、出力先を作る前に理由の 1 行で止める
        /// </summary>
        [Fact]
        public void V_空のリードは出力先を作る前に止まる()
        {
            var l_リード = Path.Combine(this._ディレクトリ, C_リードの印);
            var l_出力先 = Path.Combine(this._ディレクトリ, "out");
            File.WriteAllText(l_リード, string.Empty);
            var (l_終了コード, l_行群) = Get_実行結果([Consts.引数キー.リード1のパス, l_リード, Consts.引数キー.一時ディレクトリ, l_出力先]);

            Assert.Equal(1, l_終了コード);
            Assert.Equal(Messages.Get_文言(メッセージID.停止_見出し, Messages.Get_文言(メッセージID.入力_リードが無い, l_リード)), Assert.Single(l_行群));
            Assert.False(Directory.Exists(l_出力先));
        }

        /// <summary>
        /// 使ったファイルを片付け、言語を戻す
        /// </summary>
        public void Dispose()
        {
            Messages.A_言語 = 言語.日本語;
            Directory.Delete(this._ディレクトリ, recursive: true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 入口から走らせ、標準エラーの行を集める
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>終了コードと、標準エラーに出た行</returns>
        private static (int A_終了コード, string[] A_行群) Get_実行結果(string[] p_引数列)
        {
            var l_元の出力 = Console.Out;
            var l_元のエラー = Console.Error;
            using var l_エラー = new StringWriter();
            try
            {
                Console.SetOut(TextWriter.Null);
                Console.SetError(l_エラー);
                var l_終了コード = AssemblyApplication.Get_終了コード(p_引数列);
                var l_文 = l_エラー.ToString();
                Assert.DoesNotContain(C_スタックトレースの頭, l_文, StringComparison.Ordinal);
                return (l_終了コード, l_文.Split(Environment.NewLine, StringSplitOptions.RemoveEmptyEntries));
            }
            finally
            {
                Console.SetOut(l_元の出力);
                Console.SetError(l_元のエラー);
            }
        }

        #endregion
    }
}
