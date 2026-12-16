using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Evaluation;

namespace Tsumiki.Tests.Core.Pipeline
{
    /// <summary>
    /// 採用した結果を出力ディレクトリへ写すとき、今回に無い成果物を前の実行の残りで済ませないことの検証
    /// </summary>
    public class 最終成果物の複製Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの名前の頭
        /// </summary>
        private const string C_作業ディレクトリの頭 = "tsumiki_final_copy_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 前の実行が残した中身
        /// </summary>
        private const string C_古い中身 = ">old\nAAAA\n";

        /// <summary>
        /// 今回の中身
        /// </summary>
        private const string C_今回の中身 = ">new\nCCCC\n";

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
        public 最終成果物の複製Tests()
        {
            _ = Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, "k21"));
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
        /// 今回 scaffold と GFA が無い結果を採ったときは、前の実行が残した scaffolds.fasta と assembly.gfa を消す
        /// </summary>
        [Fact]
        public void V_今回に無い成果物は前の実行の残りを消す()
        {
            var l_scaffold先 = Path.Combine(this._作業ディレクトリ, Consts.Scaffoldファイル名);
            var l_GFA先 = Path.Combine(this._作業ディレクトリ, Consts.GFAファイル名);
            File.WriteAllText(l_scaffold先, C_古い中身);
            File.WriteAllText(l_GFA先, C_古い中身);
            var (l_unitig, l_contig) = this.Get_kの成果物();
            _ = AssemblyPipeline.V_複製_最終成果物(new アセンブリ実行結果(21, l_unitig, l_contig, null, 2UL, 10D), this._作業ディレクトリ);
            Assert.False(File.Exists(l_scaffold先));
            Assert.False(File.Exists(l_GFA先));
            Assert.Equal(C_今回の中身, File.ReadAllText(Path.Combine(this._作業ディレクトリ, AssemblyPipeline.C_Contigファイル名)));
        }

        /// <summary>
        /// 今回 scaffold と GFA がある結果を採ったときは、前の実行の残りを今回のもので上書きする
        /// </summary>
        [Fact]
        public void V_今回にある成果物は今回のもので上書きする()
        {
            var l_scaffold先 = Path.Combine(this._作業ディレクトリ, Consts.Scaffoldファイル名);
            var l_GFA先 = Path.Combine(this._作業ディレクトリ, Consts.GFAファイル名);
            File.WriteAllText(l_scaffold先, C_古い中身);
            File.WriteAllText(l_GFA先, C_古い中身);
            var (l_unitig, l_contig) = this.Get_kの成果物();
            var l_scaffold = Path.Combine(this._作業ディレクトリ, "k21", "scaffolds.fasta");
            var l_GFA = Path.Combine(this._作業ディレクトリ, "k21", "assembly.gfa");
            File.WriteAllText(l_scaffold, C_今回の中身);
            File.WriteAllText(l_GFA, C_今回の中身);
            _ = AssemblyPipeline.V_複製_最終成果物(new アセンブリ実行結果(21, l_unitig, l_contig, l_scaffold, 2UL, 10D, l_GFA), this._作業ディレクトリ);
            Assert.Equal(C_今回の中身, File.ReadAllText(l_scaffold先));
            Assert.Equal(C_今回の中身, File.ReadAllText(l_GFA先));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k の作業ディレクトリに、今回の unitig と contig を書く
        /// </summary>
        /// <returns>unitig と contig のパス</returns>
        private (string A_unitig, string A_contig) Get_kの成果物()
        {
            var l_unitig = Path.Combine(this._作業ディレクトリ, "k21", "unitigs.fasta");
            var l_contig = Path.Combine(this._作業ディレクトリ, "k21", "contigs.fasta");
            File.WriteAllText(l_unitig, C_今回の中身);
            File.WriteAllText(l_contig, C_今回の中身);
            return (l_unitig, l_contig);
        }

        #endregion
    }
}
