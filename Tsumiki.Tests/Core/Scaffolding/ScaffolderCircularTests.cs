using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 環状であることの目印が scaffold まで残ることを固定する
    /// </summary>
    public class ScaffolderCircularTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki scaffold circ
        /// </summary>
        private const string C_項目_tsumiki_scaffold_circ = "tsumiki_scaffold_circ_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 項目 scaffold が出力されていない
        /// </summary>
        private const string C_項目_scaffoldが出力されていない = "scaffoldが出力されていない";

        /// <summary>
        /// ファイル名 contigs fasta
        /// </summary>
        private const string C_ファイル名_contigs_fasta = "contigs.fasta";

        /// <summary>
        /// ファイル名 unitigs fasta
        /// </summary>
        private const string C_ファイル名_unitigs_fasta = "unitigs.fasta";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 円周
        /// </summary>
        private const int C_円周 = 1_200;

        /// <summary>
        /// 環
        /// </summary>
        private static readonly string C_環 = Get_乱数配列(C_円周, p_種: 20_250_908);

        /// <summary>
        /// unitig A
        /// </summary>
        private static readonly string C_unitigA = C_環[..(400 + C_k長 - 1)];

        /// <summary>
        /// unitig B
        /// </summary>
        private static readonly string C_unitigB = C_環[400..(800 + C_k長 - 1)];

        /// <summary>
        /// unitig C
        /// </summary>
        private static readonly string C_unitigC = C_環[800..] + C_環[..(C_k長 - 1)];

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
        public ScaffolderCircularTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_scaffold_circ + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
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
        /// 単独で出た環状 contig が、スキャフォールディング後も環状の目印を名前に保つことを検証する
        /// </summary>
        [Fact]
        public void V_実行_単独で出た環状contigは環状のまま名前に残る()
        {
            var l_scaffoldパス = this.Get_scaffold出力();
            Assert.True(File.Exists(l_scaffoldパス), C_項目_scaffoldが出力されていない);
            var l_エントリ = Assert.Single(FastaReader.Get_全エントリ(l_scaffoldパス));
            Assert.Contains(Consts.環状の目印, l_エントリ.A_ID, StringComparison.OrdinalIgnoreCase);
            Assert.Equal(1, CompletenessValidator.Get_環状本数(l_scaffoldパス));
        }

        /// <summary>
        /// contig 側の環状判定が、スキャフォールディング後もそのまま引き継がれることを検証する
        /// </summary>
        [Fact]
        public void V_実行_contig側の環状判定がそのまま引き継がれる()
        {
            var l_scaffoldパス = this.Get_scaffold出力();
            var l_contigパス = Path.Combine(this._一時ディレクトリ, C_ファイル名_contigs_fasta);
            Assert.Equal(CompletenessValidator.Get_環状本数(l_contigパス), CompletenessValidator.Get_環状本数(l_scaffoldパス));
        }

        /// <summary>
        /// 環状の contig に触れる確定辺は、両向きとも外し、ほかの辺は残す
        /// </summary>
        [Fact]
        public void V_環状のcontigに触れる辺を外す()
        {
            var l_確定辺 = new (int A_行き先, int A_ギャップ長)?[10];
            l_確定辺[2] = (4, 0);
            l_確定辺[5] = (3, 0);
            l_確定辺[6] = (8, 10);
            l_確定辺[9] = (7, 10);

            var l_外した数 = Scaffolder.V_外す_環状に触れる辺(l_確定辺, x => x == 1);

            Assert.Equal(2, l_外した数);
            Assert.Null(l_確定辺[2]);
            Assert.Null(l_確定辺[5]);
            Assert.Equal((8, 10), l_確定辺[6]);
            Assert.Equal((7, 10), l_確定辺[9]);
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
        /// スキャフォールディングまで通して、その出力を返す
        /// </summary>
        /// <returns>scaffold の配列</returns>
        private string Get_scaffold出力()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1,
                A_インサートサイズ = 40,
            };
            var l_unitigパス = Path.Combine(this._一時ディレクトリ, C_ファイル名_unitigs_fasta);
            File.WriteAllText(l_unitigパス, $">1\n{C_unitigA}\n>2\n{C_unitigB}\n>3\n{C_unitigC}\n");
            var l_contigパス = Path.Combine(this._一時ディレクトリ, C_ファイル名_contigs_fasta);
            var l_contig構築 = new ContigMaker(l_unitigパス);
            l_contig構築.V_結合_Contig(l_contigパス, p_優勢閾値: 0.8M, p_最小証拠数: 1UL);
            var l_scaffoldパス = Path.Combine(this._一時ディレクトリ, Consts.Scaffoldファイル名);
            new Scaffolder(l_contig構築, l_contigパス, p_リード長: 30).V_実行(l_scaffoldパス);
            return l_scaffoldパス;
        }

        #endregion
    }
}
