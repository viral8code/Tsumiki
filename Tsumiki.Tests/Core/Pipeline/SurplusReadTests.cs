using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;
using Xunit;

namespace Tsumiki.Tests.Core.Pipeline
{
    /// <summary>
    /// 間引く前のリードを、端と N の所だけで使う処理 (FinalAssemblyPipeline) の検証
    /// </summary>
    public sealed class SurplusReadTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 乱数のゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 3_000;

        /// <summary>
        /// ゲノムの乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 20_261_226;

        /// <summary>
        /// 端を伸ばす配列の、ゲノムでの終わり
        /// </summary>
        private const int C_配列の終わり = 2_000;

        /// <summary>
        /// 隙間の始まり
        /// </summary>
        private const int C_隙間の始め = 1_000;

        /// <summary>
        /// 隙間の終わり (含まない)
        /// </summary>
        private const int C_隙間の終わり = 1_060;

        /// <summary>
        /// N の列の長さ
        /// </summary>
        private const int C_Nの数 = 100;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 間引いたリードでの、一意の出現数の目安
        /// </summary>
        private const int C_一意の出現数 = 20;

        /// <summary>
        /// 採用割合
        /// </summary>
        private const double C_採用割合 = 0.5D;

        /// <summary>
        /// 配列の ID
        /// </summary>
        private const string C_ID = "scaffold_1";

        #endregion

        #region 内部変数

        /// <summary>
        /// テストごとの作業場所
        /// </summary>
        private readonly string _作業パス = Path.Combine(Path.GetTempPath(), "tsumiki_surplus_" + Guid.NewGuid().ToString("N"));

        /// <summary>
        /// 乱数のゲノム
        /// </summary>
        private readonly string _ゲノム;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業場所とゲノムを作り、スレッド数を決める
        /// </summary>
        public SurplusReadTests()
        {
            _ = Directory.CreateDirectory(this._作業パス);
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 2 };
            var l_乱数 = new Random(C_ゲノムの種);
            this._ゲノム = string.Concat(Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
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
        /// 間引いたときは、間引く前のリードの道で N の列を埋め、長さ不明の番号から外す
        /// </summary>
        [Fact]
        public void 間引いたときは余ったリードでNの列を埋める()
        {
            var l_最終パス = this.V_書く_配列(this.Get_隙間のある配列());
            var l_番号 = FinalAssemblyPipeline.Get_両脇の余ったリードの道で埋めた後の番号(l_最終パス, new Dictionary<string, HashSet<int>> { [C_ID] = [0] }, Get_原入力(this.V_書く_リード(3), C_採用割合));
            Assert.Equal(this._ゲノム, FastaReader.Get_全エントリ(l_最終パス)[0].A_配列);
            Assert.Empty(l_番号[C_ID]);
        }

        /// <summary>
        /// 間引いていないときは、リードを読まず、番号も配列も変えない
        /// </summary>
        [Fact]
        public void 間引いていなければリードを読まない()
        {
            var l_配列 = this.Get_隙間のある配列();
            var l_最終パス = this.V_書く_配列(l_配列);
            var l_元の番号 = new Dictionary<string, HashSet<int>> { [C_ID] = [0] };
            var l_無いパス = Path.Combine(this._作業パス, "無い.fq");
            Assert.Same(l_元の番号, FinalAssemblyPipeline.Get_両脇の余ったリードの道で埋めた後の番号(l_最終パス, l_元の番号, Get_原入力(l_無いパス, 1D)));
            Assert.Same(l_元の番号, FinalAssemblyPipeline.Get_両脇の余ったリードの道で埋めた後の番号(l_最終パス, l_元の番号, new Parameters()));
            Assert.Null(FinalAssemblyPipeline.V_繋ぐ_余ったリードで端(l_最終パス, C_リード長, Get_原入力(l_無いパス, 1D), C_一意の出現数));
            Assert.Equal(l_配列, FastaReader.Get_全エントリ(l_最終パス)[0].A_配列);
        }

        /// <summary>
        /// 余ったリードで端を繋ぐ処理が返す索引で、間引いたリードだけでは伸びない端が、ゲノムのとおりに伸びる
        /// </summary>
        [Fact]
        public void 余ったリードの索引で端が伸びる()
        {
            var l_配列 = this._ゲノム[..C_配列の終わり];
            var l_余ったリード = FinalAssemblyPipeline.V_繋ぐ_余ったリードで端(this.V_書く_配列(l_配列), C_リード長, Get_原入力(this.V_書く_リード(8), C_採用割合), C_一意の出現数);
            Assert.NotNull(l_余ったリード);
            Assert.Equal((int)(C_一意の出現数 / C_採用割合), l_余ったリード.Value.A_一意の出現数);
            var l_伸ばした配列 = ReadEndExtender.Get_伸ばした配列群([(C_ID, l_配列)], l_余ったリード.Value.A_索引, C_リード長, 0, out _, out _)[0].A_配列;
            Assert.True(l_伸ばした配列.Length > l_配列.Length);
            Assert.StartsWith(l_伸ばした配列, this._ゲノム, StringComparison.Ordinal);

            var l_間引いた索引 = ReadMinimizerIndex.V_構築(() => this.Get_リード群(2));
            Assert.Equal(l_配列, ReadEndExtender.Get_伸ばした配列群([(C_ID, l_配列)], l_間引いた索引, C_リード長, 0, out _, out _)[0].A_配列);
        }

        /// <summary>
        /// k-mer の出現数の下限は、間引いた深さでの 1 回に当たる数の切り上げで、3 より小さくしない
        /// </summary>
        /// <param name="p_採用割合">採用割合</param>
        /// <param name="p_期待">下限</param>
        [Theory]
        [InlineData(1.0D, 3)]
        [InlineData(0.5D, 3)]
        [InlineData(0.4D, 3)]
        [InlineData(0.3D, 4)]
        [InlineData(0.1D, 10)]
        public void Get_余ったリードでの出現数の下限_深いほど上がる(double p_採用割合, int p_期待)
        {
            Assert.Equal(p_期待, FinalAssemblyPipeline.Get_余ったリードでの出現数の下限(p_採用割合));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 間引く前のリードと採用割合を持つ設定
        /// </summary>
        /// <param name="p_リードパス">間引く前のリード</param>
        /// <param name="p_採用割合">採用割合</param>
        /// <returns>設定</returns>
        private static Parameters Get_原入力(string p_リードパス, double p_採用割合)
        {
            return new Parameters { A_間引き前ライブラリ群 = [(p_リードパス, string.Empty)], A_間引きの採用割合 = p_採用割合 };
        }

        /// <summary>
        /// ゲノムの隙間を N に替えた配列
        /// </summary>
        /// <returns>配列</returns>
        private string Get_隙間のある配列()
        {
            return string.Concat(this._ゲノム.AsSpan(0, C_隙間の始め), new string('N', C_Nの数), this._ゲノム.AsSpan(C_隙間の終わり));
        }

        /// <summary>
        /// ゲノムを 50 bp おきに切り出したリード
        /// </summary>
        /// <param name="p_本数">同じ所のリードの本数</param>
        /// <returns>リード</returns>
        private List<string> Get_リード群(int p_本数)
        {
            return [.. Enumerable.Range(0, ((C_ゲノム長 - C_リード長) / 50) + 1).SelectMany(x => Enumerable.Repeat(this._ゲノム.Substring(x * 50, C_リード長), p_本数))];
        }

        /// <summary>
        /// 配列を 1 本だけの FASTA に書く
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>パス</returns>
        private string V_書く_配列(string p_配列)
        {
            var l_パス = Path.Combine(this._作業パス, "assembly.fasta");
            File.WriteAllText(l_パス, $">{C_ID}\n{p_配列}\n");
            return l_パス;
        }

        /// <summary>
        /// リードを FASTQ に書く
        /// </summary>
        /// <param name="p_本数">同じ所のリードの本数</param>
        /// <returns>パス</returns>
        private string V_書く_リード(int p_本数)
        {
            var l_パス = Path.Combine(this._作業パス, "間引く前.fq");
            File.WriteAllLines(l_パス, this.Get_リード群(p_本数).SelectMany(static (x, l_番号) => new[] { $"@r{l_番号}", x, "+", new string('I', x.Length) }));
            return l_パス;
        }

        #endregion
    }
}
