using Tsumiki.Commons;
using Tsumiki.Cores.Output;
using Tsumiki.IO;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終の配列から PhiX174 を別の FASTA に分ける処理の検証
    /// </summary>
    public class ControlSequenceSplitterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_controlsplit_tests_";

        /// <summary>
        /// 最終の配列のファイル名
        /// </summary>
        private const string C_最終のファイル名 = "assembly.fasta";

        /// <summary>
        /// ゲノムの配列の名前
        /// </summary>
        private const string C_ゲノム = "SCAFFOLD1";

        /// <summary>
        /// 調べる配列の名前
        /// </summary>
        private const string C_調べる = "SCAFFOLD2_circular";

        /// <summary>
        /// PhiX174 の長さ
        /// </summary>
        private const int C_対照の長さ = 5386;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 174;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public ControlSequenceSplitterTests()
        {
            this._作業ディレクトリ = Directory.CreateTempSubdirectory(C_一時ディレクトリの頭).FullName;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region テスト

        /// <summary>
        /// 組み込んだ配列は 5,386 塩基で、公開の PhiX174 の先頭の並びを含む
        /// </summary>
        [Fact]
        public void 組み込んだ配列はPhiX174()
        {
            const string l_先頭 = "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTTGATAA";
            var l_環 = PhiX174.C_配列 + PhiX174.C_配列;

            Assert.Equal(C_対照の長さ, PhiX174.C_配列.Length);
            Assert.True(l_環.Contains(l_先頭, StringComparison.Ordinal) || Util.V_逆相補(l_環).Contains(l_先頭, StringComparison.Ordinal));
        }

        /// <summary>
        /// 始まりを回した環、逆相補、断片、1 塩基違い、N 入りは分ける
        /// </summary>
        [Fact]
        public void PhiX174の配列は分ける()
        {
            var l_回した = PhiX174.C_配列[2000..] + PhiX174.C_配列[..2000];
            var l_違う塩基 = PhiX174.C_配列[3000] == 'A' ? "C" : "A";
            string[] l_群 =
            [
                PhiX174.C_配列, l_回した, Util.V_逆相補(l_回した), PhiX174.C_配列[100..400], PhiX174.C_配列[..3000] + l_違う塩基 + PhiX174.C_配列[3001..],
                PhiX174.C_配列[..500] + new string('N', 100) + PhiX174.C_配列[600..1200],
            ];

            Assert.All(l_群, static x => Assert.Equal([1], ControlSequenceSplitter.Get_分ける番号群([(C_ゲノム, Get_乱数配列(1000)), (C_調べる, x)])));
        }

        /// <summary>
        /// 半分だけの一致、無関係な配列、k-mer の取れない配列は分けない
        /// </summary>
        [Fact]
        public void PhiX174でない配列は残す()
        {
            string[] l_群 = [PhiX174.C_配列[..1000] + Get_乱数配列(1000), Get_乱数配列(C_対照の長さ), PhiX174.C_配列[..30], new string('N', 200), string.Empty];

            Assert.All(l_群, static x => Assert.Empty(ControlSequenceSplitter.Get_分ける番号群([(C_ゲノム, Get_乱数配列(1000)), (C_調べる, x)])));
        }

        /// <summary>
        /// 全部の配列が PhiX174 なら分けない
        /// </summary>
        [Fact]
        public void 全部がPhiX174なら分けない()
        {
            Assert.Empty(ControlSequenceSplitter.Get_分ける番号群([(C_ゲノム, PhiX174.C_配列[..3000]), (C_調べる, PhiX174.C_配列[3000..])]));
            Assert.Empty(ControlSequenceSplitter.Get_分ける番号群([]));
        }

        /// <summary>
        /// 分けた配列は別のファイルに移り、分けるものが無ければ前の実行のファイルを消す
        /// </summary>
        [Fact]
        public void ファイルを分けて残りを書き直す()
        {
            var l_最終 = Path.Combine(this._作業ディレクトリ, C_最終のファイル名);
            var l_対照 = Path.Combine(this._作業ディレクトリ, Consts.対照の配列ファイル名);
            var l_ゲノム = Get_乱数配列(1000);
            using (var l_書き込み = new FastaWriter(l_最終))
            {
                l_書き込み.V_書き込み(C_ゲノム, l_ゲノム);
                l_書き込み.V_書き込み(C_調べる, PhiX174.C_配列);
            }

            var l_分けた = ControlSequenceSplitter.V_分ける(l_最終, l_対照);

            Assert.Equal(PhiX174.C_配列, Assert.Single(l_分けた).A_配列);
            Assert.Equal(PhiX174.C_配列, Assert.Single(FastaReader.Get_全エントリ(l_対照)).A_配列);
            Assert.Equal(l_ゲノム, Assert.Single(FastaReader.Get_全エントリ(l_最終)).A_配列);

            Assert.Empty(ControlSequenceSplitter.V_分ける(l_最終, l_対照));
            Assert.False(File.Exists(l_対照));
            Assert.Equal(l_ゲノム, Assert.Single(FastaReader.Get_全エントリ(l_最終)).A_配列);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 決まった種の乱数で配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ)
        {
            return new string(new Random(C_乱数の種).GetItems<char>(Consts.塩基文字, p_長さ));
        }

        #endregion
    }
}
