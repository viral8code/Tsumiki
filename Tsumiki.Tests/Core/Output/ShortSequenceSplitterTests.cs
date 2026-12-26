using Tsumiki.Commons;
using Tsumiki.Cores.Output;
using Tsumiki.IO;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終の配列から短い配列を別の FASTA に分ける処理の検証
    /// </summary>
    public class ShortSequenceSplitterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_shortsplit_tests_";

        /// <summary>
        /// 最終の配列のファイル名
        /// </summary>
        private const string C_最終のファイル名 = "assembly.fasta";

        /// <summary>
        /// 長い配列の名前
        /// </summary>
        private const string C_長い = "SCAFFOLD1";

        /// <summary>
        /// 短い配列の名前
        /// </summary>
        private const string C_短い = "SCAFFOLD2";

        /// <summary>
        /// 環状の配列の名前
        /// </summary>
        private const string C_環状 = "SCAFFOLD3_circular";

        /// <summary>
        /// 長い配列を作る乱数の種
        /// </summary>
        private const int C_乱数の種 = 50;

        /// <summary>
        /// 長い配列と無関係な配列を作る乱数の種
        /// </summary>
        private const int C_別の乱数の種 = 51;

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
        public ShortSequenceSplitterTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_一時ディレクトリの頭 + Guid.NewGuid());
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

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 200 bp 未満は分け、含まれない 200 bp は残すことを確かめる
        /// </summary>
        /// <param name="p_長さ">短い配列の長さ</param>
        /// <param name="p_Is分ける">分けるはずか</param>
        [Theory]
        [InlineData(199, true)]
        [InlineData(200, false)]
        [InlineData(499, false)]
        public void Get_分ける番号群_含まれない配列は長さだけで決める(int p_長さ, bool p_Is分ける)
        {
            var l_番号群 = ShortSequenceSplitter.Get_分ける番号群([(C_長い, Get_乱数配列(C_乱数の種, 1_000)), (C_短い, Get_乱数配列(C_別の乱数の種, p_長さ))]);
            Assert.Equal(p_Is分ける ? [1] : [], l_番号群);
        }

        /// <summary>
        /// 長い配列に丸ごと含まれる短い配列は、場所と向きによらず分けることを確かめる
        /// </summary>
        /// <param name="p_開始">長い配列から写す位置</param>
        /// <param name="p_長さ">写す長さ</param>
        /// <param name="p_Is逆向き">逆相補にするか</param>
        /// <param name="p_Is分ける">分けるはずか</param>
        [Theory]
        [InlineData(0, 200, false, true)]
        [InlineData(0, 499, true, true)]
        [InlineData(300, 250, false, true)]
        [InlineData(300, 250, true, true)]
        [InlineData(501, 499, false, true)]
        [InlineData(501, 499, true, true)]
        [InlineData(0, 500, false, false)]
        public void Get_分ける番号群_丸ごと含まれる配列を分ける(int p_開始, int p_長さ, bool p_Is逆向き, bool p_Is分ける)
        {
            var l_長い配列 = Get_乱数配列(C_乱数の種, 1_000);
            var l_写し = l_長い配列.Substring(p_開始, p_長さ);
            var l_番号群 = ShortSequenceSplitter.Get_分ける番号群([(C_短い, p_Is逆向き ? Util.V_逆相補_曖昧塩基あり(l_写し) : l_写し), (C_長い, l_長い配列)]);
            Assert.Equal(p_Is分ける ? [0] : [], l_番号群);
        }

        /// <summary>
        /// 端が 1 塩基でも長い配列からはみ出すか、中に 1 塩基の違いがあれば残すことを確かめる
        /// </summary>
        [Fact]
        public void Get_分ける番号群_一部だけ含まれる配列は残す()
        {
            var l_長い配列 = Get_乱数配列(C_乱数の種, 1_000);
            var l_はみ出す配列 = l_長い配列[^299..] + 'A';
            var l_違う塩基 = l_長い配列[500] == 'A' ? 'C' : 'A';
            var l_違いのある配列 = l_長い配列[400..500] + l_違う塩基 + l_長い配列[501..700];
            Assert.Empty(ShortSequenceSplitter.Get_分ける番号群([(C_長い, l_長い配列), (C_短い, l_はみ出す配列), (C_短い, l_違いのある配列)]));
        }

        /// <summary>
        /// 環状の配列とギャップを含む配列は、短くても残すことを確かめる
        /// </summary>
        [Fact]
        public void Get_分ける番号群_環状とギャップを含む配列は残す()
        {
            var l_ギャップを含む配列 = Get_乱数配列(C_別の乱数の種, 90) + 'N' + Get_乱数配列(C_乱数の種, 90);
            Assert.Empty(ShortSequenceSplitter.Get_分ける番号群([(C_長い, Get_乱数配列(C_乱数の種, 1_000)), (C_環状, Get_乱数配列(C_別の乱数の種, 150)), (C_短い, l_ギャップを含む配列)]));
        }

        /// <summary>
        /// 200 bp 以上の配列が無ければ、最終の配列を空にしないことを確かめる
        /// </summary>
        [Fact]
        public void Get_分ける番号群_短い配列しか無ければ分けない()
        {
            Assert.Empty(ShortSequenceSplitter.Get_分ける番号群([(C_長い, Get_乱数配列(C_乱数の種, 199)), (C_短い, Get_乱数配列(C_別の乱数の種, 150))]));
        }

        /// <summary>
        /// 分けた配列と残した配列が、元の順のまま 2 つのファイルに書かれることを確かめる
        /// </summary>
        [Fact]
        public void V_分ける_二つのファイルに元の順で書く()
        {
            var (l_最終パス, l_短いパス) = this.Get_パス();
            var l_長い配列 = Get_乱数配列(C_乱数の種, 600);
            var l_短い配列 = Get_乱数配列(C_別の乱数の種, 150);
            var l_残る配列 = Get_乱数配列(C_別の乱数の種, 300);
            using (var l_書き込み = new FastaWriter(l_最終パス))
            {
                l_書き込み.V_書き込み(C_短い, l_短い配列);
                l_書き込み.V_書き込み(C_長い, l_長い配列);
                l_書き込み.V_書き込み(C_環状, l_残る配列);
            }

            Assert.Equal((1, 150L), ShortSequenceSplitter.V_分ける(l_最終パス, l_短いパス));
            Assert.Equal([(C_長い, l_長い配列), (C_環状, l_残る配列)], FastaReader.Get_全エントリ(l_最終パス));
            Assert.Equal([(C_短い, l_短い配列)], FastaReader.Get_全エントリ(l_短いパス));
        }

        /// <summary>
        /// 分けるものが無ければ最終の配列はそのままで、前の実行が残した短い配列のファイルは消すことを確かめる
        /// </summary>
        [Fact]
        public void V_分ける_分けるものが無ければ前の分を消す()
        {
            var (l_最終パス, l_短いパス) = this.Get_パス();
            File.WriteAllText(l_短いパス, C_短い);
            using (var l_書き込み = new FastaWriter(l_最終パス))
            {
                l_書き込み.V_書き込み(C_長い, Get_乱数配列(C_乱数の種, 600));
            }

            var l_元 = File.ReadAllBytes(l_最終パス);
            Assert.Equal((0, 0L), ShortSequenceSplitter.V_分ける(l_最終パス, l_短いパス));
            Assert.Equal(l_元, File.ReadAllBytes(l_最終パス));
            Assert.False(File.Exists(l_短いパス));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 決まった種の乱数で配列を作る
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns></returns>
        private static string Get_乱数配列(int p_種, int p_長さ)
        {
            var l_乱数 = new Random(p_種);
            return string.Create(p_長さ, l_乱数, static (l_塩基列, l_元) =>
            {
                foreach (ref var l_塩基 in l_塩基列)
                {
                    l_塩基 = Consts.塩基文字[l_元.Next(Consts.塩基文字.Length)];
                }
            });
        }

        /// <summary>
        /// 最終の配列と、分けた短い配列のパス
        /// </summary>
        /// <returns></returns>
        private (string A_最終パス, string A_短いパス) Get_パス()
        {
            return (Path.Combine(this._作業ディレクトリ, C_最終のファイル名), Path.Combine(this._作業ディレクトリ, Consts.短い配列ファイル名));
        }

        #endregion
    }
}
