using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Tests.Utility;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// リードを配列に置いて場所の本数で数えても、数えた結果と救済の結果が、リードを全部読んだときと同じになることの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class PlacedReadStoreTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの接頭辞
        /// </summary>
        private const string C_作業ディレクトリの接頭辞 = "tsumiki_placed_read_tests_";

        /// <summary>
        /// R1 のファイル名
        /// </summary>
        private const string C_ファイル名_R1 = "reads_1.fq";

        /// <summary>
        /// R2 のファイル名
        /// </summary>
        private const string C_ファイル名_R2 = "reads_2.fq";

        /// <summary>
        /// 配列のファイル名
        /// </summary>
        private const string C_ファイル名_配列 = "contigs.fasta";

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 6_000;

        /// <summary>
        /// 反復の長さ
        /// </summary>
        private const int C_反復の長さ = 400;

        /// <summary>
        /// ファイルごとのリードの数 (所々が 1 回しか読まれない深さにする)
        /// </summary>
        private const int C_ファイルごとのリード数 = 110;

        /// <summary>
        /// 乱数シードを替えて確かめる回数
        /// </summary>
        private const int C_乱数の回数 = 8;

        /// <summary>
        /// 確かめに使うカットオフ
        /// </summary>
        private const ulong C_カットオフ = 3UL;

        /// <summary>
        /// 品質の下限を下回る文字
        /// </summary>
        private const char C_低い品質 = '!';

        /// <summary>
        /// 高い品質の文字
        /// </summary>
        private const char C_高い品質 = 'I';

        #endregion

        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの接頭辞 + Guid.NewGuid().ToString());

        /// <summary>
        /// 元の実行時引数
        /// </summary>
        private readonly Parameters _元の設定 = ConfigurationManager.A_実行時引数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリと控えの置き場所を用意する
        /// </summary>
        public PlacedReadStoreTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, "cache");
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 置いた結果と設定を戻し、作業ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            PlacedReadStore.V_消去();
            塩基列控え.V_全消去();
            塩基列控え.A_置き場所 = null;
            ConfigurationManager.A_実行時引数 = this._元の設定;
            Directory.Delete(this._作業ディレクトリ, true);
            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 度数分布・信頼できる k-mer の並び・深さ・救済の数が、置く前と同じになる
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        [Theory]
        [InlineData(19)]
        [InlineData(32)]
        [InlineData(45)]
        [InlineData(64)]
        [InlineData(101)]
        [InlineData(128)]
        [InlineData(151)]
        public void V_置いて数えても全部読んだときと同じ(int p_k長)
        {
            var l_救済数の計 = 0L;
            for (var l_回 = 0; l_回 < C_乱数の回数; l_回++)
            {
                var (l_引数, l_配列パス) = this.Get_入力((p_k長 * 100) + l_回, C_高い品質);
                var (l_期待_度数, l_期待_一覧, l_期待_救済数) = this.Get_結果(l_引数, p_k長);
                PlacedReadStore.V_登録(l_引数, l_配列パス, p_k長);
                var l_置いた = PlacedReadStore.Get_使える分(KmerCounting.Get_ファイル群(l_引数));
                Assert.NotNull(l_置いた);
                Assert.InRange(l_置いた.A_置いた本数, C_ファイルごとのリード数 / 2, (C_ファイルごとのリード数 * 2) - 1);
                Assert.InRange(l_置いた.A_残りの割合, 0.01D, 0.75D);
                var (l_度数, l_一覧, l_救済数) = this.Get_結果(l_引数, p_k長);
                Assert.Equal(l_期待_度数, l_度数);
                Assert.NotEmpty(l_期待_一覧);
                Assert.Equal(l_期待_一覧, l_一覧);
                Assert.Equal(l_期待_救済数, l_救済数);
                l_救済数の計 += l_救済数;
            }

            Assert.True(l_救済数の計 > 0L);
        }

        /// <summary>
        /// 束を組に分けて読み直しても、置く前と同じ度数分布になる
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        [Theory]
        [InlineData(33)]
        [InlineData(151)]
        public void V_組に分けても全部読んだときと同じ(int p_k長)
        {
            var (l_引数, l_配列パス) = this.Get_入力(11, C_高い品質);
            var l_ファイル群 = KmerCounting.Get_ファイル群(l_引数);
            var l_期待 = SuperKmerCounter.Get_数えた結果(Get_レコード群(l_ファイル群.Select(static x => 塩基列控え.Get_塩基列(x.A_パス))), p_k長, 1, 3, true, true, this._作業ディレクトリ);
            PlacedReadStore.V_登録(l_引数, l_配列パス, p_k長);
            var l_置いた = PlacedReadStore.Get_使える分(l_ファイル群)!;
            var l_結果 = SuperKmerCounter.Get_数えた結果(Get_レコード群(l_置いた.A_残りの控えパス群.Select(塩基列控え.Get_控えの塩基列)), p_k長, 3, 3, true, true, this._作業ディレクトリ, l_置いた);
            Assert.Equal(3, l_結果.A_通しの数);
            Assert.Equal(l_期待.A_度数分布.ToList(), l_結果.A_度数分布.ToList());
        }

        /// <summary>
        /// 全長で一致する所のあるリードは必ず置き、無いリードは残す。置いた場所の配列はリードかその逆相補と同じ
        /// </summary>
        [Fact]
        public void V_一致する所があるリードだけを置く()
        {
            var (l_引数, l_配列パス) = this.Get_入力(21, C_高い品質);
            var l_パス群 = KmerCounting.Get_ファイル群(l_引数).Select(static x => x.A_パス).ToList();
            var l_片群 = FastaReader.Get_全エントリ(l_配列パス).SelectMany(static x => x.A_配列.Split('N')).Where(static x => x.Length >= ReadPlacer.C_置くリードの長さの下限).ToList();
            var l_置いた = ReadPlacer.Get_置いた結果(FastaReader.Get_全エントリ(l_配列パス).Select(static x => x.A_配列), l_パス群, 3);
            Assert.Equal(l_片群, l_置いた.A_片群);
            var l_残りの期待 = l_パス群.SelectMany(塩基列控え.Get_塩基列).Where(x => x.Length < ReadPlacer.C_置くリードの長さの下限 || x.Contains('N') || !l_片群.Any(y => y.Contains(x) || y.Contains(Util.V_逆相補(x)))).Order(StringComparer.Ordinal).ToList();
            var l_残り = l_置いた.A_残りの控えパス群.SelectMany(塩基列控え.Get_控えの塩基列).Order(StringComparer.Ordinal).ToList();
            Assert.Equal(l_残りの期待, l_残り);
            Assert.Equal((C_ファイルごとのリード数 * 2) - l_残り.Count, l_置いた.A_置いた本数);
        }

        /// <summary>
        /// 範囲を丸ごと含む本数と、k-mer ごとの本数が、1 本ずつ見た数と同じになる
        /// </summary>
        [Fact]
        public void V_含む本数は1本ずつ見た数と同じ()
        {
            var l_乱数 = new Random(5);
            var l_場所群 = Enumerable.Range(0, 200).Select(_ => l_乱数.Next(20, 150)).Select(x => new リードの置き場所(0, l_乱数.Next(500 - x + 1), x)).ToList();
            var l_置いた = new 置いたリード([new string('A', 500)], [l_場所群], [], 0L);
            for (var l_回 = 0; l_回 < 500; l_回++)
            {
                var l_長さ = l_乱数.Next(1, 170);
                var l_開始 = l_乱数.Next(500 - l_長さ + 1);
                var l_期待 = l_場所群.Count(x => x.A_開始 <= l_開始 && x.A_開始 + x.A_長さ >= l_開始 + l_長さ);
                Assert.Equal(l_期待, l_置いた.Get_含む本数(0, l_開始, l_開始 + l_長さ));
                Assert.Equal(l_期待, l_置いた.Get_本数列(0, l_長さ)?[l_開始] ?? 0);
            }
        }

        /// <summary>
        /// 品質の下限で N に変わる塩基があれば、リードを置かない
        /// </summary>
        [Fact]
        public void V_低い品質があれば置かない()
        {
            var (l_引数, l_配列パス) = this.Get_入力(31, C_低い品質);
            PlacedReadStore.V_登録(l_引数, l_配列パス, 21);
            Assert.Null(PlacedReadStore.Get_使える分(KmerCounting.Get_ファイル群(l_引数)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 高い品質だけを付けたレコードの供給元
        /// </summary>
        /// <param name="p_配列群">ファイルごとの塩基列</param>
        /// <returns></returns>
        private static List<(Func<IEnumerable<(string A_配列, string A_クオリティ)>>, int)> Get_レコード群(IEnumerable<IEnumerable<string>> p_配列群)
        {
            return [.. p_配列群.Select(static x => ((Func<IEnumerable<(string A_配列, string A_クオリティ)>>)(() => x.Select(static y => (y, new string(C_高い品質, y.Length)))), 0))];
        }

        /// <summary>
        /// 今の設定で数え、カットオフのあとに救済した結果
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_k長"></param>
        /// <returns>度数分布、救済のあとの信頼できる k-mer と深さ、救済した数</returns>
        private (List<KeyValuePair<ulong, long>> A_度数, List<(string A_kmer, ulong A_深さ)> A_一覧, long A_救済数) Get_結果(Parameters p_引数, int p_k長)
        {
            using var l_索引 = KmerCounting.Get_数えた索引(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString())).FullName, p_k長, KmerCounting.Get_ファイル群(p_引数), p_Is1回も残す: false);
            var l_度数 = l_索引.Get_出現回数ヒストグラム().ToList();
            l_索引.V_適用_カットオフ(C_カットオフ);
            var l_救済数 = MercyKmerRescuer.Get_救済数(p_引数, l_索引, p_k長);
            return (l_度数, l_索引.Get_信頼kmer一覧().Select(x => (string.Concat(x.Select(Util.Get_塩基文字)), l_索引.Get_カバレッジ(x))).Order().ToList(), l_救済数);
        }

        /// <summary>
        /// 反復を持つゲノムから、誤り・曖昧塩基・逆向き・短いものを含むリードと、N と重複を含む配列を作り、控えを作り終えておく
        /// </summary>
        /// <param name="p_乱数シード"></param>
        /// <param name="p_末尾の品質">1 本目のリードの末尾の品質の文字</param>
        /// <returns></returns>
        private (Parameters A_引数, string A_配列パス) Get_入力(int p_乱数シード, char p_末尾の品質)
        {
            var l_乱数 = new Random(p_乱数シード);
            var l_ゲノム = string.Concat(Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            l_ゲノム = l_ゲノム[..4_000] + l_ゲノム.Substring(1_000, C_反復の長さ) + l_ゲノム[(4_000 + C_反復の長さ)..];
            var l_パス群 = new[] { C_ファイル名_R1, C_ファイル名_R2 }.Select(x => Path.Combine(this._作業ディレクトリ, $"{p_乱数シード}_{x}")).ToArray();
            foreach (var l_パス in l_パス群)
            {
                using var l_書き込み = new StreamWriter(l_パス);
                for (var l_番号 = 0; l_番号 < C_ファイルごとのリード数; l_番号++)
                {
                    var l_長さ = l_番号 % 10 == 0 ? l_乱数.Next(20, 60) : l_乱数.Next(180, 260);
                    var l_リード = l_ゲノム.Substring(l_乱数.Next(l_ゲノム.Length - l_長さ + 1), l_長さ).ToCharArray();
                    if (l_番号 % 4 == 1)
                    {
                        l_リード[l_乱数.Next(l_長さ)] = l_番号 % 8 == 1 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }

                    var l_配列 = l_乱数.Next(2) == 0 ? new string(l_リード) : Util.V_逆相補_曖昧塩基あり(new string(l_リード));
                    l_書き込み.Write($"@r{l_番号}\n{l_配列}\n+\n{new string(C_高い品質, l_長さ - 1)}{(l_番号 == 0 ? p_末尾の品質 : C_高い品質)}\n");
                }
            }

            var l_配列パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_配列);
            File.WriteAllText(l_配列パス, $">1\n{l_ゲノム[..2_500]}{new string('N', 50)}{l_ゲノム[2_550..5_000]}\n>2\n{Util.V_逆相補(l_ゲノム[4_800..5_900])}\n>3\n{l_ゲノム[..300]}\n>4\n{l_ゲノム[..40]}\n");
            var l_引数 = new Parameters { A_順リードのパス = l_パス群[0], A_逆リードのパス = l_パス群[1], A_スレッド数 = 3 };
            ConfigurationManager.A_実行時引数 = l_引数;
            foreach (var l_パス in l_パス群)
            {
                Assert.Equal(C_ファイルごとのリード数, 塩基列控え.Get_塩基列(l_パス).Count());
            }

            return (l_引数, l_配列パス);
        }

        #endregion
    }
}
