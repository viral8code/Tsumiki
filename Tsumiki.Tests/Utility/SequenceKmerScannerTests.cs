using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 配列の上の k-mer を転がして引いた結果が、1 つずつ引いた結果と同じになることの検証
    /// </summary>
    public class SequenceKmerScannerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_sequence_scanner_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 並列度
        /// </summary>
        private const int C_スレッド数 = 4;

        /// <summary>
        /// 並列の区切りを 2 回跨ぐ配列の長さ
        /// </summary>
        private const int C_区切りを跨ぐ長さ = 70_000;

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
        public SequenceKmerScannerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_一時ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));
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
        }

        /// <summary>
        /// 位置ごとの出現回数と平均が、1 つずつ引いた値と同じで、N を含む窓は 0 になる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_位置ごとの出現回数は1つずつ引いた値と同じ(int p_k長)
        {
            var l_共通 = Get_乱数配列(700, p_k長);
            var l_別 = Get_乱数配列(700, p_k長 + 1);
            using var l_索引 = this.V_構築_索引(p_k長, l_共通 + l_別, l_共通, Util.V_逆相補(l_別));
            var l_乱れ = l_共通[..350] + "N" + l_共通[350..] + "NNNNN" + l_別;
            string[] l_配列群 = [l_共通 + l_別, l_乱れ, Util.V_逆相補(l_共通), Get_乱数配列(400, 7)];
            var l_並び群 = SequenceKmerScanner.Get_カバレッジ列群(l_索引, l_配列群, C_スレッド数);
            for (var l_番号 = 0; l_番号 < l_配列群.Length; l_番号++)
            {
                var l_期待 = Get_1つずつ引いた値(l_索引, l_配列群[l_番号], p_k長);
                Assert.Equal(l_期待, l_並び群[l_番号]);
                Assert.Equal(l_期待, SequenceKmerScanner.Get_カバレッジ列(l_索引, l_配列群[l_番号]));
            }

            Assert.Contains(l_並び群[1], static x => x > 1);
            string[] l_短い配列を足した群 = [.. l_配列群, l_共通[..(p_k長 - 1)]];
            Assert.Equal([.. l_並び群.Select(static x => x.Average()), 0D], SequenceKmerScanner.Get_平均カバレッジ群(l_索引, l_短い配列を足した群, C_スレッド数));
        }

        /// <summary>
        /// 並列の区切りを跨ぐ長い配列でも、位置ごとの出現回数が 1 つずつ引いた値と同じになる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(191)]
        public void V_区切りを跨ぐ長い配列でも1つずつ引いた値と同じ(int p_k長)
        {
            var l_配列 = Get_乱数配列(C_区切りを跨ぐ長さ, 91);
            using var l_索引 = this.V_構築_索引(p_k長, l_配列, l_配列[20_000..50_000]);
            var l_並び = Assert.Single(SequenceKmerScanner.Get_カバレッジ列群(l_索引, [l_配列], C_スレッド数));
            Assert.Equal(Get_1つずつ引いた値(l_索引, l_配列, p_k長), l_並び);
            var (l_延べ数, l_集合に無い種類数) = SequenceKmerScanner.V_数える(l_索引, [l_配列], C_スレッド数);
            Assert.Equal(l_並び.Length, l_延べ数);
            Assert.Equal(0L, l_集合に無い種類数);
            Assert.Equal(l_延べ数, l_索引.Get_カバレッジと配列の数一覧().Sum(static x => x.A_配列の数));
        }

        /// <summary>
        /// 配列に出た数が素朴に数えた数と同じで、数を戻すと出現回数が元に戻る
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(55)]
        [InlineData(97)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_配列に出た数は素朴に数えた数と同じで戻せる(int p_k長)
        {
            var l_片 = Get_乱数配列(600, p_k長 + 11);
            var l_出ない片 = Get_乱数配列(500, p_k長 + 12);
            var l_集合に無い片 = Get_乱数配列(300, p_k長 + 13);
            using var l_索引 = this.V_構築_索引(p_k長, l_片, l_片, l_出ない片);
            string[] l_配列群 = [l_片, l_片 + "N" + Util.V_逆相補(l_片), l_集合に無い片, l_集合に無い片];
            var l_前 = l_索引.Get_信頼kmer一覧().Select(x => l_索引.Get_カバレッジ(x)).ToArray();
            var l_素朴 = l_配列群.SelectMany(x => Enumerable.Range(0, x.Length - p_k長 + 1).Select(i => x.Substring(i, p_k長))).Where(static x => !x.Contains('N')).GroupBy(Get_正規形).ToDictionary(static x => x.Key, static x => (long)x.Count());
            var (l_延べ数, l_集合に無い種類数) = SequenceKmerScanner.V_数える(l_索引, l_配列群, C_スレッド数);
            Assert.Equal(l_素朴.Values.Sum(), l_延べ数);
            Assert.Equal(300 - p_k長 + 1, l_集合に無い種類数);
            var l_文字群 = l_索引.Get_信頼kmer一覧().Select(static x => string.Concat(x.Select(Util.Get_塩基文字))).ToArray();
            Assert.Equal(l_文字群.Select((x, i) => (l_前[i], l_素朴.GetValueOrDefault(Get_正規形(x)))), l_索引.Get_カバレッジと配列の数一覧());
            Assert.Equal(l_文字群.Where(x => !l_素朴.ContainsKey(Get_正規形(x))), l_索引.Get_配列に出ないkmer一覧().Select(static x => string.Concat(x.Select(Util.Get_塩基文字))));
            Assert.True(l_索引.Is配列に出た(Util.V_変換_塩基列(l_片[..p_k長])));
            Assert.False(l_索引.Is配列に出た(Util.V_変換_塩基列(l_出ない片[..p_k長])));
            Assert.False(l_索引.Is配列に出た(Util.V_変換_塩基列(l_集合に無い片[..p_k長])));
            SequenceKmerScanner.V_戻す_数(l_索引, l_配列群, C_スレッド数);
            Assert.Equal(l_前, l_索引.Get_信頼kmer一覧().Select(x => l_索引.Get_カバレッジ(x)));
        }

        /// <summary>
        /// 行き止まりの一覧が、1 つずつ出次数を調べたものと、中身も順も同じになる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_行き止まりの一覧は1つずつ調べたものと同じ(int p_k長)
        {
            var l_共通 = Get_乱数配列(500, p_k長 + 21);
            using var l_索引 = this.V_構築_索引(p_k長, l_共通 + Get_乱数配列(400, 1), l_共通 + Get_乱数配列(400, 2), Get_乱数配列(p_k長, 3), Util.V_逆相補(Get_乱数配列(400, 4)));
            List<string> l_期待 = [];
            foreach (var l_kmer in l_索引.Get_信頼kmer一覧())
            {
                var l_逆相補 = Util.V_逆相補(l_kmer.AsSpan()).ToArray();
                l_期待.AddRange(new[] { l_kmer, l_逆相補 }.Where(x => l_索引.Get_出次数(x) == 0).Select(static x => string.Concat(x.Select(Util.Get_塩基文字))));
            }

            Assert.True(l_期待.Count >= 7);
            Assert.Equal(l_期待, l_索引.Get_行き止まり一覧().Select(static x => string.Concat(x.Select(Util.Get_塩基文字))));
        }

        /// <summary>
        /// 詰めた値のまま求めた逆相補が、塩基の並びで求めた逆相補を詰めた値と、1〜128 のすべての長さで同じになる
        /// </summary>
        [Fact]
        public void V_詰めた値の逆相補は塩基の並びの逆相補と同じ()
        {
            for (var l_長さ = 1; l_長さ <= TrustedKmerIndex.C_パック値のk上限; l_長さ++)
            {
                var l_塩基列 = Util.V_変換_塩基列(Get_乱数配列(l_長さ, 1_000 + l_長さ));
                var l_逆相補 = Util.V_逆相補(l_塩基列.AsSpan());
                if (l_長さ <= 32)
                {
                    Assert.Equal(TrustedKmerIndex.Get_パック_小(l_逆相補), TrustedKmerIndex.Get_逆相補_小(TrustedKmerIndex.Get_パック_小(l_塩基列), l_長さ));
                }

                if (l_長さ <= 64)
                {
                    Assert.Equal(TrustedKmerIndex.Get_パック_中(l_逆相補), TrustedKmerIndex.Get_逆相補_中(TrustedKmerIndex.Get_パック_中(l_塩基列), l_長さ));
                }
                else
                {
                    Assert.Equal(TrustedKmerIndex.Get_パック_長(l_逆相補), TrustedKmerIndex.Get_逆相補_長(TrustedKmerIndex.Get_パック_長(l_塩基列), l_長さ));
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_乱数種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_乱数種)
        {
            var l_乱数 = new Random(p_乱数種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列と逆相補のうち、文字の順で小さい方
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static string Get_正規形(string p_配列)
        {
            var l_逆相補 = Util.V_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆相補) <= 0 ? p_配列 : l_逆相補;
        }

        /// <summary>
        /// 位置ごとの k-mer の出現回数を、1 つずつ引いて求める
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>N を含む窓は 0</returns>
        private static int[] Get_1つずつ引いた値(TrustedKmerIndex p_索引, string p_配列, int p_k長)
        {
            return [.. Enumerable.Range(0, p_配列.Length - p_k長 + 1).Select(i => p_配列.AsSpan(i, p_k長).Contains('N') ? 0 : (int)p_索引.Get_カバレッジ(Util.V_変換_塩基列(p_配列.Substring(i, p_k長))))];
        }

        /// <summary>
        /// 配列の k-mer を 2 回ずつ登録した、信頼できる k-mer 集合を作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex V_構築_索引(int p_k長, params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = C_スレッド数
            };
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, p_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
                {
                    l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                    l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                }
            }

            _ = l_索引.V_カットオフ(2UL);
            return l_索引;
        }

        #endregion
    }
}
