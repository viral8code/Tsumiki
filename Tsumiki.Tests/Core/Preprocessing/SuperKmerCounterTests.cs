using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Tests.Utility;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// 1 回の門をつけて数えても、度数分布・固有 k-mer 数・採用した k-mer と数が、門なしで数えたときと同じになることの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class SuperKmerCounterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの接頭辞
        /// </summary>
        private const string C_作業ディレクトリの接頭辞 = "tsumiki_gate_count_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ライブラリ 1 の R1 のファイル名
        /// </summary>
        private const string C_ファイル名_L1_R1 = "lib1_1.fq";

        /// <summary>
        /// ライブラリ 1 の R2 のファイル名
        /// </summary>
        private const string C_ファイル名_L1_R2 = "lib1_2.fq";

        /// <summary>
        /// ライブラリ 2 の R1 のファイル名
        /// </summary>
        private const string C_ファイル名_L2_R1 = "lib2_1.fq";

        /// <summary>
        /// ライブラリ 2 の R2 のファイル名
        /// </summary>
        private const string C_ファイル名_L2_R2 = "lib2_2.fq";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// 束に分けて数えた索引の置き場
        /// </summary>
        private const string C_項目_gate = "gate";

        /// <summary>
        /// 1 つずつ数えた索引の置き場
        /// </summary>
        private const string C_項目_plain = "plain";

        /// <summary>
        /// パスの区切り
        /// </summary>
        private const string C_パスの区切り = ",";

        /// <summary>
        /// Phred オフセット
        /// </summary>
        private const int C_Phred = 33;

        /// <summary>
        /// 高い品質の文字
        /// </summary>
        private const char C_高い品質 = 'I';

        /// <summary>
        /// 品質の下限を下回る文字
        /// </summary>
        private const char C_低い品質 = '!';

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 3_000;

        /// <summary>
        /// ファイルごとのゲノム由来のリードの本数
        /// </summary>
        private const int C_ファイルごとのリード数 = 120;

        /// <summary>
        /// リードの長さのうち k を超える分
        /// </summary>
        private const int C_リードの余り長 = 60;

        /// <summary>
        /// 確かめに使うカットオフ
        /// </summary>
        private const ulong C_カットオフ = 2UL;

        /// <summary>
        /// 1 回だけの k-mer も残す明示のカットオフ
        /// </summary>
        private const ulong C_1回だけも残すカットオフ = 1UL;

        /// <summary>
        /// 1 回だけの k-mer を残さない明示のカットオフ
        /// </summary>
        private const ulong C_1回だけを残さない明示のカットオフ = 3UL;

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 誤りの無いリードを取るゲノムの長さ
        /// </summary>
        private const int C_誤りの無いゲノム長 = 20_000;

        /// <summary>
        /// 誤りの無いリードの長さ
        /// </summary>
        private const int C_誤りの無いリード長 = 100;

        /// <summary>
        /// 誤りの無いリードの数 (深さ 10x)
        /// </summary>
        private const int C_誤りの無いリード数 = 2_000;

        #endregion

        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの接頭辞 + Guid.NewGuid().ToString(C_GUID書式));

        /// <summary>
        /// 元の実行時引数
        /// </summary>
        private readonly Parameters _元の設定 = ConfigurationManager.A_実行時引数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを用意する
        /// </summary>
        public SuperKmerCounterTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 束に分けた数えと 1 つずつの数えで、度数分布 (キーの並びも)・固有 k-mer 数・採用した k-mer と数が同じで、置いた k-mer が期待どおりに数えられる
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        [Theory]
        [InlineData(21)]
        [InlineData(63)]
        [InlineData(139)]
        public void V_束に分けても1つずつ数えた結果と同じ(int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = p_k長, A_スレッド数 = 4 };
            var (l_ファイル群, l_リード群, l_置いた) = this.Get_入力(p_k長);
            using var l_束分け = KmerCounting.Get_数えた索引(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, p_k長, l_ファイル群, p_Is1回も残す: false);
            using var l_1つずつ = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, p_k長);
            foreach (var (l_パス, l_Phred) in l_ファイル群)
            {
                KmerCounting.V_読込_リードファイル(l_パス, l_1つずつ, l_Phred);
            }

            Assert.True(l_束分け.A_残さなかった数 > 0L);
            Assert.Equal(0L, l_1つずつ.A_残さなかった数);
            Assert.Equal(l_1つずつ.Get_出現回数ヒストグラム().ToList(), l_束分け.Get_出現回数ヒストグラム().ToList());
            l_束分け.V_適用_カットオフ(C_カットオフ);
            l_1つずつ.V_適用_カットオフ(C_カットオフ);
            Assert.Equal(l_1つずつ.A_出現回数ヒストグラム.ToList(), l_束分け.A_出現回数ヒストグラム.ToList());
            Assert.Equal(l_1つずつ.A_出現回数ヒストグラム.GetValueOrDefault(1UL, 0L), l_束分け.A_残さなかった数);
            foreach (var l_配列 in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    if (!l_塩基列.AsSpan(l_塩基列の位置, p_k長).Contains(Consts.無効な塩基))
                    {
                        Assert.Equal(l_1つずつ.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, p_k長)), l_束分け.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, p_k長)));
                    }
                }
            }

            Assert.Equal(2UL, l_束分け.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_R1とR2)));
            Assert.Equal(2UL, l_束分け.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_順と逆)));
            Assert.Equal(2UL, l_束分け.Get_カバレッジ(Util.V_変換_塩基列(Util.V_逆相補_曖昧塩基あり(l_置いた.A_順と逆))));
            Assert.Equal(2UL, l_束分け.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_ライブラリをまたぐ)));
            Assert.Equal(0UL, l_束分け.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_1回だけ)));
        }

        /// <summary>
        /// 束を組に分けてリードを読み直しても、1 回だけの k-mer を残しても残さなくても、信頼できる k-mer の並び・深さ・度数分布・種類数が、1 つずつ数えた結果と同じになる
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        /// <param name="p_組の数">束を分ける組の数</param>
        /// <param name="p_一度に数える上限">1 つの束を一度に数える k-mer の延べ数の上限</param>
        [Theory]
        [InlineData(9, 1, long.MaxValue)]
        [InlineData(21, 1, long.MaxValue)]
        [InlineData(21, 3, long.MaxValue)]
        [InlineData(32, 1, long.MaxValue)]
        [InlineData(33, 1, long.MaxValue)]
        [InlineData(64, 2, long.MaxValue)]
        [InlineData(65, 1, long.MaxValue)]
        [InlineData(128, 1, long.MaxValue)]
        [InlineData(129, 1, long.MaxValue)]
        [InlineData(191, 3, long.MaxValue)]
        [InlineData(263, 1, long.MaxValue)]
        [InlineData(9, 1, 1L)]
        [InlineData(21, 3, 5L)]
        [InlineData(33, 1, 5L)]
        [InlineData(65, 1, 5L)]
        [InlineData(128, 1, 5L)]
        [InlineData(129, 1, 5L)]
        [InlineData(191, 3, 5L)]
        public void V_組に分けて読み直しても1つずつ数えた結果と同じ(int p_k長, int p_組の数, long p_一度に数える上限)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = p_k長, A_スレッド数 = 3 };
            var (l_ファイル群, _, _) = this.Get_入力(p_k長);
            foreach (var l_Is1回も残す in new[] { false, true })
            {
                var l_カットオフ = l_Is1回も残す ? C_1回だけも残すカットオフ : C_カットオフ;
                using var l_1つずつ = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, p_k長);
                foreach (var (l_パス, l_Phred) in l_ファイル群)
                {
                    KmerCounting.V_読込_リードファイル(l_パス, l_1つずつ, l_Phred);
                }

                var l_レコード群 = l_ファイル群.Select(static x => ((Func<IEnumerable<(string A_配列, string A_クオリティ)>>)(() => Get_レコード列(x.A_パス)), x.A_Phredオフセット + ConfigurationManager.A_実行時引数.A_クオリティカットオフ)).ToList();
                var l_数えた結果 = SuperKmerCounter.Get_数えた結果(l_レコード群, p_k長, p_組の数, 3, l_Is1回も残す, false, this._作業ディレクトリ, p_一度に数える上限: p_一度に数える上限);
                var l_度数だけ = SuperKmerCounter.Get_数えた結果(l_レコード群, p_k長, p_組の数, 3, l_Is1回も残す, true, this._作業ディレクトリ, p_一度に数える上限: p_一度に数える上限);
                Assert.Equal(p_組の数, l_数えた結果.A_通しの数);
                Assert.Null(l_度数だけ.A_シャード別);
                Assert.Equal(l_1つずつ.Get_出現回数ヒストグラム().ToList(), l_数えた結果.A_度数分布.ToList());
                Assert.Equal(l_数えた結果.A_度数分布.ToList(), l_度数だけ.A_度数分布.ToList());
                using var l_束分け = new TrustedKmerIndex(this._作業ディレクトリ, p_k長, l_数えた結果);
                l_1つずつ.V_適用_カットオフ(l_カットオフ, 1UL);
                l_束分け.V_適用_カットオフ(l_カットオフ, 1UL);
                Assert.Equal(l_1つずつ.A_出現回数ヒストグラム.ToList(), l_束分け.A_出現回数ヒストグラム.ToList());
                var l_期待 = l_1つずつ.Get_信頼kmer一覧().Select(x => (string.Concat(x.Select(Util.Get_塩基文字)), l_1つずつ.Get_カバレッジ(x))).ToList();
                Assert.NotEmpty(l_期待);
                Assert.Equal(l_期待, l_束分け.Get_信頼kmer一覧().Select(x => (string.Concat(x.Select(Util.Get_塩基文字)), l_束分け.Get_カバレッジ(x))));
            }
        }

        /// <summary>
        /// 組の数は、見込みの大きさが予算に収まれば 1 で、超えた分だけ増える
        /// </summary>
        [Fact]
        public void V_組の数は予算を超えた分だけ増える()
        {
            Assert.Equal(1, SuperKmerCounter.Get_組の数(1_000_000L, 2_000_000L));
            Assert.Equal(3, SuperKmerCounter.Get_組の数(1_000_000L, 500_000L));
            Assert.Equal(1, SuperKmerCounter.Get_組の数(1_000_000L, 0L));
        }

        /// <summary>
        /// 中間データの置き場 (-inmem) にだけあるファイルも、束に分けて、1 つずつ数えたときと同じ度数分布に数えられる
        /// </summary>
        [Fact]
        public void V_置き場にだけあるファイルも束に分けて数えられる()
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4 };
            var (l_ファイル群, _, _) = this.Get_入力(C_k長);
            中間データ置き場.A_Is有効 = true;
            foreach (var (l_パス, _) in l_ファイル群)
            {
                中間データ置き場.V_取り込み(l_パス);
                File.Delete(l_パス);
            }

            using var l_束分け = KmerCounting.Get_数えた索引(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, C_k長, l_ファイル群, p_Is1回も残す: false);
            using var l_1つずつ = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, C_k長);
            foreach (var (l_パス, l_Phred) in l_ファイル群)
            {
                KmerCounting.V_読込_リードファイル(l_パス, l_1つずつ, l_Phred);
            }

            Assert.True(l_束分け.A_残さなかった数 > 0L);
            Assert.Equal(l_1つずつ.Get_出現回数ヒストグラム().ToList(), l_束分け.Get_出現回数ヒストグラム().ToList());
        }

        /// <summary>
        /// カットオフ 1 を明示すると、1 回しか出ない k-mer も採用する
        /// </summary>
        [Fact]
        public void V_カットオフ1の明示では1回だけのkmerも残す()
        {
            var l_設定 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4, A_kmerカットオフ = C_1回だけも残すカットオフ };
            ConfigurationManager.A_実行時引数 = l_設定;
            var (l_ファイル群, _, l_置いた) = this.Get_入力(C_k長);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(this._作業ディレクトリ, C_k長, l_ファイル群, l_設定);
            Assert.Equal(0L, l_索引.A_残さなかった数);
            Assert.Equal(C_1回だけも残すカットオフ, l_設定.A_kmerカットオフ);
            l_索引.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            Assert.Equal(1UL, l_索引.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_1回だけ)));
        }

        /// <summary>
        /// 2 以上のカットオフを明示すると 1 回しか出ない k-mer を残さず、カットオフはそのまま
        /// </summary>
        [Fact]
        public void V_カットオフ3の明示では1回だけのkmerを残さない()
        {
            var l_設定 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4, A_kmerカットオフ = C_1回だけを残さない明示のカットオフ };
            ConfigurationManager.A_実行時引数 = l_設定;
            var (l_ファイル群, _, _) = this.Get_入力(C_k長);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(this._作業ディレクトリ, C_k長, l_ファイル群, l_設定);
            Assert.True(l_索引.A_残さなかった数 > 0L);
            Assert.Equal(C_1回だけを残さない明示のカットオフ, l_設定.A_kmerカットオフ);
        }

        /// <summary>
        /// 設定のリードを束に分けて数えた索引が、1 つずつ数える V_読込_リードペア で数えた索引と、度数分布・採用した k-mer と数が同じ
        /// </summary>
        /// <param name="p_Isペアエンド">2 つのライブラリのペアで数えるか (偽なら R1 の 1 本だけ)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void V_リードペアを束に分けても1つずつ数えた結果と同じ(bool p_Isペアエンド)
        {
            var (l_ファイル群, l_リード群, _) = this.Get_入力(C_k長);
            var l_設定 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4, A_kmerカットオフ = C_カットオフ, A_順リードのパス = p_Isペアエンド ? l_ファイル群[0].A_パス + C_パスの区切り + l_ファイル群[2].A_パス : l_ファイル群[0].A_パス };
            if (p_Isペアエンド)
            {
                l_設定.A_逆リードのパス = l_ファイル群[1].A_パス + C_パスの区切り + l_ファイル群[3].A_パス;
            }

            ConfigurationManager.A_実行時引数 = l_設定;
            using var l_束分け = KmerCounting.Get_カットオフを決めた索引_リードペア(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, C_k長, l_設定, p_Is進行状況出力: true);
            using var l_1つずつ = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, C_k長);
            KmerCounting.V_読込_リードペア(l_設定, l_1つずつ);
            Assert.True(l_束分け.A_残さなかった数 > 0L);
            Assert.Equal(l_1つずつ.Get_出現回数ヒストグラム().ToList(), l_束分け.Get_出現回数ヒストグラム().ToList());
            l_束分け.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            l_1つずつ.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            Assert.Equal(l_1つずつ.A_出現回数ヒストグラム.ToList(), l_束分け.A_出現回数ヒストグラム.ToList());
            foreach (var l_配列 in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + C_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    if (!l_塩基列.AsSpan(l_塩基列の位置, C_k長).Contains(Consts.無効な塩基))
                    {
                        Assert.Equal(l_1つずつ.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)), l_束分け.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)));
                    }
                }
            }
        }

        /// <summary>
        /// 明示でないカットオフは 1 回だけの k-mer を残さずに数え、2 未満に決まると残して数え直して 1 回しか出ない k-mer も採用し、2 回目の決定でカットオフが変わらない
        /// </summary>
        /// <param name="p_期待のカットオフ">決まるはずのカットオフ</param>
        /// <param name="p_Is数え直す">残して数え直すはずか (誤りの無いリードを足すと混合モデルが 1 に決め、足さなければ決まらずに既定の 2 になる)</param>
        [Theory]
        [InlineData(1UL, true)]
        [InlineData(2UL, false)]
        public void V_自動のカットオフが2未満なら1回だけのkmerも残して数え直す(ulong p_期待のカットオフ, bool p_Is数え直す)
        {
            var l_設定 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4 };
            ConfigurationManager.A_実行時引数 = l_設定;
            var l_乱数 = new Random(C_k長);
            var l_1回だけ = Get_乱数の配列(l_乱数, C_k長);
            var l_2回 = Get_乱数の配列(l_乱数, C_k長);
            var l_高い品質のk = new string(C_高い品質, C_k長);
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_L1_R1);
            List<(string A_塩基列, string A_クオリティ)> l_リード群 = [(l_1回だけ, l_高い品質のk), (l_2回, l_高い品質のk), (l_2回, l_高い品質のk)];
            if (p_Is数え直す)
            {
                var l_ゲノム = Get_乱数の配列(l_乱数, C_誤りの無いゲノム長);
                var l_高い品質 = new string(C_高い品質, C_誤りの無いリード長);
                l_リード群.AddRange(Enumerable.Range(0, C_誤りの無いリード数).Select(_ => (l_ゲノム.Substring(l_乱数.Next(C_誤りの無いゲノム長 - C_誤りの無いリード長 + 1), C_誤りの無いリード長), l_高い品質)));
            }

            V_書く_FASTQ(l_パス, l_リード群);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, C_k長, [(l_パス, C_Phred)], l_設定);
            Assert.False(l_設定.A_Iskmerカットオフ明示指定);
            Assert.Equal(p_期待のカットオフ, l_設定.A_kmerカットオフ);
            Assert.Equal(p_Is数え直す ? 0L : 1L, l_索引.A_残さなかった数);
            l_索引.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            Assert.Equal(p_Is数え直す ? 1UL : 0UL, l_索引.Get_カバレッジ(Util.V_変換_塩基列(l_1回だけ)));
            Assert.Equal(2UL, l_索引.Get_カバレッジ(Util.V_変換_塩基列(l_2回)));
        }

        /// <summary>
        /// 設定の全ライブラリの R1・R2 を、ライブラリの順に Phred オフセットと組にして並べる
        /// </summary>
        [Fact]
        public void V_ファイル群はライブラリの順にR1とR2を並べる()
        {
            var (l_ファイル群, _, _) = this.Get_入力(21);
            var l_設定 = new Parameters
            {
                A_順リードのパス = l_ファイル群[0].A_パス + C_パスの区切り + l_ファイル群[2].A_パス,
                A_逆リードのパス = l_ファイル群[1].A_パス + C_パスの区切り + l_ファイル群[3].A_パス
            };
            List<(string A_パス, int A_Phredオフセット)> l_期待 = [(l_ファイル群[0].A_パス, l_設定.Get_Phredオフセット(0)), (l_ファイル群[1].A_パス, l_設定.Get_Phredオフセット(0)), (l_ファイル群[2].A_パス, l_設定.Get_Phredオフセット(1)), (l_ファイル群[3].A_パス, l_設定.Get_Phredオフセット(1))];
            Assert.Equal(l_期待, KmerCounting.Get_ファイル群(l_設定));
            var l_単一 = new Parameters { A_順リードのパス = l_ファイル群[0].A_パス };
            List<(string A_パス, int A_Phredオフセット)> l_単一の期待 = [(l_ファイル群[0].A_パス, l_単一.Get_Phredオフセット(0))];
            Assert.Equal(l_単一の期待, KmerCounting.Get_ファイル群(l_単一));
        }

        /// <summary>
        /// 作業ディレクトリを消し、実行時引数を戻す
        /// </summary>
        public void Dispose()
        {
            ConfigurationManager.A_実行時引数 = this._元の設定;
            中間データ置き場.A_Is有効 = false;
            中間データ置き場.V_消去();
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// FASTQ の配列と品質を順に返す
        /// </summary>
        /// <param name="p_パス"></param>
        /// <returns></returns>
        private static IEnumerable<(string A_配列, string A_クオリティ)> Get_レコード列(string p_パス)
        {
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                var (_, l_配列, l_クオリティ) = l_読み込み.Get_次のレコード();
                yield return (l_配列, l_クオリティ);
            }
        }

        /// <summary>
        /// 長さ k の乱数の配列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns>ACGT の配列</returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)])]);
        }

        /// <summary>
        /// FASTQ を書く
        /// </summary>
        /// <param name="p_パス">書き出し先</param>
        /// <param name="p_リード群">配列と品質の組</param>
        private static void V_書く_FASTQ(string p_パス, List<(string A_配列, string A_クオリティ)> p_リード群)
        {
            File.WriteAllLines(p_パス, p_リード群.SelectMany((x, i) => new[] { $"@r{i}", x.A_配列, C_FASTQ品質区切り, x.A_クオリティ }));
        }

        /// <summary>
        /// 2 つのライブラリの R1・R2 を書き、置いた k-mer を返す<br/>R1 と R2 に 1 回ずつ、順鎖と逆相補で 1 回ずつ、ライブラリをまたいで 1 回ずつ、1 回だけ、の 4 つを長さ k のリードで置く
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        /// <returns>ファイル群、全リードの配列、置いた k-mer</returns>
        private (List<(string A_パス, int A_Phredオフセット)> A_ファイル群, List<string> A_リード群, (string A_R1とR2, string A_順と逆, string A_ライブラリをまたぐ, string A_1回だけ) A_置いた) Get_入力(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_ゲノム = Get_乱数の配列(l_乱数, C_ゲノム長);
            var l_置いた = (A_R1とR2: Get_乱数の配列(l_乱数, p_k長), A_順と逆: Get_乱数の配列(l_乱数, p_k長), A_ライブラリをまたぐ: Get_乱数の配列(l_乱数, p_k長), A_1回だけ: Get_乱数の配列(l_乱数, p_k長));
            var l_名前群 = new[] { C_ファイル名_L1_R1, C_ファイル名_L1_R2, C_ファイル名_L2_R1, C_ファイル名_L2_R2 };
            var l_ファイル別 = l_名前群.Select(_ => new List<(string A_配列, string A_クオリティ)>()).ToArray();
            var l_長さ = p_k長 + C_リードの余り長;
            for (var l_名前群の番号 = 0; l_名前群の番号 < l_名前群.Length; l_名前群の番号++)
            {
                for (var l_ファイルごとのリード = 0; l_ファイルごとのリード < C_ファイルごとのリード数; l_ファイルごとのリード++)
                {
                    var l_配列 = l_ゲノム.Substring(l_乱数.Next(C_ゲノム長 - l_長さ), l_長さ).ToCharArray();
                    var l_クオリティ = Enumerable.Repeat(C_高い品質, l_長さ).ToArray();
                    if (l_ファイルごとのリード % 3 == 0)
                    {
                        l_配列[l_乱数.Next(l_長さ)] = Consts.塩基文字[l_乱数.Next(4)];
                    }

                    if (l_ファイルごとのリード % 5 == 0)
                    {
                        l_配列[l_乱数.Next(l_長さ)] = 'N';
                    }

                    if (l_ファイルごとのリード % 7 == 0)
                    {
                        l_クオリティ[l_乱数.Next(l_長さ)] = C_低い品質;
                    }

                    l_ファイル別[l_名前群の番号].Add((new string(l_配列), new string(l_クオリティ)));
                }
            }

            var l_高い品質のk = new string(C_高い品質, p_k長);
            l_ファイル別[0].Add((l_置いた.A_R1とR2, l_高い品質のk));
            l_ファイル別[1].Add((l_置いた.A_R1とR2, l_高い品質のk));
            l_ファイル別[0].Add((l_置いた.A_順と逆, l_高い品質のk));
            l_ファイル別[0].Add((Util.V_逆相補_曖昧塩基あり(l_置いた.A_順と逆), l_高い品質のk));
            l_ファイル別[0].Add((l_置いた.A_ライブラリをまたぐ, l_高い品質のk));
            l_ファイル別[2].Add((l_置いた.A_ライブラリをまたぐ, l_高い品質のk));
            l_ファイル別[1].Add((l_置いた.A_1回だけ, l_高い品質のk));
            List<(string A_パス, int A_Phredオフセット)> l_ファイル群 = [];
            for (var l_名前群の番号 = 0; l_名前群の番号 < l_名前群.Length; l_名前群の番号++)
            {
                var l_パス = Path.Combine(this._作業ディレクトリ, l_名前群[l_名前群の番号]);
                V_書く_FASTQ(l_パス, l_ファイル別[l_名前群の番号]);
                l_ファイル群.Add((l_パス, C_Phred));
            }

            return (l_ファイル群, [.. l_ファイル別.SelectMany(x => x.Select(y => y.A_配列))], l_置いた);
        }

        #endregion
    }
}
