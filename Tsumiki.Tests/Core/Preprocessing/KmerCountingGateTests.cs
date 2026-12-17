using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;
using Tsumiki.Tests.Utility;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// 1 回の門をつけて数えても、度数分布・固有 k-mer 数・採用した k-mer と数が、門なしで数えたときと同じになることの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class KmerCountingGateTests : IDisposable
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
        /// 門つきの索引の置き場
        /// </summary>
        private const string C_項目_gate = "gate";

        /// <summary>
        /// 門なしの索引の置き場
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
        /// 門を使わない明示のカットオフ
        /// </summary>
        private const ulong C_門を使わないカットオフ = 1UL;

        /// <summary>
        /// 門を使う明示のカットオフ
        /// </summary>
        private const ulong C_門を使う明示のカットオフ = 3UL;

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
        public KmerCountingGateTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 門つきと門なしで、度数分布 (キーの並びも)・固有 k-mer 数・採用した k-mer と数が同じで、置いた k-mer が期待どおりに数えられる
        /// </summary>
        /// <param name="p_k長">数える k-mer の長さ</param>
        [Theory]
        [InlineData(21)]
        [InlineData(63)]
        [InlineData(139)]
        public void V_門つきと門なしで数えが同じ(int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = p_k長, A_スレッド数 = 4 };
            var (l_ファイル群, l_リード群, l_置いた) = this.Get_入力(p_k長);
            using var l_門つき = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, p_k長);
            using var l_門なし = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, p_k長);
            KmerCounting.V_読込_リードファイル群_門つき(l_ファイル群, l_門つき);
            foreach (var (l_パス, l_Phred) in l_ファイル群)
            {
                KmerCounting.V_読込_リードファイル(l_パス, l_門なし, l_Phred);
            }

            Assert.True(l_門つき.A_門で落とした数 > 0L);
            Assert.Equal(0L, l_門なし.A_門で落とした数);
            Assert.Equal(l_門なし.Get_出現回数ヒストグラム().ToList(), l_門つき.Get_出現回数ヒストグラム().ToList());
            l_門つき.V_適用_カットオフ(C_カットオフ);
            l_門なし.V_適用_カットオフ(C_カットオフ);
            Assert.Equal(l_門なし.A_出現回数ヒストグラム.ToList(), l_門つき.A_出現回数ヒストグラム.ToList());
            Assert.True(l_門つき.A_門で落とした数 <= l_門なし.A_出現回数ヒストグラム.GetValueOrDefault(1UL, 0L));
            foreach (var l_配列 in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    if (!l_塩基列.AsSpan(l_塩基列の位置, p_k長).Contains(Consts.無効な塩基))
                    {
                        Assert.Equal(l_門なし.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, p_k長)), l_門つき.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, p_k長)));
                    }
                }
            }

            Assert.Equal(2UL, l_門つき.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_R1とR2)));
            Assert.Equal(2UL, l_門つき.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_順と逆)));
            Assert.Equal(2UL, l_門つき.Get_カバレッジ(Util.V_変換_塩基列(Util.V_逆相補_曖昧塩基あり(l_置いた.A_順と逆))));
            Assert.Equal(2UL, l_門つき.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_ライブラリをまたぐ)));
            Assert.Equal(0UL, l_門つき.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_1回だけ)));
        }

        /// <summary>
        /// 中間データの置き場 (-inmem) にだけあるファイルも、門つきで門なしと同じ度数分布に数えられる
        /// </summary>
        [Fact]
        public void V_置き場にだけあるファイルも門つきで数えられる()
        {
            const int l_k長 = 21;
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4 };
            var (l_ファイル群, _, _) = this.Get_入力(l_k長);
            中間データ置き場.A_Is有効 = true;
            foreach (var (l_パス, _) in l_ファイル群)
            {
                中間データ置き場.V_取り込み(l_パス);
                File.Delete(l_パス);
            }

            using var l_門つき = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, l_k長);
            using var l_門なし = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, l_k長);
            KmerCounting.V_読込_リードファイル群_門つき(l_ファイル群, l_門つき);
            foreach (var (l_パス, l_Phred) in l_ファイル群)
            {
                KmerCounting.V_読込_リードファイル(l_パス, l_門なし, l_Phred);
            }

            Assert.True(l_門つき.A_門で落とした数 > 0L);
            Assert.Equal(l_門なし.Get_出現回数ヒストグラム().ToList(), l_門つき.Get_出現回数ヒストグラム().ToList());
        }

        /// <summary>
        /// カットオフ 1 を明示すると門を使わず、1 回しか出ない k-mer も採用する
        /// </summary>
        [Fact]
        public void V_カットオフ1の明示では門を使わない()
        {
            const int l_k長 = 21;
            var l_設定 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4, A_kmerカットオフ = C_門を使わないカットオフ };
            ConfigurationManager.A_実行時引数 = l_設定;
            var (l_ファイル群, _, l_置いた) = this.Get_入力(l_k長);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(this._作業ディレクトリ, l_k長, l_ファイル群, l_設定);
            Assert.Equal(0L, l_索引.A_門で落とした数);
            Assert.Equal(C_門を使わないカットオフ, l_設定.A_kmerカットオフ);
            l_索引.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            Assert.Equal(1UL, l_索引.Get_カバレッジ(Util.V_変換_塩基列(l_置いた.A_1回だけ)));
        }

        /// <summary>
        /// 2 以上のカットオフを明示すると門を使い、カットオフはそのまま
        /// </summary>
        [Fact]
        public void V_カットオフ3の明示では門を使う()
        {
            const int l_k長 = 21;
            var l_設定 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4, A_kmerカットオフ = C_門を使う明示のカットオフ };
            ConfigurationManager.A_実行時引数 = l_設定;
            var (l_ファイル群, _, _) = this.Get_入力(l_k長);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(this._作業ディレクトリ, l_k長, l_ファイル群, l_設定);
            Assert.True(l_索引.A_門で落とした数 > 0L);
            Assert.Equal(C_門を使う明示のカットオフ, l_設定.A_kmerカットオフ);
        }

        /// <summary>
        /// 設定のリードを門つきで数えた索引が、門なしの V_読込_リードペア で数えた索引と、度数分布・採用した k-mer と数が同じ
        /// </summary>
        /// <param name="p_Isペアエンド">2 つのライブラリのペアで数えるか (偽なら R1 の 1 本だけ)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void V_リードペアの門つきと門なしで数えが同じ(bool p_Isペアエンド)
        {
            const int l_k長 = 21;
            var (l_ファイル群, l_リード群, _) = this.Get_入力(l_k長);
            var l_設定 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4, A_kmerカットオフ = C_カットオフ, A_順リードのパス = p_Isペアエンド ? l_ファイル群[0].A_パス + C_パスの区切り + l_ファイル群[2].A_パス : l_ファイル群[0].A_パス };
            if (p_Isペアエンド)
            {
                l_設定.A_逆リードのパス = l_ファイル群[1].A_パス + C_パスの区切り + l_ファイル群[3].A_パス;
            }

            ConfigurationManager.A_実行時引数 = l_設定;
            using var l_門つき = KmerCounting.Get_カットオフを決めた索引_リードペア(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, l_k長, l_設定, p_Is進行状況出力: true);
            using var l_門なし = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, l_k長);
            KmerCounting.V_読込_リードペア(l_設定, l_門なし);
            Assert.True(l_門つき.A_門で落とした数 > 0L);
            Assert.Equal(l_門なし.Get_出現回数ヒストグラム().ToList(), l_門つき.Get_出現回数ヒストグラム().ToList());
            l_門つき.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            l_門なし.V_適用_カットオフ(l_設定.A_kmerカットオフ);
            Assert.Equal(l_門なし.A_出現回数ヒストグラム.ToList(), l_門つき.A_出現回数ヒストグラム.ToList());
            foreach (var l_配列 in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + l_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    if (!l_塩基列.AsSpan(l_塩基列の位置, l_k長).Contains(Consts.無効な塩基))
                    {
                        Assert.Equal(l_門なし.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, l_k長)), l_門つき.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, l_k長)));
                    }
                }
            }
        }

        /// <summary>
        /// 曖昧塩基を許すとき (-ab) は門を使わず、門なしの V_読込_リードペア と同じ度数分布になる
        /// </summary>
        [Fact]
        public void V_曖昧塩基許容では門を使わない()
        {
            const int l_k長 = 21;
            var (l_ファイル群, _, _) = this.Get_入力(l_k長);
            var l_設定 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4, A_kmerカットオフ = C_カットオフ, A_Is曖昧塩基許容 = true, A_順リードのパス = l_ファイル群[0].A_パス, A_逆リードのパス = l_ファイル群[1].A_パス };
            ConfigurationManager.A_実行時引数 = l_設定;
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引_リードペア(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, l_k長, l_設定);
            using var l_門なし = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_plain)).FullName, l_k長);
            KmerCounting.V_読込_リードペア(l_設定, l_門なし);
            Assert.Equal(0L, l_索引.A_門で落とした数);
            Assert.Equal(l_門なし.Get_出現回数ヒストグラム().ToList(), l_索引.Get_出現回数ヒストグラム().ToList());
        }

        /// <summary>
        /// 明示でないカットオフは門つきで数え、2 未満に決まると門なしで数え直して 1 回しか出ない k-mer も採用し、2 回目の決定でカットオフが変わらない
        /// </summary>
        /// <param name="p_推定のカットオフ">先に置く明示でないカットオフ (谷が見つからない入力なので、決定でもこの値が残る)</param>
        /// <param name="p_Is数え直す">門なしで数え直すはずか</param>
        [Theory]
        [InlineData(1UL, true)]
        [InlineData(2UL, false)]
        public void V_自動のカットオフが2未満なら門なしで数え直す(ulong p_推定のカットオフ, bool p_Is数え直す)
        {
            const int l_k長 = 21;
            var l_設定 = new Parameters { A_k長 = l_k長, A_スレッド数 = 4 };
            l_設定.Set_推定kmerカットオフ(p_推定のカットオフ);
            ConfigurationManager.A_実行時引数 = l_設定;
            var l_乱数 = new Random(l_k長);
            var l_1回だけ = Get_乱数の配列(l_乱数, l_k長);
            var l_2回 = Get_乱数の配列(l_乱数, l_k長);
            var l_高い品質のk = new string(C_高い品質, l_k長);
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_L1_R1);
            V_書く_FASTQ(l_パス, [(l_1回だけ, l_高い品質のk), (l_2回, l_高い品質のk), (l_2回, l_高い品質のk)]);
            using var l_索引 = KmerCounting.Get_カットオフを決めた索引(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, l_k長, [(l_パス, C_Phred)], l_設定);
            Assert.False(l_設定.A_Iskmerカットオフ明示指定);
            Assert.Equal(p_推定のカットオフ, l_設定.A_kmerカットオフ);
            Assert.Equal(p_Is数え直す ? 0L : 1L, l_索引.A_門で落とした数);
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
