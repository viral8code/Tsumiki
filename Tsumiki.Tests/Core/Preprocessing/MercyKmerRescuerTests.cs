using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// カットオフで落ちた k-mer の救済を固定する
    /// </summary>
    public class MercyKmerRescuerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki mercy
        /// </summary>
        private const string C_項目_tsumiki_mercy = "tsumiki_mercy_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 reads fq
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 穴の開始
        /// </summary>
        private const int C_穴の開始 = 100;

        /// <summary>
        /// 穴の長さ
        /// </summary>
        private const int C_穴の長さ = 3;

        /// <summary>
        /// 長いkの穴の開始
        /// </summary>
        private const int C_長いkの穴の開始 = 200;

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
        public MercyKmerRescuerTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_mercy + Guid.NewGuid().ToString(C_GUID書式));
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
        /// 信頼できる k-mer に両側から挟まれた低頻度 k-mer を救済することを検証する
        /// </summary>
        [Fact]
        public void Get_救済数_信頼できるkmerに挟まれた低頻度kmerを救う()
        {
            var l_配列 = Get_乱数配列(300, 21);
            using var l_インデックス = this.Get_穴のあるインデックス(l_配列, C_穴の開始, C_穴の長さ);
            Assert.False(Haskmer(l_インデックス, l_配列, C_穴の開始));
            var l_リード = l_配列.Substring(C_穴の開始 - 30, 100);
            var l_FASTQ = this.V_書き出し_FASTQ(C_ファイル名_reads_fq, [l_リード, l_リード]);
            var l_引数 = new Parameters
            {
                A_順リードのパス = l_FASTQ,
                A_スレッド数 = 2,
                A_k長 = C_k長
            };
            ConfigurationManager.A_実行時引数 = l_引数;
            var l_救済数 = MercyKmerRescuer.Get_救済数(l_引数, l_インデックス, C_k長);
            Assert.Equal(C_穴の長さ, l_救済数);
            for (var l_位置 = 0; l_位置 < C_穴の長さ; l_位置++)
            {
                Assert.True(Haskmer(l_インデックス, l_配列, C_穴の開始 + l_位置), $"穴の窓 {l_位置} が救済されていない");
            }
        }

        /// <summary>
        /// 穴の左の信頼できる k-mer に既に別の続きがあるなら、穴を救済しないことを検証する
        /// </summary>
        [Fact]
        public void Get_救済数_左の信頼kmerに別の続きがあれば救わない()
        {
            var l_配列 = Get_乱数配列(300, 25);
            using var l_インデックス = this.Get_穴のあるインデックス(l_配列, C_穴の開始, 3);
            var l_穴の最後の塩基 = l_配列[C_穴の開始 + C_k長 - 1];
            var l_別の塩基 = Consts.塩基文字.First(x => x != l_穴の最後の塩基);
            var l_枝 = l_配列.Substring(C_穴の開始, C_k長 - 1) + l_別の塩基 + Get_乱数配列(30, 26);
            var l_枝の塩基列 = l_枝.Select(Util.Get_塩基ID).ToArray();
            for (var l_枝の塩基列の位置 = 0; l_枝の塩基列の位置 + C_k長 <= l_枝の塩基列.Length; l_枝の塩基列の位置++)
            {
                _ = l_インデックス.Is成功_追加_信頼kmer(l_枝の塩基列.AsSpan(l_枝の塩基列の位置, C_k長), 5UL);
            }

            var l_リード = l_配列.Substring(C_穴の開始 - 30, 100);
            var l_FASTQ = this.V_書き出し_FASTQ(C_ファイル名_reads_fq, [l_リード, l_リード]);
            var l_引数 = new Parameters
            {
                A_順リードのパス = l_FASTQ,
                A_スレッド数 = 2,
                A_k長 = C_k長
            };
            ConfigurationManager.A_実行時引数 = l_引数;
            Assert.Equal(0, MercyKmerRescuer.Get_救済数(l_引数, l_インデックス, C_k長));
            Assert.False(Haskmer(l_インデックス, l_配列, C_穴の開始));
        }

        /// <summary>
        /// 穴を跨ぐ観測が 1 回だけでは救済しないことを検証する
        /// </summary>
        [Fact]
        public void Get_救済数_観測が1回だけなら救わない()
        {
            var l_配列 = Get_乱数配列(300, 22);
            using var l_インデックス = this.Get_穴のあるインデックス(l_配列, 100, 3);
            var l_FASTQ = this.V_書き出し_FASTQ(C_ファイル名_reads_fq, [l_配列.Substring(70, 100)]);
            var l_引数 = new Parameters
            {
                A_順リードのパス = l_FASTQ,
                A_スレッド数 = 2,
                A_k長 = C_k長
            };
            ConfigurationManager.A_実行時引数 = l_引数;
            Assert.Equal(0, MercyKmerRescuer.Get_救済数(l_引数, l_インデックス, C_k長));
        }

        /// <summary>
        /// 片側しか信頼できる窓に届かない端の低頻度 k-mer は救済しないことを検証する
        /// </summary>
        [Fact]
        public void Get_救済数_片側しか信頼できない端の低頻度kmerは救わない()
        {
            var l_配列 = Get_乱数配列(300, 23);
            using var l_インデックス = this.Get_穴のあるインデックス(l_配列, 100, 3);
            var l_リード = l_配列.Substring(80, C_k長 + 22);
            var l_FASTQ = this.V_書き出し_FASTQ(C_ファイル名_reads_fq, [l_リード, l_リード]);
            var l_引数 = new Parameters
            {
                A_順リードのパス = l_FASTQ,
                A_スレッド数 = 2,
                A_k長 = C_k長
            };
            ConfigurationManager.A_実行時引数 = l_引数;
            Assert.Equal(0, MercyKmerRescuer.Get_救済数(l_引数, l_インデックス, C_k長));
        }

        /// <summary>
        /// k が 64 を超える索引 (詰めた値の k = 65〜128 の道と、k &gt; 128 の道) でも、k = 21 と同じに挟まれた低頻度 k-mer を救済することを検証する (本番は k によらず救済を走らせる)
        /// </summary>
        /// <param name="p_k長">索引の k 長</param>
        [Theory]
        [InlineData(79)]
        [InlineData(191)]
        public void Get_救済数_kが64を超えても挟まれた低頻度kmerを救う(int p_k長)
        {
            var l_配列 = Get_乱数配列(600, 24);
            using var l_インデックス = this.Get_穴のあるインデックス(l_配列, C_長いkの穴の開始, C_穴の長さ, p_k長);
            Assert.False(Haskmer(l_インデックス, l_配列, C_長いkの穴の開始, p_k長));
            var l_リード = l_配列.Substring(C_長いkの穴の開始 - 30, p_k長 + 70);
            var l_FASTQ = this.V_書き出し_FASTQ(C_ファイル名_reads_fq, [l_リード, l_リード]);
            var l_引数 = new Parameters
            {
                A_順リードのパス = l_FASTQ,
                A_スレッド数 = 2,
                A_k長 = p_k長
            };
            ConfigurationManager.A_実行時引数 = l_引数;
            Assert.Equal(C_穴の長さ, MercyKmerRescuer.Get_救済数(l_引数, l_インデックス, p_k長));
            for (var l_位置 = 0; l_位置 < C_穴の長さ; l_位置++)
            {
                Assert.True(Haskmer(l_インデックス, l_配列, C_長いkの穴の開始 + l_位置, p_k長), $"穴の窓 {l_位置} が救済されていない");
            }
        }

        /// <summary>
        /// 行き止まりの k-mer を含むリードの見分けが、窓を 1 つずつ比べた結果と同じになる (N を含むリード、逆鎖、短いリードも)
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(9)]
        [InlineData(13)]
        [InlineData(21)]
        [InlineData(55)]
        [InlineData(97)]
        [InlineData(191)]
        public void Is含む_窓を1つずつ比べた結果と同じ(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_配列 = Get_乱数配列(6_000, p_k長);
            var l_行き止まり群 = Enumerable.Range(0, 12).Select(_ => l_配列.Substring(l_乱数.Next(l_配列.Length - p_k長), p_k長)).Select((x, i) => i % 2 == 0 ? x : Util.V_逆相補(x)).ToList();
            var l_集合 = new 行き止まりの集合([.. l_行き止まり群.Select(Util.V_変換_塩基列)], p_k長);
            var l_両向き = l_行き止まり群.SelectMany(static x => new[] { x, Util.V_逆相補(x) }).ToHashSet();
            var l_含む数 = 0;
            for (var l_回 = 0; l_回 < 800; l_回++)
            {
                var l_長さ = l_乱数.Next(p_k長 - 1, p_k長 + 80);
                var l_リード = l_配列.Substring(l_乱数.Next(l_配列.Length - l_長さ), l_長さ);
                l_リード = l_回 % 5 == 0 ? l_リード[..(l_長さ / 2)] + "N" + l_リード[((l_長さ / 2) + 1)..] : l_回 % 3 == 0 ? Util.V_逆相補(l_リード) : l_リード;
                var l_期待 = l_リード.Length >= p_k長 + 2 && Enumerable.Range(0, l_リード.Length - p_k長 + 1).Any(i => l_両向き.Contains(l_リード.Substring(i, p_k長)));
                Assert.Equal(l_期待, l_集合.Is含む(l_リード));
                l_含む数 += l_期待 ? 1 : 0;
            }

            Assert.InRange(l_含む数, 5, 795);
        }

        /// <summary>
        /// ローリングで求めた窓の正規形の値が、同じ窓の <see cref="TrustedKmerIndex.Get_正規形_値"/> と一致することを検証する (順向きと逆相補)
        /// </summary>
        /// <param name="p_k長">窓の長さ</param>
        [Theory]
        [InlineData(21)]
        [InlineData(77)]
        public void V_ローリングの正規形の値は窓の正規形の値と一致する(int p_k長)
        {
            var l_配列 = Get_乱数配列(p_k長 + 40, p_k長 * 3);
            var l_逆相補配列 = Util.V_逆相補(l_配列);
            foreach (var l_対象 in new[] { l_配列, l_逆相補配列 })
            {
                var l_窓 = new RollingKmer(p_k長);
                var l_一致数 = 0;
                for (var l_対象の位置 = 0; l_対象の位置 < l_対象.Length; l_対象の位置++)
                {
                    if (!l_窓.Is成功_追加(l_対象[l_対象の位置], out var l_キー))
                    {
                        continue;
                    }

                    var l_塩基 = Util.V_変換_塩基列(l_対象.Substring(l_対象の位置 - p_k長 + 1, p_k長));
                    Assert.Equal((l_キー.A_上位, l_キー.A_下位), TrustedKmerIndex.Get_正規形_値(l_塩基));
                    Assert.Equal(TrustedKmerIndex.Get_正規形_値(l_塩基), TrustedKmerIndex.Get_正規形_値(Util.V_逆相補(l_塩基.AsSpan()).ToArray()));
                    l_一致数++;
                }

                Assert.Equal(l_対象.Length - p_k長 + 1, l_一致数);
            }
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
        /// リードを FASTQ として書き出す
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_リード群">書き出すリード</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ(string p_名前, IEnumerable<string> p_リード群)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, p_名前);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_番号 = 0;
            foreach (var l_リード in p_リード群)
            {
                l_書き込み.WriteLine($"@read{l_番号++}");
                l_書き込み.WriteLine(l_リード);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(new string('I', l_リード.Length));
            }

            return l_パス;
        }

        /// <summary>
        /// 指定した窓だけ観測回数を 1 にし、残りを 5 にした k-mer インデックスを作る
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_穴の開始"></param>
        /// <param name="p_穴の長さ"></param>
        /// <param name="p_k長">索引の k 長</param>
        /// <returns></returns>
        private TrustedKmerIndex Get_穴のあるインデックス(string p_配列, int p_穴の開始, int p_穴の長さ, int p_k長 = C_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._一時ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_塩基列 = p_配列.Select(Util.Get_塩基ID).ToArray();
            for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
            {
                var l_穴か = l_塩基列の位置 >= p_穴の開始 && l_塩基列の位置 < p_穴の開始 + p_穴の長さ;
                for (var l_回 = 0; l_回 < (l_穴か ? 1 : 5); l_回++)
                {
                    l_インデックス.V_登録(l_塩基列.AsSpan(l_塩基列の位置, p_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        /// <summary>
        /// 指定した位置の k-mer が信頼できる集合にあるか
        /// </summary>
        /// <param name="p_インデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_位置">k-mer の開始位置</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>集合にあれば true</returns>
        private static bool Haskmer(TrustedKmerIndex p_インデックス, string p_配列, int p_位置, int p_k長 = C_k長)
        {
            var l_kmer = p_配列.Substring(p_位置, p_k長).Select(Util.Get_塩基ID).ToArray();
            return p_インデックス.Haskmer(l_kmer);
        }

        #endregion
    }
}
