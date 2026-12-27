using Tsumiki.Commons;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 分岐を 1 つも持たない閉路の回収を固定する
    /// </summary>
    public class CyclicUnitigFinderTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki cycle
        /// </summary>
        private const string C_項目_tsumiki_cycle = "tsumiki_cycle_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 項目 環の 1 周になっていない
        /// </summary>
        private const string C_項目_環の1周になっていない = "環の1周になっていない";

        /// <summary>
        /// 項目 拾ったのが環ではない
        /// </summary>
        private const string C_項目_拾ったのが環ではない = "拾ったのが環ではない";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = Consts.塩基文字;

        /// <summary>
        /// 自分の逆相補と同じになる環の半分の長さ
        /// </summary>
        private const int C_半分の長さ = 150;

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
        public CyclicUnitigFinderTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_cycle + Guid.NewGuid().ToString(C_GUID書式));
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
        /// 分岐のない閉路は、通常の開始点判定 (開始 k-mer 一覧) では 1 つも拾えない
        /// </summary>
        [Fact]
        public void Get_閉路開始kmer_分岐のない閉路は通常の開始点判定では拾えない()
        {
            var l_環状 = Get_乱数配列(300, 31);
            using var l_インデックス = this.Get_インデックス(l_環状, null);
            Assert.Empty(l_インデックス.Get_開始kmer一覧());
        }

        /// <summary>
        /// 分岐のない閉路を 1 つだけ回収し、1 周ぶんの配列に復元する
        /// </summary>
        [Fact]
        public void Get_閉路開始kmer_閉路を1つだけ回収して1周ぶんの配列にする()
        {
            var l_環状 = Get_乱数配列(300, 31);
            using var l_インデックス = this.Get_インデックス(l_環状, null);
            var l_開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, UnitigMaker.Get_walk結果(l_インデックス, l_インデックス.Get_開始kmer一覧()), C_k長);
            _ = Assert.Single(l_開始kmer);
            var l_配列 = Assert.Single(UnitigMaker.Get_walk結果(l_インデックス, l_開始kmer));
            Assert.Equal(l_環状.Length + C_k長 - 1, l_配列.Length);
            Assert.True(Is環1周(l_配列, l_環状), C_項目_環の1周になっていない);
        }

        /// <summary>
        /// 線状の配列だけなら、閉路の開始 k-mer は 1 つも返さない
        /// </summary>
        [Fact]
        public void Get_閉路開始kmer_線状の配列だけなら何も返さない()
        {
            var l_線状 = Get_乱数配列(300, 32);
            using var l_インデックス = this.Get_インデックス(null, l_線状);
            var l_通常の走査 = UnitigMaker.Get_walk結果(l_インデックス, l_インデックス.Get_開始kmer一覧());
            Assert.NotEmpty(l_通常の走査);
            Assert.Empty(CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, l_通常の走査, C_k長));
        }

        /// <summary>
        /// 線状の配列と混ざっていても、閉路の開始 k-mer だけを拾う
        /// </summary>
        [Fact]
        public void Get_閉路開始kmer_線状の配列と混ざっていても閉路だけを拾う()
        {
            var l_環状 = Get_乱数配列(300, 33);
            var l_線状 = Get_乱数配列(300, 34);
            using var l_インデックス = this.Get_インデックス(l_環状, l_線状);
            var l_通常の走査 = UnitigMaker.Get_walk結果(l_インデックス, l_インデックス.Get_開始kmer一覧());
            var l_開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, l_通常の走査, C_k長);
            _ = Assert.Single(l_開始kmer);
            var l_配列 = Assert.Single(UnitigMaker.Get_walk結果(l_インデックス, l_開始kmer));
            Assert.True(Is環1周(l_配列, l_環状), C_項目_拾ったのが環ではない);
        }

        /// <summary>
        /// 独立した閉路が 2 つあれば、それぞれ 1 つずつ開始 k-mer を返す
        /// </summary>
        [Fact]
        public void Get_閉路開始kmer_閉路が2つあればそれぞれ1つずつ返す()
        {
            var l_環状1 = Get_乱数配列(300, 35);
            var l_環状2 = Get_乱数配列(250, 36);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._一時ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_環状 in new[]
            {
                l_環状1,
                l_環状2
            }

            )
            {
                var l_二周 = (l_環状 + l_環状).Select(Util.Get_塩基ID).ToArray();
                for (var l_環状の位置 = 0; l_環状の位置 < l_環状.Length; l_環状の位置++)
                {
                    V_登録(l_インデックス, l_二周.AsSpan(l_環状の位置, C_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            var l_開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, [], C_k長);
            Assert.Equal(2, l_開始kmer.Count);
            var l_長さ = UnitigMaker.Get_walk結果(l_インデックス, l_開始kmer).Select(x => x.Length).OrderBy(x => x).ToList();
            Assert.Equal([l_環状2.Length + C_k長 - 1, l_環状1.Length + C_k長 - 1], l_長さ);
        }

        /// <summary>
        /// 自分の逆相補と同じになる環 (A と A の逆相補を繋いだ環) も、開始点をちょうど 1 つ返し、その走査が環の 1 周になって環の k-mer が全部載る
        /// </summary>
        /// <param name="p_種">半分の配列を作る乱数の種 (直す前は 8 つのうち 6 つで環の k-mer が 1 つも載らなかった)</param>
        [Theory]
        [InlineData(37)]
        [InlineData(38)]
        [InlineData(39)]
        [InlineData(40)]
        [InlineData(41)]
        [InlineData(42)]
        [InlineData(43)]
        [InlineData(44)]
        public void Get_閉路開始kmer_自分の逆相補と同じ環も1周で拾う(int p_種)
        {
            var l_半分 = Get_乱数配列(C_半分の長さ, p_種);
            var l_環状 = l_半分 + Util.V_逆相補(l_半分);
            using var l_インデックス = this.Get_インデックス(l_環状, null);
            var l_通常の走査 = UnitigMaker.Get_walk結果(l_インデックス, l_インデックス.Get_開始kmer一覧());
            Assert.Empty(l_通常の走査);
            var l_開始kmer = CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, l_通常の走査, C_k長);
            _ = Assert.Single(l_開始kmer);
            var l_配列 = Assert.Single(UnitigMaker.Get_walk結果(l_インデックス, l_開始kmer, p_Is折り返しで止める: false));
            Assert.Equal(l_環状.Length + C_k長 - 1, l_配列.Length);
            Assert.True(Is環1周(l_配列, l_環状), C_項目_環の1周になっていない);
            var l_覆った = Enumerable.Range(0, l_配列.Length - C_k長 + 1).Select(x => Get_正規形(l_配列.Substring(x, C_k長))).ToHashSet();
            Assert.All(l_インデックス.Get_信頼kmer一覧(), x => Assert.Contains(Get_正規形(string.Concat(x.Select(Util.Get_塩基文字))), l_覆った));
        }

        /// <summary>
        /// 線状の X と X の逆相補を繋いだ配列は、折り返しはあっても開始に戻れないので、閉路の開始点を返さない
        /// </summary>
        /// <param name="p_種">半分の配列を作る乱数の種</param>
        [Theory]
        [InlineData(37)]
        [InlineData(38)]
        [InlineData(39)]
        [InlineData(40)]
        public void Get_閉路開始kmer_線状の折り返しは環とみなさない(int p_種)
        {
            var l_半分 = Get_乱数配列(C_半分の長さ, p_種);
            using var l_インデックス = this.Get_インデックス(null, l_半分 + Util.V_逆相補(l_半分));
            Assert.Empty(CyclicUnitigFinder.Get_閉路開始kmer(l_インデックス, [], C_k長));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 順鎖と逆鎖のうち辞書順で小さいほう
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>正規形</returns>
        private static string Get_正規形(string p_kmer)
        {
            var l_逆相補 = Util.V_逆相補(p_kmer);
            return string.CompareOrdinal(p_kmer, l_逆相補) <= 0 ? p_kmer : l_逆相補;
        }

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
        /// 環状配列と線状配列から k-mer インデックスを作る
        /// </summary>
        /// <param name="p_環状配列"></param>
        /// <param name="p_線状配列"></param>
        /// <returns></returns>
        private TrustedKmerIndex Get_インデックス(string? p_環状配列, string? p_線状配列)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._一時ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            if (p_環状配列 is { } l_環状)
            {
                var l_二周 = (l_環状 + l_環状).Select(Util.Get_塩基ID).ToArray();
                for (var l_環状の位置 = 0; l_環状の位置 < l_環状.Length; l_環状の位置++)
                {
                    V_登録(l_インデックス, l_二周.AsSpan(l_環状の位置, C_k長));
                }
            }

            if (p_線状配列 is { } l_線状)
            {
                var l_塩基列 = l_線状.Select(Util.Get_塩基ID).ToArray();
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + C_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    V_登録(l_インデックス, l_塩基列.AsSpan(l_塩基列の位置, C_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        /// <summary>
        /// k-mer を、それが載る unitig と開始位置の辞書へ登録する
        /// </summary>
        /// <param name="p_インデックス">登録先の索引</param>
        /// <param name="p_kmer">登録する k-mer</param>
        private static void V_登録(TrustedKmerIndex p_インデックス, Span<byte> p_kmer)
        {
            for (var l_回 = 0; l_回 < 3; l_回++)
            {
                p_インデックス.V_登録(p_kmer);
            }
        }

        /// <summary>
        /// 配列が環状配列の回転 (順鎖・逆鎖のいずれか) になっているか
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_環状配列"></param>
        /// <returns></returns>
        private static bool Is環1周(string p_配列, string p_環状配列)
        {
            var l_二周 = p_環状配列 + p_環状配列;
            return l_二周.Contains(p_配列, StringComparison.Ordinal) || l_二周.Contains(Util.V_逆相補(p_配列), StringComparison.Ordinal);
        }

        #endregion
    }
}
