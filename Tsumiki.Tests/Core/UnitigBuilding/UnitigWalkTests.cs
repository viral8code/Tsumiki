using Tsumiki.Commons;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// パック値を転がす walk と参照実装の一致を検証する
    /// </summary>
    public class UnitigWalkTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki walk tests
        /// </summary>
        private const string C_項目_tsumiki_walk_tests = "tsumiki_walk_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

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
        public UnitigWalkTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_walk_tests + Guid.NewGuid().ToString(C_GUID書式));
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
        /// 直鎖配列で高速 walk と参照実装が一致する
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(31)]
        [InlineData(33)]
        [InlineData(63)]
        [InlineData(129)]
        [InlineData(160)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_直鎖配列で転がし実装と従来実装が一致する(int p_kmer長)
        {
            this.V_両実装が一致する(p_kmer長, V_生成_乱数配列(3_000, p_乱数種: 801));
        }

        /// <summary>
        /// k=32 と k=33 は内部表現 (ulong と UInt128) の境界
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(128)]
        [InlineData(129)]
        public void V_内部表現の境界で転がし実装と従来実装が一致する(int p_kmer長)
        {
            this.V_両実装が一致する(p_kmer長, V_生成_乱数配列(2_000, p_乱数種: 802));
        }

        /// <summary>
        /// 分岐がある場合、両実装が同じ位置で walk を止めること
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(97)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_分岐がある場合に転がし実装と従来実装が一致する(int p_kmer長)
        {
            var l_共通 = V_生成_乱数配列(1_000, p_乱数種: 811);
            var l_枝1 = V_生成_乱数配列(800, p_乱数種: 812);
            var l_枝2 = V_生成_乱数配列(800, p_乱数種: 813);
            this.V_両実装が一致する(p_kmer長, l_共通 + l_枝1, l_共通 + l_枝2);
        }

        /// <summary>
        /// 反復配列を含む場合
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(97)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_反復配列を含む場合に転がし実装と従来実装が一致する(int p_kmer長)
        {
            var l_先頭配列 = V_生成_乱数配列(800, p_乱数種: 821);
            var l_反復配列 = V_生成_乱数配列(300, p_乱数種: 822);
            var l_中間配列 = V_生成_乱数配列(800, p_乱数種: 823);
            var l_末尾配列 = V_生成_乱数配列(800, p_乱数種: 824);
            this.V_両実装が一致する(p_kmer長, l_先頭配列 + l_反復配列 + l_中間配列 + l_反復配列 + l_末尾配列);
        }

        /// <summary>
        /// 環状配列
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(63)]
        [InlineData(97)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_環状配列で転がし実装と従来実装が一致する(int p_kmer長)
        {
            var l_環 = V_生成_乱数配列(1_500, p_乱数種: 831);
            var l_配列 = l_環 + l_環[..(p_kmer長 - 1)];
            using var l_索引 = this.V_構築_索引(p_kmer長, l_配列);
            Assert.Empty(l_索引.Get_開始kmer一覧());
            var l_開始 = l_配列[..p_kmer長].Select(Util.Get_塩基ID).ToArray();
            var l_期待 = new UnitigMaker(l_索引).Get_Unitig(l_開始).A_配列;
            var l_実際 = new UnitigWalk(l_索引).Get_走査結果(l_開始).A_配列;
            Assert.Equal(l_期待, l_実際);
        }

        /// <summary>
        /// 逆相補側から始めても一致すること (正規形の判定が転がしでも正しいこと)
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_逆相補側から始めても転がし実装と従来実装が一致する(int p_kmer長)
        {
            var l_配列 = V_生成_乱数配列(2_000, p_乱数種: 841);
            this.V_両実装が一致する(p_kmer長, l_配列, Util.V_逆相補(l_配列));
        }

        /// <summary>
        /// 折り返しを含む配列 (X と X の逆相補を繋いだもの) でも、両実装が同じ位置で walk を止めること
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(97)]
        [InlineData(191)]
        public void V_折り返しを含む配列で転がし実装と従来実装が一致する(int p_kmer長)
        {
            var l_半分 = V_生成_乱数配列(700, p_乱数種: 851);
            this.V_両実装が一致する(p_kmer長, l_半分 + Util.V_逆相補(l_半分));
        }

        /// <summary>
        /// X と X の逆相補を繋いだ配列では、折り返しで止まり、走査は X か X の逆相補になる
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(97)]
        [InlineData(191)]
        public void V_自分の逆相補への折り返しで止まる(int p_kmer長)
        {
            var l_半分 = V_生成_乱数配列(700, p_乱数種: 852);
            using var l_索引 = this.V_構築_索引(p_kmer長, l_半分 + Util.V_逆相補(l_半分));
            var l_走査 = UnitigMaker.Get_walk結果(l_索引, l_索引.Get_開始kmer一覧());
            Assert.NotEmpty(l_走査);
            Assert.All(l_走査, x => Assert.Equal(l_半分.Length + ((p_kmer長 - 1) / 2), x.Length));
            Assert.All(l_走査, x => Assert.StartsWith(l_半分, x));
        }

        /// <summary>
        /// 折り返しの前後に別の配列が続いても、折り返しを挟む k + 1 塩基の並びはどの走査にも出ず、集合の k-mer はどれかの走査に載る
        /// </summary>
        /// <param name="p_kmer長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(97)]
        [InlineData(191)]
        public void V_前後に配列のある折り返しでも通り抜けない(int p_kmer長)
        {
            var l_前 = V_生成_乱数配列(600, p_乱数種: 853);
            var l_半分 = V_生成_乱数配列(700, p_乱数種: 854);
            var l_後ろ = V_生成_乱数配列(600, p_乱数種: 855);
            var l_配列 = l_前 + l_半分 + Util.V_逆相補(l_半分) + l_後ろ;
            using var l_索引 = this.V_構築_索引(p_kmer長, l_配列);
            var l_走査 = UnitigMaker.Get_walk結果(l_索引, l_索引.Get_開始kmer一覧());
            var l_折り返し = l_配列.Substring(l_前.Length + l_半分.Length - ((p_kmer長 + 1) / 2), p_kmer長 + 1);
            Assert.Equal(l_折り返し, Util.V_逆相補(l_折り返し));
            Assert.All(l_走査, x => Assert.DoesNotContain(l_折り返し, x));
            foreach (var l_位置 in Enumerable.Range(0, l_配列.Length - p_kmer長 + 1))
            {
                var l_kmer = l_配列.Substring(l_位置, p_kmer長);
                var l_逆 = Util.V_逆相補(l_kmer);
                Assert.Contains(l_走査, x => x.Contains(l_kmer, StringComparison.Ordinal) || x.Contains(l_逆, StringComparison.Ordinal));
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
        private static string V_生成_乱数配列(int p_長さ, int p_乱数種)
        {
            var l_乱数生成器 = new Random(p_乱数種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数生成器.Next(4)]));
        }

        /// <summary>
        /// 与えた配列から信頼できる k-mer 集合を組み立てる
        /// </summary>
        /// <param name="p_kmer長">k 長</param>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex V_構築_索引(int p_kmer長, params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_kmer長,
                A_スレッド数 = 1
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_インデックス = new TrustedKmerIndex(l_作業, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_kmer長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    for (var l_反復回数 = 0; l_反復回数 < 5; l_反復回数++)
                    {
                        l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_kmer長));
                    }
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        /// <summary>
        /// すべての開始点で高速 walk と参照実装が一致すること
        /// </summary>
        /// <param name="p_k長"></param>
        /// <param name="p_配列"></param>
        private void V_両実装が一致する(int p_k長, params string[] p_配列)
        {
            using var l_索引 = this.V_構築_索引(p_k長, p_配列);
            var l_開始kmer = l_索引.Get_開始kmer一覧();
            Assert.NotEmpty(l_開始kmer);
            var l_従来 = new UnitigMaker(l_索引);
            var l_転がし = new UnitigWalk(l_索引);
            foreach (var l_開始 in l_開始kmer)
            {
                var l_期待 = l_従来.Get_Unitig(l_開始).A_配列;
                var l_実際 = l_転がし.Get_走査結果(l_開始);
                Assert.Equal(l_期待, l_実際.A_配列);
                var l_塩基列 = Util.V_変換_塩基列(l_期待);
                Assert.Equal(Enumerable.Range(0, l_期待.Length - p_k長 + 1).Average(i => (double)l_索引.Get_カバレッジ(l_塩基列.AsSpan(i, p_k長))), l_実際.A_平均カバレッジ, 9);
            }
        }

        #endregion
    }
}
