using Tsumiki.Commons;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// カットオフ未満で控えた k-mer による行き止まりの架橋の検証
    /// </summary>
    public class LowCoverageBridgerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki bridger tests
        /// </summary>
        private const string C_項目_tsumiki_bridger_tests = "tsumiki_bridger_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 塩基配列 CGTCGA
        /// </summary>
        private const string C_塩基配列_CGTCGA = "CGTCGA";

        /// <summary>
        /// 項目 G
        /// </summary>
        private const string C_項目_G = "G";

        /// <summary>
        /// 塩基配列 TGTTTGCA
        /// </summary>
        private const string C_塩基配列_TGTTTGCA = "TGTTTGCA";

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 8;

        /// <summary>
        /// k=8 で内部に重複する k-mer を持たない配列
        /// </summary>
        private const string C_主配列 = "GCTAAAGACAATTACATAACATACGGATCCTTAGGCAATTGACCTGAAT";

        /// <summary>
        /// カバレッジが落ち込む k-mer の開始位置の範囲 (両端を含む)
        /// </summary>
        private const int C_谷の先頭 = 14;

        /// <summary>
        /// カバレッジが落ち込む k-mer の開始位置の範囲の終端 (含む)
        /// </summary>
        private const int C_谷の末尾 = 22;

        /// <summary>
        /// 主経路の深さ
        /// </summary>
        private const int C_主経路の深さ = 20;

        /// <summary>
        /// 谷の深さ
        /// </summary>
        private const int C_谷の深さ = 4;

        /// <summary>
        /// カットオフ
        /// </summary>
        private const ulong C_カットオフ = 10UL;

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
        public LowCoverageBridgerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_bridger_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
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
        /// カットオフを割る谷で途切れた実配列は、控えの k-mer で繋ぎ直される
        /// </summary>
        [Fact]
        public void V_カバレッジの谷で途切れた配列は架橋される()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_谷つき(l_索引, C_主配列);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.False(l_索引.Haskmer(Get_kmer(C_主配列, C_谷の先頭)));
            var l_追加数 = LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null);
            Assert.Equal(C_谷の末尾 - C_谷の先頭 + 1, l_追加数);
            for (var l_主配列の位置 = 0; l_主配列の位置 + C_k長 <= C_主配列.Length; l_主配列の位置++)
            {
                Assert.True(l_索引.Haskmer(Get_kmer(C_主配列, l_主配列の位置)), $"位置 {l_主配列の位置} の k-mer が集合に無い");
            }

            Assert.True(l_索引.A_控えkmer数 > 0);
            l_索引.V_解放_控え();
            Assert.Equal(0, l_索引.A_控えkmer数);
        }

        /// <summary>
        /// 行き止まりの先が控えの k-mer だけで終わり、信頼できる k-mer に合流しない枝は足さない
        /// </summary>
        [Fact]
        public void V_合流しない低カバレッジの続きは足さない()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_全kmer(l_索引, C_主配列, C_主経路の深さ);
            V_登録_全kmer(l_索引, C_主配列[^(C_k長 - 1)..] + C_塩基配列_CGTCGA, C_谷の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            var l_追加数 = LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null);
            Assert.Equal(0, l_追加数);
        }

        /// <summary>
        /// 同じくらいの出現回数の続きが 2 つあり、どちら向きからも一本道に決まらない谷は繋がない
        /// </summary>
        [Fact]
        public void V_続きが一本に決まらない谷は架橋しない()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_谷つき(l_索引, C_主配列);
            var l_対立配列 = C_主配列[..21] + C_項目_G + C_主配列[22..];
            for (var l_インデックス = C_谷の先頭; l_インデックス <= 21; l_インデックス++)
            {
                V_登録(l_索引, Get_kmer(l_対立配列, l_インデックス), C_谷の深さ);
            }

            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            var l_追加数 = LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null);
            Assert.Equal(0, l_追加数);
        }

        /// <summary>
        /// 合流先の信頼できる k-mer に既に別の入口があるときは、谷の k-mer が 3 本以上なら合流させ、2 本なら足さない
        /// </summary>
        /// <param name="p_最も浅い深さ">谷の途中の 1 個の出現回数</param>
        /// <param name="p_期待数">足されるはずの k-mer の数</param>
        [Theory]
        [InlineData(3, 9)]
        [InlineData(2, 0)]
        public void V_合流先に別の入口があれば3本以上の道だけ足す(int p_最も浅い深さ, int p_期待数)
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            for (var l_主配列の位置 = 0; l_主配列の位置 + C_k長 <= C_主配列.Length; l_主配列の位置++)
            {
                V_登録(l_索引, Get_kmer(C_主配列, l_主配列の位置), l_主配列の位置 is < C_谷の先頭 or > C_谷の末尾 ? C_主経路の深さ : l_主配列の位置 == C_谷の末尾 ? p_最も浅い深さ : C_谷の深さ);
            }

            var l_合流先 = C_主配列.Substring(C_谷の末尾 + 1, C_k長);
            var l_枝 = C_塩基配列_TGTTTGCA + C_項目_G + l_合流先[..^1];
            Assert.NotEqual(C_主配列[C_谷の末尾], l_枝[^C_k長]);
            V_登録_全kmer(l_索引, l_枝, C_主経路の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(p_期待数, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null));
        }

        /// <summary>
        /// 延長下限を渡すと、合流しない行き止まりの続きを、出現回数が下限以上のあいだ足す
        /// </summary>
        /// <param name="p_延長下限">伸ばす k-mer の出現回数の下限</param>
        /// <param name="p_期待数">足されるはずの k-mer の数</param>
        [Theory]
        [InlineData(3UL, 6)]
        [InlineData(5UL, 0)]
        public void V_合流しない続きは延長下限以上なら足す(ulong p_延長下限, int p_期待数)
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_全kmer(l_索引, C_主配列, C_主経路の深さ);
            V_登録_全kmer(l_索引, C_主配列[^(C_k長 - 1)..] + C_塩基配列_CGTCGA, C_谷の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(p_期待数, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null, p_延長下限));
            Assert.Equal(p_期待数 > 0, l_索引.Haskmer(Get_kmer(C_主配列[^(C_k長 - 1)..] + C_塩基配列_CGTCGA, C_塩基配列_CGTCGA.Length - 1)));
        }

        /// <summary>
        /// 続きの途中で出現回数が延長下限を割ったら、その手前まで足す
        /// </summary>
        [Fact]
        public void V_延長は出現回数が下限を割る手前で止まる()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_全kmer(l_索引, C_主配列, C_主経路の深さ);
            var l_続き = C_主配列[^(C_k長 - 1)..] + C_塩基配列_CGTCGA;
            for (var l_続きの位置 = 0; l_続きの位置 + C_k長 <= l_続き.Length; l_続きの位置++)
            {
                V_登録(l_索引, Get_kmer(l_続き, l_続きの位置), l_続きの位置 < 4 ? C_谷の深さ : 2);
            }

            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(4, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null, 3UL));
            Assert.True(l_索引.Haskmer(Get_kmer(l_続き, 3)));
            Assert.False(l_索引.Haskmer(Get_kmer(l_続き, 4)));
        }

        /// <summary>
        /// 続きが、別の入口のある信頼できる k-mer に入るなら、途中で止めずに合流させる
        /// </summary>
        [Fact]
        public void V_続きがほかの配列の途中に入るなら合流させる()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_全kmer(l_索引, C_主配列, C_主経路の深さ);
            V_登録_全kmer(l_索引, C_主配列[^(C_k長 - 1)..] + C_塩基配列_CGTCGA + C_主配列.Substring(C_谷の先頭, C_k長), C_谷の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(12, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null, 3UL));
        }

        /// <summary>
        /// 分岐してすぐの行き止まり (読み誤りの枝) は、続きがあっても延長しない
        /// </summary>
        [Fact]
        public void V_短い枝の行き止まりは延長しない()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_全kmer(l_索引, C_主配列, C_主経路の深さ);
            var l_枝 = C_主配列.Substring(10, C_k長 - 1) + C_項目_G + C_塩基配列_CGTCGA;
            V_登録_全kmer(l_索引, l_枝[..(C_k長 + 2)], C_主経路の深さ);
            V_登録_全kmer(l_索引, l_枝[3..], C_谷の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(0, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null, 3UL));
        }

        /// <summary>
        /// 谷の両側から伸ばした道が途中で重なっても、どちら向きからも一本道に決まらないなら、k-mer を 1 つあけて繋がない
        /// </summary>
        [Fact]
        public void V_両側から伸ばした道どうしは繋がない()
        {
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            V_登録_谷つき(l_索引, C_主配列);
            V_登録(l_索引, Get_kmer(C_主配列[..27] + C_項目_G, 20), C_谷の深さ);
            V_登録(l_索引, Get_kmer(C_項目_G + C_主配列[17..], 0), C_谷の深さ);
            l_索引.V_適用_カットオフ(C_カットオフ, LowCoverageBridger.C_控えの最小出現回数);
            Assert.Equal(C_谷の末尾 - C_谷の先頭, LowCoverageBridger.Get_架橋kmer数(l_索引, C_k長, null, 3UL));
            _ = Assert.Single(Enumerable.Range(C_谷の先頭, C_谷の末尾 - C_谷の先頭 + 1), x => !l_索引.Haskmer(Get_kmer(C_主配列, x)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 谷の範囲だけ浅く、それ以外を主経路の深さで全 k-mer を登録する
        /// </summary>
        /// <param name="p_索引"></param>
        /// <param name="p_配列"></param>
        private static void V_登録_谷つき(TrustedKmerIndex p_索引, string p_配列)
        {
            for (var l_配列の位置 = 0; l_配列の位置 + C_k長 <= p_配列.Length; l_配列の位置++)
            {
                V_登録(p_索引, Get_kmer(p_配列, l_配列の位置), l_配列の位置 is >= C_谷の先頭 and <= C_谷の末尾 ? C_谷の深さ : C_主経路の深さ);
            }
        }

        /// <summary>
        /// 配列の全 k-mer を同じ深さで登録する
        /// </summary>
        /// <param name="p_索引"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_深さ"></param>
        private static void V_登録_全kmer(TrustedKmerIndex p_索引, string p_配列, int p_深さ)
        {
            for (var l_配列の位置 = 0; l_配列の位置 + C_k長 <= p_配列.Length; l_配列の位置++)
            {
                V_登録(p_索引, Get_kmer(p_配列, l_配列の位置), p_深さ);
            }
        }

        /// <summary>
        /// k-mer を指定回数だけ登録する
        /// </summary>
        /// <param name="p_索引"></param>
        /// <param name="p_kmer"></param>
        /// <param name="p_回数"></param>
        private static void V_登録(TrustedKmerIndex p_索引, byte[] p_kmer, int p_回数)
        {
            for (var l_回数の番号 = 0; l_回数の番号 < p_回数; l_回数の番号++)
            {
                p_索引.V_登録(p_kmer);
            }
        }

        /// <summary>
        /// 配列の位置から k-mer を塩基 ID 列で取り出す
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_位置"></param>
        /// <returns></returns>
        private static byte[] Get_kmer(string p_配列, int p_位置)
        {
            return[..p_配列.Substring(p_位置, C_k長).Select(Util.Get_塩基ID)];
        }

        #endregion
    }
}
