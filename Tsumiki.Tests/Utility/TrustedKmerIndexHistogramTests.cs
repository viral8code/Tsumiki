using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// カットオフを掛ける前に出現回数ヒストグラムだけを取り出せること
    /// </summary>
    public class TrustedKmerIndexHistogramTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki indexhist tests
        /// </summary>
        private const string C_項目_tsumiki_indexhist_tests = "tsumiki_indexhist_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// この検証で使う k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// すべてのファイルに当たる名前の型
        /// </summary>
        private const string C_すべてのファイル = "*";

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
        public TrustedKmerIndexHistogramTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_indexhist_tests + Guid.NewGuid().ToString(C_GUID書式));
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
        /// カットオフ前のヒストグラムは、登録した回数と一致する
        /// </summary>
        [Fact]
        public void V_カットオフ前のヒストグラムは登録した回数と一致する()
        {
            using var l_インデックス = this.V_構築_索引(out var l_期待値);
            var l_histogram = l_インデックス.Get_出現回数ヒストグラム();
            Assert.Equal(l_期待値, l_histogram);
        }

        /// <summary>
        /// 事前走査でヒストグラムを取っても、その後のカットオフが正しく動くこと
        /// </summary>
        [Fact]
        public void V_ヒストグラム取得は統合ファイルを消費せずカットオフも動く()
        {
            using var l_インデックス = this.V_構築_索引(out var l_期待値);
            var l_事前 = l_インデックス.Get_出現回数ヒストグラム();
            _ = l_インデックス.V_カットオフ(p_カットオフ: 3UL);
            Assert.Equal(l_事前, l_インデックス.A_出現回数ヒストグラム);
            Assert.Equal(l_期待値, l_インデックス.A_出現回数ヒストグラム);
        }

        /// <summary>
        /// まとめた件を残さない入口でも、ヒストグラムは登録した回数と一致し、作業ディレクトリにファイルを残さない
        /// </summary>
        [Fact]
        public void V_結果を残さないヒストグラムも登録した回数と一致する()
        {
            using var l_インデックス = this.V_構築_索引(out var l_期待値);
            var l_histogram = l_インデックス.Get_出現回数ヒストグラム_結果無し();
            Assert.Equal(l_期待値, l_histogram);
            Assert.Empty(Directory.EnumerateFiles(this._作業ディレクトリ, C_すべてのファイル, SearchOption.AllDirectories));
        }

        /// <summary>
        /// 事前走査を挟まなかった場合も A_出現回数ヒストグラム は埋まること (-kc 明示指定時はこちらの経路しか通らない)
        /// </summary>
        [Fact]
        public void V_事前走査を挟まなくてもヒストグラムは記録される()
        {
            using var l_インデックス = this.V_構築_索引(out var l_期待値);
            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.Equal(l_期待値, l_インデックス.A_出現回数ヒストグラム);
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
        /// 位置 i の k-mer を (i % 4) + 1 回登録し、その分布がそのままヒストグラムに現れることを確かめる
        /// </summary>
        /// <param name="p_期待ヒストグラム"></param>
        /// <returns></returns>
        private TrustedKmerIndex V_構築_索引(out Dictionary<ulong, long> p_期待ヒストグラム)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 4
            };
            var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_バイト列 = V_生成_乱数配列(400, p_乱数種: 4_242).Select(Util.Get_塩基ID).ToArray();
            p_期待ヒストグラム = [];
            for (var l_バイト列の位置 = 0; l_バイト列の位置 + C_k長 <= l_バイト列.Length; l_バイト列の位置++)
            {
                var l_times = (ulong)((l_バイト列の位置 % 4) + 1);
                for (var l_内側のインデックス = 0UL; l_内側のインデックス < l_times; l_内側のインデックス++)
                {
                    l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, C_k長));
                }

                p_期待ヒストグラム[l_times] = p_期待ヒストグラム.GetValueOrDefault(l_times, 0L) + 1L;
            }

            return l_インデックス;
        }

        #endregion
    }
}
