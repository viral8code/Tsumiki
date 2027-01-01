using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 配列の k-mer をまとめて引いた件の番号と、印の無い k-mer の一覧が、1 つずつ引いた結果と同じになることの検証
    /// </summary>
    public class 配列からまとめて引くTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_batch_lookup_tests_";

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
        public 配列からまとめて引くTests()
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
        /// 集合に無い k-mer と曖昧塩基を含む配列の、どの区間を引いても、1 つずつ引いた出現回数と同じ件を指し、当たらなかった件だけが印の無い一覧に残る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(6)]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(65)]
        [InlineData(97)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        public void V_まとめて引いても1つずつ引いた結果と同じ(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_元 = Get_乱数配列(p_k長 + 2_000, l_乱数);
            using var l_索引 = this.V_構築_索引(p_k長, l_元);
            l_索引.V_除去(Util.V_変換_塩基列(l_元.Substring(700, p_k長)));
            var l_配列 = l_元[..(p_k長 + 600)] + "N" + Util.V_逆相補(l_元[600..(p_k長 + 900)]) + Get_乱数配列(p_k長 + 20, l_乱数);
            var l_印 = new ulong[l_索引.Get_印の語数()];
            HashSet<string> l_当たり = [];
            foreach (var (l_開始, l_終わり) in new[] { (0, l_配列.Length - p_k長 + 1), (1, 2), (37, 400), (p_k長 + 590, p_k長 + 700), (300, 300 + 256), (300, 300) })
            {
                var l_番号群 = new int[l_終わり - l_開始];
                l_索引.V_引く_配列(l_配列, l_開始, l_番号群);
                for (var l_位置 = l_開始; l_位置 < l_終わり; l_位置++)
                {
                    var l_並び = l_配列.Substring(l_位置, p_k長);
                    var l_kmer = Util.V_変換_塩基列(l_並び);
                    var l_Isある = !l_並び.Contains('N') && l_索引.Haskmer(l_kmer);
                    var l_番号 = l_番号群[l_位置 - l_開始];
                    Assert.Equal(l_Isある, l_番号 != 信頼kmer表.C_無し);
                    if (l_Isある)
                    {
                        Assert.Contains(string.Concat(l_索引.Get_塩基列_向き(2 * l_番号).Select(Util.Get_塩基文字)), new[] { l_並び, Util.V_逆相補(l_並び) });
                        l_印[l_番号 >> 6] |= 1UL << (l_番号 & 63);
                        _ = l_当たり.Add(l_並び);
                        _ = l_当たり.Add(Util.V_逆相補(l_並び));
                    }
                }
            }

            var l_残り = l_索引.Get_信頼kmer一覧().Select(static x => string.Concat(x.Select(Util.Get_塩基文字))).Where(x => !l_当たり.Contains(x)).ToList();
            Assert.Equal(l_残り, l_索引.Get_印の無いkmer一覧(l_印).Select(static x => string.Concat(x.Select(Util.Get_塩基文字))));
            Assert.True(l_残り.Count > 10);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_乱数"></param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, Random p_乱数)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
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
                A_スレッド数 = 4
            };
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, p_k長);
            foreach (var l_塩基列 in p_配列群.Select(Util.V_変換_塩基列))
            {
                for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
                {
                    l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                    l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                }
            }

            l_索引.V_適用_カットオフ(2UL);
            return l_索引;
        }

        #endregion
    }
}
