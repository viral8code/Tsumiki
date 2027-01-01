using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// unitig の一覧から作った探索器が、k-mer を 1 つずつ調べて作った探索器と同じ答えを返すことの検証
    /// </summary>
    public class UnitigPathFinder索引Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_pathfinder_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 比べる組の数
        /// </summary>
        private const int C_組数 = 1_500;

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
        public UnitigPathFinder索引Tests()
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
        /// 分岐、折り返し、両端が折り返す道、同じ塩基の連なり、環を含む集合で、答えが同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(9)]
        [InlineData(7)]
        [InlineData(11)]
        [InlineData(21)]
        [InlineData(33)]
        [InlineData(63)]
        public void V_一覧から作っても答えは同じ(int p_k長)
        {
            var l_見つかった = 0;
            for (var l_種 = 0; l_種 < 4; l_種++)
            {
                var l_乱数 = new Random((p_k長 * 10) + l_種);
                var l_元 = Get_乱数配列((p_k長 * 3) + 200, l_乱数);
                var l_片 = Get_乱数配列((p_k長 / 2) + 20, l_乱数);
                var l_環 = Get_乱数配列(p_k長 + 30, l_乱数);
                var l_中 = Get_乱数配列(p_k長 + 10, l_乱数);
                var l_端1 = Get_乱数配列(p_k長, l_乱数);
                var l_端2 = Get_乱数配列(p_k長, l_乱数);
                List<string> l_配列群 = [l_元, l_片 + Util.V_逆相補(l_片) + l_片, new string('A', p_k長 + 5), l_環 + l_環, Util.V_逆相補(l_端1) + l_端1 + l_中 + l_端2 + Util.V_逆相補(l_端2)];
                for (var l_枝 = 0; l_枝 < 8; l_枝++)
                {
                    var l_位置 = l_乱数.Next(l_元.Length - p_k長 - 20);
                    l_配列群.Add(Get_乱数配列(l_乱数.Next(1, p_k長 + 10), l_乱数) + l_元.Substring(l_位置, p_k長 + 10) + Get_乱数配列(l_乱数.Next(1, p_k長 + 10), l_乱数));
                }

                using var l_索引 = this.V_構築_索引(p_k長, [.. l_配列群]);
                var l_集合 = new LocalKmerSet(p_k長);
                var l_kmer群 = l_索引.Get_信頼kmer一覧().ToList();
                l_kmer群.ForEach(x => l_集合.V_登録(x));
                var l_一覧から = UnitigPathFinder.Get_探索器(l_索引, l_索引.Get_信頼パック値一覧(), p_k長, 4)!;
                var l_1つずつ = UnitigPathFinder.Get_探索器(l_集合, l_索引.Get_信頼パック値一覧(), p_k長, 4)!;
                for (var l_組 = 0; l_組 < C_組数; l_組++)
                {
                    var l_配列 = l_配列群[l_乱数.Next(l_配列群.Count)];
                    var l_左の位置 = l_乱数.Next(l_配列.Length - p_k長 + 1);
                    var l_左 = Util.V_変換_塩基列(l_配列.Substring(l_左の位置, p_k長));
                    var l_目標 = l_組 % 4 == 0 ? l_kmer群[l_乱数.Next(l_kmer群.Count)] : Util.V_変換_塩基列(l_配列.Substring(l_乱数.Next(l_左の位置, l_配列.Length - p_k長 + 1), p_k長));
                    var l_上限 = l_乱数.Next(2) == 0 ? 100_000 : l_乱数.Next(1, 200);
                    var l_最大長 = l_乱数.Next(200);
                    var l_答え = l_1つずつ.Get_経路(l_左, l_目標, l_最大長, l_上限);
                    Assert.Equal(l_答え, l_一覧から.Get_経路(l_左, l_目標, l_最大長, l_上限));
                    l_見つかった += l_答え is null ? 0 : 1;
                }
            }

            Assert.True(l_見つかった > 50);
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
