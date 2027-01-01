using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// k-mer を外すたびに作り直す unitig の一覧が、初めから全部 walk した一覧と同じになることの検証
    /// </summary>
    public class UnitigRosterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_roster_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k-mer を外して一覧を作り直す回数
        /// </summary>
        private const int C_外す回数 = 25;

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
        public UnitigRosterTests()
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
        /// 分岐、折り返し、同じ塩基の連なり、環を含む集合から、unitig の全体や端を少しずつ外しても、一覧が初めから作ったものと同じになる
        /// </summary>
        /// <param name="p_k長">偶数は、自分の逆相補と同じ k-mer がある場合を見る</param>
        [Theory]
        [InlineData(5)]
        [InlineData(6)]
        [InlineData(7)]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(65)]
        [InlineData(127)]
        [InlineData(129)]
        [InlineData(191)]
        public void V_外しながら作り直しても初めから作った一覧と同じ(int p_k長)
        {
            for (var l_種 = 0; l_種 < 4; l_種++)
            {
                var l_乱数 = new Random((p_k長 * 10) + l_種);
                var l_元 = Get_乱数配列((p_k長 * 3) + 300, l_乱数);
                var l_片 = Get_乱数配列((p_k長 / 2) + 20, l_乱数);
                var l_環 = Get_乱数配列(p_k長 + 30, l_乱数);
                List<string> l_配列群 = [l_元, l_片 + Util.V_逆相補(l_片) + l_片, new string('A', p_k長 + 5), string.Concat(Enumerable.Repeat("AT", p_k長)), l_環 + l_環];
                for (var l_枝 = 0; l_枝 < 15; l_枝++)
                {
                    var l_位置 = l_乱数.Next(l_元.Length - p_k長 - 20);
                    l_配列群.Add(Get_乱数配列(l_乱数.Next(1, p_k長 + 10), l_乱数) + l_元.Substring(l_位置, p_k長 + 10) + Get_乱数配列(l_乱数.Next(1, p_k長 + 10), l_乱数));
                }

                using var l_索引 = this.V_構築_索引(p_k長, [.. l_配列群]);
                var l_一覧 = new UnitigRoster(l_索引);
                for (var l_回 = 0; l_回 < C_外す回数; l_回++)
                {
                    var l_unitig群 = l_一覧.Get_いまの一覧();
                    Assert.Equal(Get_初めから作った一覧(l_索引), l_unitig群.Select(x => (UnitigWalk.Get_文字列(x.A_塩基列), x.A_平均カバレッジ)));
                    Assert.Equal(l_索引.Get_開始kmer一覧().Select(x => UnitigWalk.Get_文字列(x)), l_一覧.Get_開始kmer一覧().Select(x => UnitigWalk.Get_文字列(x)));
                    foreach (var l_unitig in l_unitig群.Where(_ => l_乱数.Next(12) == 0))
                    {
                        var l_kmer数 = l_unitig.A_塩基列.Length - p_k長 + 1;
                        var l_残す数 = l_乱数.Next(2) == 0 ? 0 : l_乱数.Next(l_kmer数);
                        var l_残す頭 = l_乱数.Next(l_kmer数 - l_残す数 + 1);
                        l_unitig.A_Is外した = true;
                        for (var l_位置 = 0; l_位置 < l_kmer数; l_位置++)
                        {
                            if (l_位置 < l_残す頭 || l_位置 >= l_残す頭 + l_残す数)
                            {
                                l_索引.V_除去(l_unitig.A_塩基列.AsSpan(l_位置, p_k長));
                            }
                        }
                    }
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 開始 k-mer のすべてから walk し、配列もその逆相補も、まだ出ていない unitig だけを並べる
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>unitig の配列と平均カバレッジ</returns>
        private static List<(string A_配列, double A_平均カバレッジ)> Get_初めから作った一覧(TrustedKmerIndex p_索引)
        {
            List<(string, double)> l_結果 = [];
            HashSet<string> l_既出 = [];
            foreach (var l_走査 in UnitigMaker.Get_走査結果群(p_索引, p_索引.Get_開始kmer一覧()))
            {
                if (l_既出.Add(l_走査.A_配列))
                {
                    _ = l_既出.Add(Util.V_逆相補(l_走査.A_配列));
                    l_結果.Add((l_走査.A_配列, l_走査.A_平均カバレッジ));
                }
            }

            return l_結果;
        }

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
