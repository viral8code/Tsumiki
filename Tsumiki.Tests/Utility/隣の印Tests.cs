using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// k-mer の前後に続く塩基の印が、足し引きのあとも、1 つずつ引いた結果と同じになることの検証
    /// </summary>
    public class 隣の印Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_neighbor_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// k-mer を足し引きする回数
        /// </summary>
        private const int C_足し引きの回数 = 600;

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
        public 隣の印Tests()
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
        /// 分岐、折り返し、同じ塩基の連なりを含む集合で、印を置いた直後と、足し引きを重ねたあとの次数、深さ、開始点が、1 つずつ引いた結果と同じになる
        /// </summary>
        /// <param name="p_k長">偶数は、自分の逆相補と同じ k-mer がある場合を見る</param>
        [Theory]
        [InlineData(5)]
        [InlineData(6)]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(97)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_足し引きのあとも次数は1つずつ引いた結果と同じ(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_共通 = Get_乱数配列(p_k長 + 40, l_乱数);
            var l_片 = Get_乱数配列((p_k長 / 2) + 20, l_乱数);
            string[] l_配列群 = [Get_乱数配列(p_k長 + 60, l_乱数) + l_共通 + Get_乱数配列(p_k長 + 60, l_乱数), Get_乱数配列(p_k長 + 60, l_乱数) + l_共通, l_片 + Util.V_逆相補(l_片) + l_片, new string('A', p_k長 + 5), string.Concat(Enumerable.Repeat("AT", p_k長))];
            using var l_索引 = this.V_構築_索引(p_k長, l_配列群);
            l_索引.V_用意_隣の印();
            V_確かめる(l_索引, p_k長);
            var l_候補群 = l_配列群.Append(Get_乱数配列(p_k長 + 60, l_乱数)).SelectMany(x => Enumerable.Range(0, x.Length - p_k長 + 1).Select(i => Util.V_変換_塩基列(x.Substring(i, p_k長)))).ToArray();
            for (var l_回 = 0; l_回 < C_足し引きの回数; l_回++)
            {
                var l_kmer = (byte[])l_候補群[l_乱数.Next(l_候補群.Length)].Clone();
                if (l_乱数.Next(4) == 0)
                {
                    l_kmer[l_乱数.Next(2) == 0 ? 0 : ^1] = (byte)(l_乱数.Next(4) + 1);
                }

                if (l_乱数.Next(2) == 0)
                {
                    l_kmer = Util.V_逆相補(l_kmer.AsSpan()).ToArray();
                }

                if (l_乱数.Next(2) == 0)
                {
                    l_索引.V_除去(l_kmer);
                    Assert.False(l_索引.Haskmer(l_kmer));
                }
                else
                {
                    var l_Is無かった = !l_索引.Haskmer(l_kmer);
                    Assert.Equal(l_Is無かった, l_索引.Is成功_追加_信頼kmer(l_kmer, 7UL));
                    Assert.True(!l_Is無かった || l_索引.Get_カバレッジ(l_kmer) == 7UL);
                }
            }

            V_確かめる(l_索引, p_k長);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// すべての k-mer の両方の向きの次数と、開始点の一覧を、1 つずつ引いた結果と比べる
        /// </summary>
        /// <param name="p_索引">隣の印を置いた集合</param>
        /// <param name="p_k長">k 長</param>
        private static void V_確かめる(TrustedKmerIndex p_索引, int p_k長)
        {
            var l_数 = 0;
            foreach (var l_kmer in p_索引.Get_信頼kmer一覧().ToList())
            {
                foreach (var l_向き in new[] { l_kmer, Util.V_逆相補(l_kmer.AsSpan()).ToArray() })
                {
                    Assert.Equal(Enumerable.Range(1, 4).Count(x => p_索引.Haskmer([.. l_向き.AsSpan(1), (byte)x])), p_索引.Get_出次数(l_向き));
                    Assert.Equal(Enumerable.Range(1, 4).Count(x => p_索引.Haskmer([(byte)x, .. l_向き.AsSpan(0, p_k長 - 1)])), p_索引.Get_入次数(l_向き));
                    l_数++;
                }
            }

            Assert.True(l_数 > 20);
            Assert.Equal(p_索引.Get_開始kmer一覧_汎用().Select(Get_文字列), p_索引.Get_開始kmer一覧().Select(Get_文字列));
        }

        /// <summary>
        /// 塩基 ID 列を文字列にする
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <returns></returns>
        private static string Get_文字列(byte[] p_塩基列)
        {
            return string.Concat(p_塩基列.Select(Util.Get_塩基文字));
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
