using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// k &gt;= 65 の開始点探しを詰めた値で辿る形にしても、もとの求め方と順・向きまで同じで、引くだけの鍵で引いた所属と深さも同じことの検証
    /// </summary>
    public class 開始kmerの詰めた値の辿りTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの名前の頭
        /// </summary>
        private const string C_作業ディレクトリの頭 = "tsumiki_start_kmer_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 1 つの k-mer を登録する回数
        /// </summary>
        private const int C_登録回数 = 5;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public 開始kmerの詰めた値の辿りTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));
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

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 反復・泡・環・逆相補の反復・縦列反復を含む配列で、開始点の一覧がもとの求め方と順と向きまで同じ
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(65)]
        [InlineData(79)]
        [InlineData(127)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_開始点の一覧がもとの求め方と同じ(int p_k長)
        {
            using var l_索引 = this.V_構築_索引(p_k長, Get_配列群(p_k長));
            var l_期待 = l_索引.Get_開始kmer一覧_汎用().Select(Get_文字列).ToList();
            var l_実際 = l_索引.Get_開始kmer一覧().Select(Get_文字列).ToList();
            Assert.NotEmpty(l_期待);
            Assert.Equal(l_期待, l_実際);
        }

        /// <summary>
        /// k &gt; 128 で、引くだけの鍵で引いた所属と深さが、割り当てた正規形の鍵で数えた値と同じ (1 塩基違いの無い k-mer も含む)
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(129)]
        [InlineData(191)]
        [InlineData(263)]
        public void V_引くだけの鍵で引いた所属と深さが同じ(int p_k長)
        {
            var l_配列群 = Get_配列群(p_k長);
            using var l_索引 = this.V_構築_索引(p_k長, l_配列群);
            var l_回数 = new Dictionary<KmerKey, ulong>();
            foreach (var l_配列 in l_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_k長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    var l_鍵 = KmerKey.Get_正規形(l_バイト列.AsSpan(l_バイト列の位置, p_k長));
                    l_回数[l_鍵] = l_回数.GetValueOrDefault(l_鍵) + C_登録回数;
                }
            }

            var l_乱数 = new Random(p_k長);
            var l_調べた数 = 0;
            foreach (var l_配列 in l_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_k長 <= l_バイト列.Length; l_バイト列の位置 += 7)
                {
                    var l_kmer = l_バイト列.AsSpan(l_バイト列の位置, p_k長).ToArray();
                    if (l_乱数.Next(2) == 0)
                    {
                        var l_位置 = l_乱数.Next(p_k長);
                        l_kmer[l_位置] = (byte)(((l_kmer[l_位置] - 1 + 1 + l_乱数.Next(3)) % 4) + 1);
                    }

                    var l_正規形 = KmerKey.Get_正規形(l_kmer);
                    Assert.Equal(l_索引.Haskmer_正規形(l_正規形), l_索引.Haskmer(l_kmer));
                    Assert.Equal(l_回数.GetValueOrDefault(l_正規形), l_索引.Get_カバレッジ(l_kmer));
                    Assert.Equal(l_索引.Haskmer(l_kmer), l_索引.Haskmer(Util.V_逆相補(l_kmer)));
                    l_調べた数++;
                }
            }

            Assert.True(l_調べた数 > 100);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 反復・泡・環・逆相補の反復・縦列反復を含む配列群
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns>配列群</returns>
        private static string[] Get_配列群(int p_k長)
        {
            var l_反復 = Get_乱数配列(p_k長 + 150, 11);
            var l_泡 = Get_乱数配列((2 * p_k長) + 200, 12);
            var l_泡の変種 = l_泡[..(l_泡.Length / 2)] + (l_泡[l_泡.Length / 2] == 'A' ? 'C' : 'A') + l_泡[((l_泡.Length / 2) + 1)..];
            var l_環 = Get_乱数配列(900, 13);
            var l_逆の反復 = Get_乱数配列(p_k長 + 80, 14);
            var l_縦列 = string.Concat(Enumerable.Repeat(Get_乱数配列(7, 15), 60));
            return
            [
                Get_乱数配列(1_500, 1) + l_反復 + Get_乱数配列(700, 2) + l_反復 + Get_乱数配列(900, 3),
                Get_乱数配列(400, 4) + l_泡 + Get_乱数配列(400, 5),
                Get_乱数配列(400, 4) + l_泡の変種 + Get_乱数配列(400, 5),
                l_環 + l_環[..(p_k長 - 1)],
                Get_乱数配列(600, 6) + l_逆の反復 + Get_乱数配列(500, 7) + Util.V_逆相補(l_逆の反復) + Get_乱数配列(600, 8),
                Get_乱数配列(500, 9) + l_縦列 + Get_乱数配列(500, 10),
            ];
        }

        /// <summary>
        /// 乱数で作る塩基の配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_乱数種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_乱数種)
        {
            var l_乱数 = new Random(p_乱数種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 塩基 ID 列を文字列にする
        /// </summary>
        /// <param name="p_塩基列">塩基 ID 列</param>
        /// <returns>文字列</returns>
        private static string Get_文字列(byte[] p_塩基列)
        {
            return string.Concat(p_塩基列.Select(Util.Get_塩基文字));
        }

        /// <summary>
        /// 配列群の k-mer をすべて決まった回数ずつ登録し、カットオフを掛けた索引
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">配列群</param>
        /// <returns>索引</returns>
        private TrustedKmerIndex V_構築_索引(int p_k長, string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 2
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            var l_索引 = new TrustedKmerIndex(l_作業, p_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_k長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    for (var l_回 = 0; l_回 < C_登録回数; l_回++)
                    {
                        l_索引.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_k長));
                    }
                }
            }

            _ = l_索引.V_カットオフ(p_カットオフ: 2UL);
            return l_索引;
        }

        #endregion
    }
}
