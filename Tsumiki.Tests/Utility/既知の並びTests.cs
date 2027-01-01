using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 既知の並び の答えの確かさ
    /// </summary>
    public class 既知の並びTests
    {
        #region テスト

        /// <summary>
        /// 向き・誤り・曖昧塩基・繰り返し・長さを変えても、答えた窓は並びの同じ k-mer の答えと同じで、調べる窓に抜けも重なりも無い
        /// </summary>
        /// <param name="p_窓の長さ">窓の長さ</param>
        [Theory]
        [InlineData(31)]
        [InlineData(41)]
        [InlineData(64)]
        [InlineData(191)]
        public void 答えた窓は並びの同じkmerの答えと同じ(int p_窓の長さ)
        {
            var l_乱数 = new Random(p_窓の長さ);
            var l_ゲノム = Get_乱数の配列(l_乱数, 6000);
            l_ゲノム = l_ゲノム[..3000] + l_ゲノム[500..1200] + "NNRN" + l_ゲノム[3000..] + new string('A', 300) + string.Concat(Enumerable.Repeat("ACG", 90));
            string[] l_配列群 = [l_ゲノム[..2500], l_ゲノム[2500..2550], l_ゲノム[2400..], l_ゲノム[..64], string.Empty];
            var l_入力 = l_配列群.Select(x =>
            {
                var l_答え = new ulong[既知の並び.Get_答えの語数(x.Length)];
                for (var l_窓 = 0; l_窓 + p_窓の長さ <= x.Length; l_窓++)
                {
                    if (Is付ける(x.Substring(l_窓, p_窓の長さ)))
                    {
                        既知の並び.V_付ける_答え(l_答え, l_窓);
                    }
                }

                return (x, l_答え);
            }).ToList();
            var l_並び = 既知の並び.Get_作成(l_入力, p_窓の長さ)!;
            ulong[] l_作業域 = [];
            var l_答えた数 = 0;
            var l_正しいリードの窓数 = 0;
            for (var l_回 = 0; l_回 < 400; l_回++)
            {
                var l_長さ = l_乱数.Next(0, 600);
                var l_開始 = l_乱数.Next(l_ゲノム.Length - l_長さ);
                var l_Is誤りなし = l_回 % 2 == 0;
                var l_問い = l_ゲノム.Substring(l_開始, l_長さ);
                l_問い = l_Is誤りなし ? l_問い : string.Concat(l_問い.Select(x => l_乱数.Next(80) == 0 ? "ACGTN"[l_乱数.Next(5)] : x));
                l_問い = l_乱数.Next(2) == 0 ? l_問い : Util.V_逆相補_曖昧塩基あり(l_問い);
                var l_読み手 = l_並び.Get_読み手(l_問い, ref l_作業域);
                var l_窓数 = l_問い.Length - p_窓の長さ + 1;
                l_正しいリードの窓数 += l_Is誤りなし ? Math.Max(0, l_窓数) : 0;
                for (var l_窓 = 0; l_窓 < l_窓数;)
                {
                    var l_終わり = l_読み手.Get_続く窓の終わり(l_窓, out var l_答え);

                    Assert.InRange(l_終わり, l_窓 + 1, l_窓数);
                    for (; l_窓 < l_終わり; l_窓++)
                    {
                        if (l_答え is { } l_答えた値)
                        {
                            Assert.Equal(Is付ける(l_問い.Substring(l_窓, p_窓の長さ)), l_答えた値);
                            l_答えた数 += l_Is誤りなし ? 1 : 0;
                        }
                    }
                }
            }

            Assert.True(l_答えた数 > l_正しいリードの窓数 * 0.6D, $"{l_答えた数} / {l_正しいリードの窓数}");
        }

        /// <summary>
        /// 窓が目印より短いか、配列が無ければ作らない
        /// </summary>
        [Fact]
        public void 扱えない入力では作らない()
        {
            Assert.Null(既知の並び.Get_作成([("ACGT", new ulong[1])], 既知の並び.C_目印の長さ - 1));
            Assert.Null(既知の並び.Get_作成([], 既知の並び.C_目印の長さ));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 向きによらず k-mer の中身だけで決まる答え
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>印を付けるなら true</returns>
        private static bool Is付ける(string p_kmer)
        {
            var l_逆 = Util.V_逆相補_曖昧塩基あり(p_kmer);
            var l_正規形 = string.CompareOrdinal(p_kmer, l_逆) <= 0 ? p_kmer : l_逆;
            return l_正規形.Aggregate(17, static (x, y) => unchecked((x * 31) + y)) % 7 != 0;
        }

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[p_乱数.Next(4)]));
        }

        #endregion
    }
}
