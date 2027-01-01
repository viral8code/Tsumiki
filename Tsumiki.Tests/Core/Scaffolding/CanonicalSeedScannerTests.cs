using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Xunit;

namespace Tsumiki.Tests.Core.Scaffolding
{
    /// <summary>
    /// 種を順に取り出す処理と種のふるいを、部分文字列と逆相補からそのまま求めた答えと比べて検証する
    /// </summary>
    public sealed class CanonicalSeedScannerTests
    {
        #region 定数

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 20270102;

        /// <summary>
        /// 配列に使う文字 (塩基のほかに N と小文字を少し混ぜる)
        /// </summary>
        private const string C_文字の並び = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTNa";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 取り出した種が、塩基だけの窓を左から順に並べた正準値と同じになる (種長 31 までと、種より短い配列を含む)
        /// </summary>
        /// <param name="p_種長">種の長さ</param>
        [Theory]
        [InlineData(3)]
        [InlineData(21)]
        [InlineData(25)]
        [InlineData(31)]
        public void Is成功_次_窓ごとに求めた正準値と同じ(int p_種長)
        {
            var l_乱数 = new Random(C_乱数の種 + p_種長);
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_配列 = Get_配列(l_乱数, l_乱数.Next(0, 200));
                List<ulong> l_実際 = [];
                var l_種の列 = new CanonicalSeedScanner(l_配列, p_種長);
                while (l_種の列.Is成功_次(out var l_種))
                {
                    l_実際.Add(l_種);
                }

                Assert.Equal(Get_窓ごとの正準値(l_配列, p_種長), l_実際);
            }
        }

        /// <summary>
        /// 入れた種は必ず「ありうる」になり、入れていない種はほとんど落ちる (空のときは必ず落ちる)
        /// </summary>
        /// <param name="p_数">入れる種の数</param>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(1000)]
        [InlineData(50000)]
        public void Isありうる_入れた種は落とさず_ほかはほとんど落とす(int p_数)
        {
            const int C_調べる数 = 100_000;
            var l_乱数 = new Random(C_乱数の種);
            var l_種集合 = Enumerable.Range(0, p_数).Select(_ => (ulong)l_乱数.NextInt64(1L << 62)).ToHashSet();
            var l_ふるい = new SeedSieve(l_種集合);
            Assert.True(l_種集合.All(l_ふるい.Isありうる));
            var l_通った数 = Enumerable.Range(0, C_調べる数).Select(_ => (ulong)l_乱数.NextInt64(1L << 62)).Count(x => !l_種集合.Contains(x) && l_ふるい.Isありうる(x));
            Assert.True(l_通った数 <= (p_数 == 0 ? 0 : C_調べる数 / 10), $"{l_通った数}");
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_配列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => C_文字の並び[p_乱数.Next(C_文字の並び.Length)])]);
        }

        /// <summary>
        /// 塩基だけの窓の、正準値 (順のままと逆相補の小さいほう)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_種長">種の長さ</param>
        /// <returns>窓の順の正準値</returns>
        private static List<ulong> Get_窓ごとの正準値(string p_配列, int p_種長)
        {
            return [.. Enumerable.Range(0, Math.Max(0, p_配列.Length - p_種長 + 1)).Select(x => p_配列.Substring(x, p_種長)).Where(static x => x.All(Consts.塩基文字.Contains)).Select(static x => Math.Min(Get_値(x), Get_値(Util.V_逆相補(x))))];
        }

        /// <summary>
        /// A=0, C=1, G=2, T=3 として並べた値
        /// </summary>
        /// <param name="p_配列">塩基だけの配列</param>
        /// <returns>値</returns>
        private static ulong Get_値(string p_配列)
        {
            return p_配列.Aggregate(0UL, static (x, y) => (x << 2) | (uint)"ACGT".IndexOf(y));
        }

        #endregion
    }
}
