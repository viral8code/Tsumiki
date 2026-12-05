using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 反復の出口から入口までの距離を求める処理 (RepeatEntranceFinder) の検証
    /// </summary>
    public class RepeatEntranceFinderTests
    {
        #region 公開メソッド

        /// <summary>
        /// 右端が 600 塩基の反復の出口なら、反復の手前の塩基 (601) を入口とし、配列の全体が反復なら入口なし、反復の写しが 1 つか、右端が反復の中なら null
        /// </summary>
        /// <param name="p_写しの数">反復の写しの数</param>
        /// <param name="p_左端">反復の左端から数えた、配列の左端の位置</param>
        /// <param name="p_右端">反復の左端から数えた、配列の右端の位置</param>
        /// <param name="p_入口">入口の塩基の距離、反復の出口でなければ 0</param>
        [Theory]
        [InlineData(2, -1000, 600, 601)]
        [InlineData(2, 0, 600, int.MaxValue)]
        [InlineData(1, -1000, 600, 0)]
        [InlineData(2, -1000, 400, 0)]
        public void Get_反復の出口_入口の塩基を返す(int p_写しの数, int p_左端, int p_右端, int p_入口)
        {
            var l_乱数 = new Random(20261205);
            var l_反復 = Get_乱数列(l_乱数, 600);
            var l_領域群 = Enumerable.Range(0, p_写しの数).Select(_ => Get_乱数列(l_乱数, 1000) + l_反復 + Get_乱数列(l_乱数, 1000)).ToList();
            var l_結果 = RepeatEntranceFinder.Get_反復の出口(Get_索引(l_領域群), l_領域群[0][(1000 + p_左端)..(1000 + p_右端)], 150);
            Assert.Equal(p_入口, l_結果?.A_入口 ?? 0);
            Assert.Empty(l_結果?.A_違う塩基 ?? []);
        }

        /// <summary>
        /// 写しの間で 1 塩基だけ違う所は入口とせず、違う塩基として返す。その塩基を読んだ範囲か、入口から読み始めた範囲だけが、写しを見分ける
        /// </summary>
        [Fact]
        public void Get_反復の出口_写しで違う塩基を入口と間違えない()
        {
            var l_乱数 = new Random(20261205);
            var l_反復 = Get_乱数列(l_乱数, 600);
            var l_別の写し = l_反復[..350] + (l_反復[350] == 'A' ? 'C' : 'A') + l_反復[351..];
            var l_領域群 = new[] { l_反復, l_別の写し }.Select(x => Get_乱数列(l_乱数, 1000) + x + Get_乱数列(l_乱数, 1000)).ToList();
            var l_結果 = RepeatEntranceFinder.Get_反復の出口(Get_索引(l_領域群), l_領域群[0][..1600], 150);
            Assert.NotNull(l_結果);
            Assert.Equal([250], l_結果.A_違う塩基);
            Assert.Equal(601, l_結果.A_入口);
            Assert.Equal([false, true, false, true], new[] { (200, 150), (300, 100), (500, 150), (601, 150) }.Select(x => l_結果.Is見分ける(x.Item1, x.Item2)));
        }

        /// <summary>
        /// 出口が右端の手前にあっても、リード長の範囲なら見つける。出口の手前の違いをリード 1 本で読み通せるなら、出口とみなさない
        /// </summary>
        /// <param name="p_先の長さ">出口から配列の右端までの長さ</param>
        /// <param name="p_Is違いがある">出口の 50 塩基手前に、写しの間の違いがあるか</param>
        /// <param name="p_入口">入口の塩基の距離、見つからなければ 0</param>
        [Theory]
        [InlineData(100, false, 701)]
        [InlineData(300, false, 0)]
        [InlineData(100, true, 0)]
        public void Get_反復の出口_右端の近くの出口を見つける(int p_先の長さ, bool p_Is違いがある, int p_入口)
        {
            var l_乱数 = new Random(20261205);
            var l_反復 = Get_乱数列(l_乱数, 600);
            var l_別の写し = p_Is違いがある ? l_反復[..550] + (l_反復[550] == 'A' ? 'C' : 'A') + l_反復[551..] : l_反復;
            var l_領域群 = new[] { l_反復, l_別の写し }.Select(x => Get_乱数列(l_乱数, 1000) + x + Get_乱数列(l_乱数, 1000)).ToList();
            Assert.Equal(p_入口, RepeatEntranceFinder.Get_反復の出口(Get_索引(l_領域群), l_領域群[0][..(1600 + p_先の長さ)], 150)?.A_入口 ?? 0);
        }

        /// <summary>
        /// 1 か所にしか無い配列の右端の近くに、リードの 3 割が同じ読み誤りをする塩基があっても、反復の出口とみなさない
        /// </summary>
        [Fact]
        public void Get_反復の出口_読み誤りの多い所は出口とみなさない()
        {
            var l_配列 = Get_乱数列(new Random(20261205), 3000);
            var l_誤り = l_配列[..1900] + (l_配列[1900] == 'A' ? 'C' : 'A') + l_配列[1901..];
            var l_リード群 = Enumerable.Range(0, 570).Select(x => (x % 10 < 3 ? l_誤り : l_配列).Substring(5 * x, 150)).ToList();
            Assert.Null(RepeatEntranceFinder.Get_反復の出口(ReadMinimizerIndex.V_構築(() => l_リード群), l_配列[..2000], 150));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 領域を 5 塩基おきに 150 塩基ずつ読んだリードの索引を作る
        /// </summary>
        /// <param name="p_領域群">読む領域</param>
        /// <returns></returns>
        private static ReadMinimizerIndex Get_索引(List<string> p_領域群)
        {
            return ReadMinimizerIndex.V_構築(() => [.. p_領域群.SelectMany(x => Enumerable.Range(0, (x.Length - 150) / 5).Select(i => x.Substring(5 * i, 150)))]);
        }

        /// <summary>
        /// 乱数で塩基の並びを作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns></returns>
        private static string Get_乱数列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[p_乱数.Next(4)]));
        }

        #endregion
    }
}
