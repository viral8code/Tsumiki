using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 読み誤りだけの短い配列を除く処理 (ErrorFragmentRemover) の検証
    /// </summary>
    public class ErrorFragmentRemoverTests
    {
        #region 公開メソッド

        /// <summary>
        /// 深い配列の読み誤りの断片は除き、元の配列の 4 分の 1 以上の深さの型違い、どの配列とも重ならない浅い断片は残す
        /// </summary>
        /// <param name="p_誤りのリード数">1 塩基違う断片を載せたリードの本数 (元の配列は 400 本)</param>
        /// <param name="p_残る数">残る配列の数</param>
        [Theory]
        [InlineData(4, 2)]
        [InlineData(40, 2)]
        [InlineData(200, 3)]
        public void Get_残した配列群_読み誤りの断片だけを除く(int p_誤りのリード数, int p_残る数)
        {
            var l_乱数 = new Random(20261204);
            var l_深い配列 = Get_乱数列(l_乱数, 1000);
            var l_別の断片 = Get_乱数列(l_乱数, 150);
            var l_断片 = l_深い配列[300..400] + (l_深い配列[400] == 'A' ? 'C' : 'A') + l_深い配列[401..450];
            var l_リード群 = Enumerable.Range(0, 400 * 1000 / 150).Select(x => l_深い配列.Substring(x * 7 % 851, 150)).Concat(Enumerable.Repeat(l_断片, p_誤りのリード数)).Concat(Enumerable.Repeat(l_別の断片, 4)).ToList();
            List<(string A_ID, string A_配列)> l_配列群 = [("S1", l_深い配列), ("S2", l_断片), ("S3", l_別の断片)];
            var l_結果 = ErrorFragmentRemover.Get_残した配列群(l_配列群, ReadMinimizerIndex.V_構築(() => l_リード群), 150);
            Assert.Equal(p_残る数, l_結果.Count);
            Assert.Contains(l_配列群[0], l_結果);
            Assert.Contains(l_配列群[2], l_結果);
        }

        /// <summary>
        /// 深いプラスミドと一部を共有していても、残りの部分が染色体と同じ深さの短い配列は残す
        /// </summary>
        [Fact]
        public void Get_残した配列群_染色体と同じ深さの断片は残す()
        {
            var l_乱数 = new Random(20261204);
            var l_プラスミド = Get_乱数列(l_乱数, 1000);
            var l_染色体 = Get_乱数列(l_乱数, 20_000);
            var l_断片 = Get_乱数列(l_乱数, 100) + l_プラスミド[300..350];
            var l_リード群 = Enumerable.Range(0, 4_000).Select(x => l_プラスミド.Substring(x * 7 % 851, 150)).Concat(Enumerable.Range(0, 1_985).Select(x => l_染色体.Substring(x * 10, 150))).Concat(Enumerable.Repeat(l_断片, 12)).ToList();
            List<(string A_ID, string A_配列)> l_配列群 = [("S1", l_染色体), ("S2", l_プラスミド), ("S3", l_断片)];
            Assert.Equal(l_配列群, ErrorFragmentRemover.Get_残した配列群(l_配列群, ReadMinimizerIndex.V_構築(() => l_リード群), 150));
        }

        /// <summary>
        /// 染色体と同じ本数のリードがあっても、深いプラスミドの 1 か所の型違いなら、向きによらず除き、染色体の一部が続く断片は残す
        /// </summary>
        /// <param name="p_Is逆向き">断片を逆相補で渡すか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_残した配列群_染色体と同じ深さでも型違いは除く(bool p_Is逆向き)
        {
            var l_乱数 = new Random(20261205);
            var l_プラスミド = Get_乱数列(l_乱数, 1000);
            var l_染色体 = Get_乱数列(l_乱数, 20_000);
            var l_型違い = l_プラスミド[300..400] + (l_プラスミド[400] == 'A' ? 'C' : 'A') + l_プラスミド[401..450];
            var l_続く断片 = l_プラスミド[300..400] + Get_乱数列(l_乱数, 50);
            var l_リード群 = Enumerable.Range(0, 4_000).Select(x => l_プラスミド.Substring(x * 7 % 851, 150)).Concat(Enumerable.Range(0, 1_985).Select(x => l_染色体.Substring(x * 10, 150))).Concat(Enumerable.Repeat(l_型違い, 14)).Concat(Enumerable.Repeat(l_続く断片, 14)).ToList();
            List<(string A_ID, string A_配列)> l_配列群 = [("S1", l_染色体), ("S2", l_プラスミド), ("S3", p_Is逆向き ? Util.V_逆相補_曖昧塩基あり(l_型違い) : l_型違い), ("S4", l_続く断片)];
            Assert.Equal([l_配列群[0], l_配列群[1], l_配列群[3]], ErrorFragmentRemover.Get_残した配列群(l_配列群, ReadMinimizerIndex.V_構築(() => l_リード群), 150));
        }

        #endregion

        #region 内部メソッド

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
