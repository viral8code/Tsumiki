using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core.ContigBuilding
{
    /// <summary>
    /// unitig の k-mer の表を並列に登録しても、1 つのスレッドで番号の順に登録した表と同じ答えを返すことの検証
    /// </summary>
    public class Unitigkmer表の並列登録Tests
    {
        #region 定数

        /// <summary>
        /// 曖昧な k-mer の番兵
        /// </summary>
        private const int C_番兵 = int.MinValue;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じ並びを持つ unitig と、自分の逆相補を含む unitig があっても、件数、曖昧の数、引いた値、続く数が同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_スレッド数">比べるスレッド数</param>
        [Theory]
        [InlineData(6, 4)]
        [InlineData(7, 3)]
        [InlineData(21, 2)]
        [InlineData(21, 4)]
        [InlineData(32, 4)]
        [InlineData(51, 7)]
        [InlineData(97, 16)]
        [InlineData(191, 4)]
        public void V_並列に登録しても同じ(int p_k長, int p_スレッド数)
        {
            var l_乱数 = new Random(p_k長);
            List<string> l_配列群 = [string.Empty, string.Empty];
            var l_共通 = Get_乱数配列(p_k長 + 200, l_乱数);
            for (var l_番号 = 0; l_番号 < 60; l_番号++)
            {
                var l_配列 = Get_乱数配列(l_乱数.Next(1, p_k長 + 400), l_乱数);
                l_配列 = (l_番号 % 6) switch
                {
                    0 => l_配列 + l_共通.Substring(l_乱数.Next(100), p_k長 + 50),
                    1 => l_配列 + Util.V_逆相補(l_共通.Substring(l_乱数.Next(100), p_k長 + 50)),
                    2 => l_配列 + Util.V_逆相補(l_配列),
                    _ => l_配列,
                };
                l_配列群.Add(l_配列);
                l_配列群.Add(Util.V_逆相補(l_配列));
            }

            var l_基準 = new Unitigkmer表(l_配列群, p_k長, C_番兵);
            var l_並列 = new Unitigkmer表(l_配列群, p_k長, C_番兵);
            Assert.Equal(l_基準.V_登録_全unitig(1), l_並列.V_登録_全unitig(p_スレッド数));
            Assert.Equal(l_基準.Count, l_並列.Count);
            Assert.True(l_基準.Count > 1000);
            Assert.Equal(l_基準.Count, l_並列.Count());
            foreach (var l_配列 in l_配列群)
            {
                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    var l_鍵 = new KmerKey(l_配列.AsSpan(l_位置, p_k長));
                    Assert.Equal(l_基準[l_鍵], l_並列[l_鍵]);
                    if (l_基準[l_鍵] is var (l_ID, l_開始) && l_ID != C_番兵)
                    {
                        Assert.Equal(l_基準.Get_続く数(l_ID, l_開始, l_配列.AsSpan(l_位置 + p_k長)), l_並列.Get_続く数(l_ID, l_開始, l_配列.AsSpan(l_位置 + p_k長)));
                    }
                }
            }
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

        #endregion
    }
}
