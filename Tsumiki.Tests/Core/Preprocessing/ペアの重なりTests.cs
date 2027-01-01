using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Preprocessing;

namespace Tsumiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// ペアの重なり の、1 塩基ずつ比べた場合との一致
    /// </summary>
    public class ペアの重なりTests
    {
        #region テスト

        /// <summary>
        /// 長さ・断片長・誤り・曖昧塩基・繰り返し・ずれの範囲を変えても、同じ重なりと対抗馬の有無になる
        /// </summary>
        /// <param name="p_乱数の種">乱数の種</param>
        [Theory]
        [InlineData(1)]
        [InlineData(2)]
        [InlineData(3)]
        public void 一塩基ずつ比べたときと同じ重なりになる(int p_乱数の種)
        {
            var l_乱数 = new Random(p_乱数の種);
            for (var l_回 = 0; l_回 < 400; l_回++)
            {
                var l_単位 = l_乱数.Next(4) == 0 ? l_乱数.Next(1, 40) : 700;
                var l_もと = string.Concat(Enumerable.Range(0, l_単位).Select(_ => "ACGT"[l_乱数.Next(4)]));
                var l_断片長 = l_乱数.Next(20, 600);
                var l_断片 = string.Concat(Enumerable.Repeat(l_もと, (l_断片長 / l_単位) + 1))[..l_断片長];
                var l_読み残し = string.Concat(Enumerable.Range(0, 300).Select(_ => "ACGT"[l_乱数.Next(4)]));
                var l_リード1 = Get_誤り入り((l_断片 + l_読み残し)[..l_乱数.Next(10, 300)], l_乱数);
                var l_リード2 = Get_誤り入り((Util.V_逆相補_曖昧塩基あり(l_断片) + l_読み残し)[..l_乱数.Next(10, 300)], l_乱数);
                int? l_最小オフセット = l_乱数.Next(2) == 0 ? null : l_乱数.Next(-100, 200);
                int? l_最大オフセット = l_乱数.Next(2) == 0 ? null : l_乱数.Next(0, 300);
                var l_最小重なり長 = l_乱数.Next(5, 40);

                var l_期待 = Get_1塩基ずつ比べた重なり(l_リード1, Util.V_逆相補_曖昧塩基あり(l_リード2), l_最小重なり長, l_最小オフセット ?? int.MinValue, l_最大オフセット ?? int.MaxValue, out var l_期待の対抗馬);
                var l_結果 = ペアの重なり.Get_重なり(l_リード1, l_リード2, l_最小重なり長, 0.1D, out var l_対抗馬, l_最小オフセット, l_最大オフセット);

                Assert.Equal(l_期待, l_結果);
                Assert.Equal(l_期待の対抗馬, l_対抗馬);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// すべてのずれを 1 塩基ずつ比べて、不一致が 1 割までの最も長い重なりを返す
        /// </summary>
        /// <param name="p_配列1">リード 1</param>
        /// <param name="p_配列2RC">逆相補にしたリード 2</param>
        /// <param name="p_最小重なり長">重なりとみなす最小の長さ</param>
        /// <param name="p_最小オフセット">ずれの下限</param>
        /// <param name="p_最大オフセット">ずれの上限</param>
        /// <param name="p_Has対抗馬">条件を満たす重なりが 2 つ以上あったか</param>
        /// <returns>重なり、無ければ null</returns>
        private static オーバーラップ結果? Get_1塩基ずつ比べた重なり(string p_配列1, string p_配列2RC, int p_最小重なり長, int p_最小オフセット, int p_最大オフセット, out bool p_Has対抗馬)
        {
            List<オーバーラップ結果> l_候補群 = [];
            for (var l_ずれ = -p_配列2RC.Length; l_ずれ <= p_配列1.Length; l_ずれ++)
            {
                var l_位置群 = Enumerable.Range(0, p_配列1.Length).Where(x => x - l_ずれ >= 0 && x - l_ずれ < p_配列2RC.Length).ToArray();
                var l_不一致数 = l_位置群.Count(x => Util.Get_塩基ID(p_配列1[x]) != Util.Get_塩基ID(p_配列2RC[x - l_ずれ]));
                if (l_ずれ >= p_最小オフセット && l_ずれ <= p_最大オフセット && l_位置群.Length >= p_最小重なり長 && l_不一致数 <= (int)(l_位置群.Length * 0.1D))
                {
                    l_候補群.Add(new オーバーラップ結果(l_ずれ, l_位置群.Length, l_不一致数));
                }
            }

            p_Has対抗馬 = l_候補群.Count > 1;
            return l_候補群.Count == 0 ? null : l_候補群.OrderByDescending(static x => x.A_重なり長).ThenBy(static x => x.A_不一致数).ThenBy(static x => x.A_offset).First();
        }

        /// <summary>
        /// ところどころに読み誤りを、まれに曖昧塩基を入れる
        /// </summary>
        /// <param name="p_配列">もとの配列</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns>誤りを入れた配列</returns>
        private static string Get_誤り入り(string p_配列, Random p_乱数)
        {
            var l_Is曖昧も = p_乱数.Next(4) == 0;
            return string.Concat(p_配列.Select(x => p_乱数.Next(40) == 0 ? (l_Is曖昧も ? "ACGTNR" : "ACGT")[p_乱数.Next(l_Is曖昧も ? 6 : 4)] : x));
        }

        #endregion
    }
}
