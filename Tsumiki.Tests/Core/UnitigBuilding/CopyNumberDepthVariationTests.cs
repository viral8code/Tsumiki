using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Models.UnitigBuilding;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 被覆のばらつきだけでコピー数を増やさないことの検証
    /// </summary>
    public class CopyNumberDepthVariationTests
    {
        #region 定数

        /// <summary>
        /// 単一コピー unitig の本数
        /// </summary>
        private const int C_単一コピーの本数 = 40;

        /// <summary>
        /// 単一コピー unitig の長さ
        /// </summary>
        private const int C_unitig長 = 2_000;

        /// <summary>
        /// 単一コピー unitig の最小カバレッジ
        /// </summary>
        private const double C_最小カバレッジ = 25D;

        /// <summary>
        /// 単一コピー unitig の最大カバレッジ
        /// </summary>
        private const double C_最大カバレッジ = 100D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 単一コピーの被覆が 4 倍まで変動しても、どれも 2 コピー以上にしない
        /// </summary>
        [Fact]
        public void V_被覆が4倍変動しても単一コピーのまま()
        {
            var (l_カバレッジ, l_長さ) = Get_単一コピー群();
            var l_結果 = CopyNumberEstimator.Get_推定結果(l_カバレッジ, l_長さ, p_基準の出所: コピー数基準の出所.Weighted);
            Assert.All(l_カバレッジ.Keys, x => Assert.Equal(1, l_結果.A_コピー数[x]));
        }

        /// <summary>
        /// 被覆が 4 倍変動する中でも、単一コピーの中央の 3 倍・4 倍の被覆の unitig は、それぞれ 3 コピー・4 コピーと判定する
        /// </summary>
        /// <param name="p_倍率">単一コピーの中央に対する被覆の倍率</param>
        [Theory]
        [InlineData(3)]
        [InlineData(4)]
        public void V_被覆が4倍変動しても明確な反復は多コピーにする(int p_倍率)
        {
            var (l_カバレッジ, l_長さ) = Get_単一コピー群();
            var l_反復ID = C_単一コピーの本数 + 1;
            l_カバレッジ[l_反復ID] = p_倍率 * l_カバレッジ.Values.Order().ElementAt(C_単一コピーの本数 / 2);
            l_長さ[l_反復ID] = C_unitig長;
            var l_結果 = CopyNumberEstimator.Get_推定結果(l_カバレッジ, l_長さ, p_基準の出所: コピー数基準の出所.Weighted);
            Assert.Equal(p_倍率, l_結果.A_コピー数[l_反復ID]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// カバレッジが最小から最大まで等間隔に並ぶ単一コピー unitig の集まり
        /// </summary>
        /// <returns>unitig ID ごとのカバレッジと長さ</returns>
        private static (Dictionary<int, double> A_カバレッジ, Dictionary<int, int> A_長さ) Get_単一コピー群()
        {
            Dictionary<int, double> l_カバレッジ = [];
            Dictionary<int, int> l_長さ = [];
            for (var l_単一コピーの本数の番号 = 0; l_単一コピーの本数の番号 < C_単一コピーの本数; l_単一コピーの本数の番号++)
            {
                l_カバレッジ[l_単一コピーの本数の番号 + 1] = C_最小カバレッジ + ((C_最大カバレッジ - C_最小カバレッジ) * l_単一コピーの本数の番号 / (C_単一コピーの本数 - 1));
                l_長さ[l_単一コピーの本数の番号 + 1] = C_unitig長;
            }

            return (l_カバレッジ, l_長さ);
        }

        #endregion
    }
}
