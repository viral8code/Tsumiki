using Tsumiki.Cores.Evaluation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// リードの裏付けが無い環を開く処理の検証
    /// </summary>
    public class UnsupportedCircleOpenerTests
    {
        #region 定数

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 環の ID
        /// </summary>
        private const string C_環のID = "SCAFFOLD2_circular";

        #endregion

        #region メンバ変数

        /// <summary>
        /// 環の配列
        /// </summary>
        private readonly string _環 = Get_乱数列(new Random(7), 3000);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// どこでもリードが跨いでいる環は、深さによらず残す
        /// </summary>
        /// <param name="p_刻み">リードを切り出す刻み</param>
        [Theory]
        [InlineData(1)]
        [InlineData(15)]
        public void Get_開いた配列群_1周読まれた環は残す(int p_刻み)
        {
            List<(string A_ID, string A_配列)> l_配列群 = [(C_環のID, this._環), ("SCAFFOLD1", this._環[..500])];
            Assert.Equal(l_配列群, UnsupportedCircleOpener.Get_開いた配列群(l_配列群, Get_索引(this._環 + this._環[..(C_リード長 - 1)], p_刻み, 0), C_リード長));
        }

        /// <summary>
        /// 閉じ目を跨ぐリードが無いか、ほかの所の 5% に満たない環は、閉じ目で開いて環状の目印を外す
        /// </summary>
        /// <param name="p_跨ぐ数">閉じ目を跨ぐ取り違えのリードの数 (ほかの所の窓を読むリードは 75 本)</param>
        [Theory]
        [InlineData(0)]
        [InlineData(3)]
        public void Get_開いた配列群_閉じ目が読まれていない環は閉じ目で開く(int p_跨ぐ数)
        {
            var l_回した環 = this._環[1000..] + this._環[..1000];
            var (l_ID, l_配列) = Assert.Single(UnsupportedCircleOpener.Get_開いた配列群([(C_環のID, l_回した環)], Get_索引(this._環, 1, p_跨ぐ数), C_リード長));
            Assert.Equal("SCAFFOLD2", l_ID);
            Assert.Equal(this._環.Length, l_配列.Length);
            Assert.Contains(this._環[20..^20], l_配列);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 線状の配列から一定の刻みで切り出したリードと、環の閉じ目を跨ぐリードの索引を作る
        /// </summary>
        /// <param name="p_配列">リードの元の配列</param>
        /// <param name="p_刻み">切り出す刻み</param>
        /// <param name="p_跨ぐ数">閉じ目を跨ぐリードの数</param>
        /// <returns></returns>
        private ReadMinimizerIndex Get_索引(string p_配列, int p_刻み, int p_跨ぐ数)
        {
            var l_リード群 = Enumerable.Range(0, ((p_配列.Length - C_リード長) / p_刻み) + 1).Select(x => p_配列.Substring(x * p_刻み, C_リード長)).Concat(Enumerable.Repeat(this._環[^75..] + this._環[..75], p_跨ぐ数)).ToList();
            return ReadMinimizerIndex.V_構築(() => l_リード群);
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
