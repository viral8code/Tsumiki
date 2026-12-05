using Tsumiki.Cores.Evaluation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 両端が重なる深い線状の配列を環に閉じる処理の検証
    /// </summary>
    public class OverlapCircleCloserTests
    {
        #region 定数

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 染色体のリードを切り出す刻み
        /// </summary>
        private const int C_染色体の刻み = 25;

        #endregion

        #region メンバ変数

        /// <summary>
        /// 染色体
        /// </summary>
        private readonly string _染色体 = Get_乱数列(new Random(1), 12_000);

        /// <summary>
        /// プラスミドの 1 周
        /// </summary>
        private readonly string _環 = Get_乱数列(new Random(2), 2_000);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 染色体よりずっと深く、末尾の先が先頭に続く配列は、重なりの片方を除いて環に閉じ、染色体はそのまま残す
        /// </summary>
        /// <param name="p_重なり">両端の重なりの長さ</param>
        [Theory]
        [InlineData(31)]
        [InlineData(88)]
        public void Get_閉じた配列群_両端が重なる深いプラスミドは閉じる(int p_重なり)
        {
            var l_結果 = this.Get_結果(p_重なり, Get_リード群(this._環 + this._環[..(C_リード長 - 1)], 1));
            Assert.Equal("SCAFFOLD2_circular", l_結果[1].A_ID);
            Assert.Equal(this._環.Length, l_結果[1].A_配列.Length);
            Assert.Contains(l_結果[1].A_配列, this._環 + this._環);
        }

        /// <summary>
        /// 染色体の 15 倍に届かない深さの配列、末尾の先が先頭に続くリードが無いか半分に満たない配列、重なりが短いか長すぎる配列は変えない
        /// </summary>
        /// <param name="p_重なり">両端の重なりの長さ</param>
        /// <param name="p_線状の刻み">1 周の中だけのリードを切り出す刻み、0 なら入れない</param>
        /// <param name="p_環の刻み">閉じ目も読むリードを切り出す刻み、0 なら入れない</param>
        [Theory]
        [InlineData(88, 0, 2)]
        [InlineData(88, 1, 0)]
        [InlineData(88, 1, 3)]
        [InlineData(30, 0, 1)]
        [InlineData(140, 0, 1)]
        public void Get_閉じた配列群_環と言い切れない配列は変えない(int p_重なり, int p_線状の刻み, int p_環の刻み)
        {
            var l_リード群 = (p_線状の刻み == 0 ? [] : Get_リード群(this._環 + this._環[..p_重なり], p_線状の刻み)).Concat(p_環の刻み == 0 ? [] : Get_リード群(this._環 + this._環[..(C_リード長 - 1)], p_環の刻み));
            Assert.Equal(this.Get_配列群(p_重なり), this.Get_結果(p_重なり, l_リード群));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 染色体と、両端が重なるプラスミドを返す
        /// </summary>
        /// <param name="p_重なり">両端の重なりの長さ</param>
        /// <returns></returns>
        private List<(string A_ID, string A_配列)> Get_配列群(int p_重なり)
        {
            return [("SCAFFOLD1", this._染色体), ("SCAFFOLD2", this._環 + this._環[..p_重なり])];
        }

        /// <summary>
        /// 染色体と渡したリードの索引で、環に閉じる処理を掛けた結果を返す
        /// </summary>
        /// <param name="p_重なり">両端の重なりの長さ</param>
        /// <param name="p_リード群">プラスミドのリード</param>
        /// <returns></returns>
        private List<(string A_ID, string A_配列)> Get_結果(int p_重なり, IEnumerable<string> p_リード群)
        {
            var l_リード群 = p_リード群.Concat(Get_リード群(this._染色体, C_染色体の刻み)).ToList();
            return OverlapCircleCloser.Get_閉じた配列群(this.Get_配列群(p_重なり), ReadMinimizerIndex.V_構築(() => l_リード群), C_リード長);
        }

        /// <summary>
        /// 配列から一定の刻みで切り出したリードを返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_刻み">切り出す刻み</param>
        /// <returns></returns>
        private static IEnumerable<string> Get_リード群(string p_配列, int p_刻み)
        {
            return Enumerable.Range(0, ((p_配列.Length - C_リード長) / p_刻み) + 1).Select(x => p_配列.Substring(x * p_刻み, C_リード長));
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
