using Tsumiki.Cores.Evidence;
using Tsumiki.Core;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// ペアの隣接証拠を期待本数との比で測るためのモデル
    /// </summary>
    public class PairedDistanceModelTests
    {
        #region 定数

        /// <summary>
        /// 隣り合う配列の端どうしが重なりうる長さ
        /// </summary>
        private const int C_重なる長さ = 20;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// きれいなクラスタからギャップ長を見つけられることを確かめる
        /// </summary>
        [Fact]
        public void Get_一貫した支持_きれいなクラスタからギャップ長を見つける()
        {
            var l_モデル = Get_モデル();
            List<int> l_標本 = [295, 300, 302, 298, 305, 300];
            var (l_本数, l_ギャップ) = l_モデル.Get_一貫した支持(l_標本, C_重なる長さ);
            Assert.Equal(6, l_本数);
            Assert.InRange(l_ギャップ, 90, 110);
        }

        /// <summary>
        /// 誤マップ由来の裾が過半を占めても、峰から出るギャップ長と本数が変わらないこと
        /// </summary>
        [Fact]
        public void Get_一貫した支持_誤マップの重い裾があってもギャップ長と本数は変わらない()
        {
            var l_モデル = Get_モデル();
            List<int> l_峰 = [295, 300, 302, 298, 305, 300];
            List<int> l_裾 = [2_300, 4_100, 6_907, 8_000, 11_269, 15_000, 3_050, 5_200];
            var (l_本数, l_ギャップ) = l_モデル.Get_一貫した支持([..l_峰, ..l_裾], C_重なる長さ);
            Assert.Equal(6, l_本数);
            Assert.InRange(l_ギャップ, 90, 110);
        }

        /// <summary>
        /// 重なりを引いても最長のフラグメント (450) より長い標本は、密集していても数えない。重なりの分だけ長い標本は数える
        /// </summary>
        [Fact]
        public void Get_一貫した支持_フラグメントより長い標本は密集していても数えない()
        {
            var l_モデル = Get_モデル();
            List<int> l_長い標本 = [1_700, 1_702, 1_705, 1_710, 1_720];

            Assert.Equal((0, 0), l_モデル.Get_一貫した支持(l_長い標本, C_重なる長さ));
            Assert.Equal(2, l_モデル.Get_一貫した支持([300, 310, ..l_長い標本], C_重なる長さ).A_本数);
            Assert.Equal((1, 0), (l_モデル.Get_一貫した支持([465], C_重なる長さ).A_本数, l_モデル.Get_一貫した支持([480], C_重なる長さ).A_本数));
        }

        /// <summary>
        /// 標本を取った配列の大半が短く、長いフラグメントが標本に入らないときは、長さで外さない
        /// </summary>
        [Fact]
        public void Get_一貫した支持_標本を取った配列が短ければ長さで外さない()
        {
            Assert.Equal(2, new PairedDistanceModel(Get_分布(), p_リード長: 100, [1_000, 800, 800]).Get_一貫した支持([1_700, 1_702], C_重なる長さ).A_本数);
        }

        /// <summary>
        /// フラグメント長の標本が無ければ、長さで外さない
        /// </summary>
        [Fact]
        public void Get_一貫した支持_フラグメント長の標本が無ければ長さで外さない()
        {
            Assert.Equal(2, new PairedDistanceModel([], p_リード長: 100).Get_一貫した支持([1_700, 1_702], C_重なる長さ).A_本数);
        }

        /// <summary>
        /// 標本が空なら支持本数は 0 になることを確かめる
        /// </summary>
        [Fact]
        public void Get_一貫した支持_標本が空なら支持本数は0になる()
        {
            Assert.Equal(0, Get_モデル().Get_一貫した支持([], C_重なる長さ).A_本数);
        }

        /// <summary>
        /// 期待位置数は、接合点の両側が短いほど、ギャップが広いほど小さくなること
        /// </summary>
        [Fact]
        public void Get_期待位置数_両側が短いほどギャップが広いほど小さくなる()
        {
            var l_モデル = Get_モデル();
            var l_短い辺 = l_モデル.Get_期待位置数(200L, 200L, 0);
            var l_長い辺 = l_モデル.Get_期待位置数(50_000L, 50_000L, 0);
            Assert.True(l_長い辺 > l_短い辺);
            var l_広いギャップ = l_モデル.Get_期待位置数(50_000L, 50_000L, 200);
            Assert.True(l_長い辺 > l_広いギャップ);
        }

        /// <summary>
        /// 接合点から 1 フラグメント長ぶんの窓しか寄与しないので、それより長い配列では期待位置数は増えない
        /// </summary>
        [Fact]
        public void Get_期待位置数_フラグメント長を超えると増えなくなる()
        {
            var l_モデル = Get_モデル();
            Assert.Equal(l_モデル.Get_期待位置数(50_000L, 50_000L, 0), l_モデル.Get_期待位置数(5_000L, 5_000L, 0), 6);
        }

        /// <summary>
        /// フラグメント長を超えるギャップは跨げないので期待は 0 になること
        /// </summary>
        [Fact]
        public void Get_期待位置数_フラグメント長を超えるギャップは0になる()
        {
            Assert.Equal(0D, Get_モデル().Get_期待位置数(50_000L, 50_000L, 1_000), 6);
        }

        /// <summary>
        /// フラグメントより短い配列では期待位置数が 0 になることを確かめる
        /// </summary>
        [Fact]
        public void Get_期待位置数_単一_フラグメントより短い配列では0になる()
        {
            var l_モデル = Get_モデル();
            Assert.Equal(0D, l_モデル.Get_期待位置数_単一(100L), 6);
            Assert.True(l_モデル.Get_期待位置数_単一(10_000L) > 9_000D);
        }

        /// <summary>
        /// モデルは標本が無ければ使えないことを確かめる
        /// </summary>
        [Fact]
        public void V_モデルは標本が無ければ使えない()
        {
            Assert.False(new PairedDistanceModel([], p_リード長: 100).A_Is使用可能);
            Assert.True(Get_モデル().A_Is使用可能);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 中央 400、おおよそ 350-450 に広がるフラグメント長分布
        /// </summary>
        /// <param name="p_件数"></param>
        /// <returns></returns>
        private static List<int> Get_分布(int p_件数 = 2_000)
        {
            var l_乱数 = new Random(4_649);
            return[..Enumerable.Range(0, p_件数).Select(_ => 400 + l_乱数.Next(-50, 51))];
        }

        /// <summary>
        /// 検証に使う断片長のモデル
        /// </summary>
        /// <returns>断片長のモデル</returns>
        private static PairedDistanceModel Get_モデル() => new(Get_分布(), p_リード長: 100, [10_000]);

        #endregion
    }
}
