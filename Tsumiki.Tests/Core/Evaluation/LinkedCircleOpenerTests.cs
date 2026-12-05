using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 両側が線状の配列の端に続く環を開く処理の検証
    /// </summary>
    public class LinkedCircleOpenerTests
    {
        #region 定数

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// フラグメント長
        /// </summary>
        private const int C_フラグメント長 = 400;

        /// <summary>
        /// 環の ID
        /// </summary>
        private const string C_環のID = "SCAFFOLD3_circular";

        #endregion

        #region メンバ変数

        /// <summary>
        /// 染色体の左の配列
        /// </summary>
        private readonly string _左 = Get_乱数列(new Random(1), 4000);

        /// <summary>
        /// 染色体の右の配列
        /// </summary>
        private readonly string _右 = Get_乱数列(new Random(2), 4000);

        /// <summary>
        /// 環に閉じた配列
        /// </summary>
        private readonly string _環 = Get_乱数列(new Random(3), 2500);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 染色体で 2 回続く配列が環に閉じていれば、染色体に続く所の近くで開く。染色体が 1 本の配列でも、2 本に分かれていても同じ
        /// </summary>
        /// <param name="p_Is1本">染色体が 1 本の環で、その切れ目が重複の所にあるか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_開いた組群_染色体の重複の環は開く(bool p_Is1本)
        {
            var l_回した環 = this._環[1000..] + this._環[..1000];
            List<(string A_ID, string A_配列)> l_配列群 = p_Is1本 ? [("SCAFFOLD1", this._右 + this._左), (C_環のID, l_回した環)] : [("SCAFFOLD1", this._左), ("SCAFFOLD2", this._右), (C_環のID, l_回した環)];
            var l_結果 = Assert.Single(LinkedCircleOpener.Get_開いた組群([l_配列群], Get_ペア列(this._左 + this._環 + this._環 + this._右, 20), C_リード長));
            Assert.Equal(l_配列群[..^1], l_結果[..^1]);
            Assert.Equal("SCAFFOLD3", l_結果[^1].A_ID);
            Assert.Equal(2500, l_結果[^1].A_配列.Length);
            Assert.Contains(this._環[C_フラグメント長..^C_フラグメント長], l_結果[^1].A_配列);
        }

        /// <summary>
        /// ある組で開いた環は、染色体の配列の端が離れていて手がかりの無い組でも開き、同じ組のほかの環は残す
        /// </summary>
        [Fact]
        public void Get_開いた組群_ある組で開いた環はほかの組でも開く()
        {
            var l_プラスミド = Get_乱数列(new Random(5), 2500);
            List<(string A_ID, string A_配列)> l_手がかりのある組 = [("SCAFFOLD1", this._左), ("SCAFFOLD2", this._右), (C_環のID, this._環)];
            List<(string A_ID, string A_配列)> l_手がかりの無い組 = [("SCAFFOLD1", this._左[..2000]), (C_環のID, this._環[700..] + this._環[..700]), ("SCAFFOLD4_circular", l_プラスミド)];
            var l_ペア列 = Get_ペア列(this._左 + this._環 + this._環 + this._右, 20).Concat(Get_ペア列(l_プラスミド + l_プラスミド, 20));
            var l_結果 = LinkedCircleOpener.Get_開いた組群([l_手がかりのある組, l_手がかりの無い組], l_ペア列, C_リード長);
            Assert.Equal(["SCAFFOLD3", "SCAFFOLD3"], l_結果.Select(x => x[^1].A_ID == "SCAFFOLD4_circular" ? x[^2].A_ID : x[^1].A_ID));
            Assert.Equal(l_結果[0][^1].A_配列, l_結果[1][1].A_配列);
            Assert.Equal(l_手がかりの無い組[^1], l_結果[1][^1]);
        }

        /// <summary>
        /// 染色体に続くペアが無いか、片側だけか、染色体よりずっと深い環は残す
        /// </summary>
        /// <param name="p_片側のペアの刻み">環の片側だけが染色体に続くペアを切り出す刻み、0 なら入れない</param>
        /// <param name="p_環の刻み">プラスミドのペアを切り出す刻み</param>
        /// <param name="p_Has両側">環の両側が染色体に続くペアも入れるか</param>
        [Theory]
        [InlineData(0, 20, false)]
        [InlineData(20, 20, false)]
        [InlineData(0, 1, true)]
        public void Get_開いた組群_プラスミドの環は残す(int p_片側のペアの刻み, int p_環の刻み, bool p_Has両側)
        {
            List<(string A_ID, string A_配列)> l_配列群 = [("SCAFFOLD1", this._左), ("SCAFFOLD2", this._右), (C_環のID, this._環)];
            var l_ペア列 = Get_ペア列(this._左 + Get_乱数列(new Random(4), 1000) + this._右, 40).Concat(Get_ペア列(this._環 + this._環, p_環の刻み));
            l_ペア列 = p_片側のペアの刻み == 0 ? l_ペア列 : l_ペア列.Concat(Get_ペア列(this._左 + this._環, p_片側のペアの刻み));
            l_ペア列 = p_Has両側 ? l_ペア列.Concat(Get_ペア列(this._左 + this._環 + this._右, 100)) : l_ペア列;
            Assert.Equal(l_配列群, Assert.Single(LinkedCircleOpener.Get_開いた組群([l_配列群], l_ペア列, C_リード長)));
        }

        /// <summary>
        /// 染色体が 1 本の環に閉じ、型違いの短い配列が 2 本残ったゲノムでは、染色体の環を残す
        /// </summary>
        [Fact]
        public void Get_開いた組群_型違いの短い配列だけが続く染色体の環は残す()
        {
            var l_型違い1 = Get_乱数列(new Random(6), 600);
            var l_型違い2 = Get_乱数列(new Random(7), 600);
            List<(string A_ID, string A_配列)> l_配列群 = [("SCAFFOLD1", l_型違い1), ("SCAFFOLD2", l_型違い2), (C_環のID, this._環)];
            var l_別の型 = this._環[..700] + l_型違い1 + this._環[1300..1700] + l_型違い2 + this._環[2300..];
            Assert.Equal(l_配列群, Assert.Single(LinkedCircleOpener.Get_開いた組群([l_配列群], Get_ペア列(this._環 + this._環, 20).Concat(Get_ペア列(l_別の型, 20)), C_リード長)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列から一定の刻みで切り出したペアを返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_刻み">切り出す刻み</param>
        /// <returns></returns>
        private static IEnumerable<(string A_順リード, string A_逆リード)> Get_ペア列(string p_配列, int p_刻み)
        {
            return Enumerable.Range(0, ((p_配列.Length - C_フラグメント長) / p_刻み) + 1).Select(x => (p_配列.Substring(x * p_刻み, C_リード長), Util.V_逆相補(p_配列.Substring((x * p_刻み) + C_フラグメント長 - C_リード長, C_リード長))));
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
