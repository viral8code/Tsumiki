using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Xunit;

namespace Tsumiki.Tests.Core.Scaffolding
{
    /// <summary>
    /// 継ぎ目の合意で、リードをファイルに分けて並べて読んでも、続けて 1 回で読んだときと同じ結果になることを検証する
    /// </summary>
    public sealed class JunctionConsensusFillerのファイル分けTests
    {
        #region 定数

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 20270104;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// Phred オフセット
        /// </summary>
        private const int C_Phredオフセット = 33;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 継ぎ目ごとの候補が上限を超える深さでも、間の違うリードが混ざっても、分け方によらず同じ配列と統計になる
        /// </summary>
        /// <param name="p_リード数">リードの数</param>
        [Theory]
        [InlineData(60)]
        [InlineData(600)]
        [InlineData(20000)]
        public void Get_埋めた配列群_ファイルに分けても続けて読んだときと同じ(int p_リード数)
        {
            var l_乱数 = new Random(C_乱数の種 + p_リード数);
            var l_ゲノム = new string([.. Enumerable.Range(0, 3000).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_別の形 = l_ゲノム[..1005] + l_ゲノム[1012..];
            var l_継ぎ目 = Consts.未確認の繋ぎ目.ToString();
            List<(string A_ID, string A_配列)> l_配列群 = [("1", l_ゲノム[..1000] + l_継ぎ目 + l_ゲノム[1020..2000] + l_継ぎ目 + l_ゲノム[1990..])];
            var l_リード群 = Enumerable.Range(0, p_リード数).Select(_ => Get_リード(l_乱数, l_乱数.Next(6) == 0 ? l_別の形 : l_ゲノム)).ToList();
            var l_続けて = JunctionConsensusFiller.Get_埋めた配列群(l_配列群, () => l_リード群, out var l_続けた統計);
            foreach (var l_区切り in new[] { 0, 1, p_リード数 / 3, p_リード数 - 1 })
            {
                var l_分けて = JunctionConsensusFiller.Get_埋めた配列群(l_配列群, [() => l_リード群.Take(l_区切り), () => l_リード群.Skip(l_区切り)], out var l_分けた統計);
                Assert.Equal(l_続けて, l_分けて);
                Assert.Equal(l_続けた統計, l_分けた統計);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の場所と向きの、読み違いと低い品質を少し含むリード
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_元">リードを取る配列</param>
        /// <returns>配列・品質・Phred オフセット</returns>
        private static (string A_配列, string A_品質, int A_Phredオフセット) Get_リード(Random p_乱数, string p_元)
        {
            var l_配列 = p_元.Substring(p_乱数.Next(p_元.Length - C_リード長 + 1), C_リード長).ToCharArray();
            var l_品質 = Enumerable.Range(0, C_リード長).Select(_ => (char)(C_Phredオフセット + p_乱数.Next(2, 41))).ToArray();
            if (p_乱数.Next(3) == 0)
            {
                l_配列[p_乱数.Next(C_リード長)] = Consts.塩基文字[p_乱数.Next(4)];
            }

            var l_リード = new string(l_配列);
            return (p_乱数.Next(2) == 0 ? l_リード : Util.V_逆相補(l_リード), new string(l_品質), C_Phredオフセット);
        }

        #endregion
    }
}
