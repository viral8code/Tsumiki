using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 一致する間まとめて付けた印が、r-mer を 1 つずつ引いて付けた印と同じになることの検証
    /// </summary>
    public class リード支持の表Tests
    {
        #region 定数

        /// <summary>
        /// 並列度
        /// </summary>
        private const int C_スレッド数 = 4;

        /// <summary>
        /// 流すリードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 逆鎖・N・読み誤り・小文字・配列の端をはみ出すリードと、反復・N・r より短い配列で、印が 1 つずつ引いた結果と同じ
        /// </summary>
        /// <param name="p_r長"></param>
        [Theory]
        [InlineData(20)]
        [InlineData(21)]
        [InlineData(31)]
        [InlineData(32)]
        [InlineData(63)]
        [InlineData(64)]
        public void V_印は1つずつ引いた結果と同じ(int p_r長)
        {
            var l_反復 = Get_乱数配列(400, 1);
            var l_左 = Get_乱数配列(3_000, 2);
            var l_右 = Get_乱数配列(3_000, 3);
            string[] l_配列群 = [l_左 + l_反復 + l_右, Util.V_逆相補(l_反復) + "NNNN" + Get_乱数配列(1_500, 4), Get_乱数配列(p_r長 - 1, 5), string.Empty, new string('A', 90) + Get_乱数配列(500, 6), "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"];
            var l_リード群 = Get_リード群(l_配列群, 260);
            HashSet<UInt128> l_リードのrmer = [];
            foreach (var l_リード in l_リード群)
            {
                l_リードのrmer.UnionWith(配列のkmer表.Get_正規形列(l_リード, p_r長).Select(static x => x.A_正規形));
            }

            var l_表 = new リード支持の表(l_配列群, p_r長, C_スレッド数);
            _ = Parallel.ForEach(l_リード群, l_表.V_記録);
            Assert.False(l_表.A_Is空);
            var l_先頭 = 0;
            var (l_有, l_無) = (0, 0);
            foreach (var l_配列 in l_配列群)
            {
                var l_正規形群 = 配列のkmer表.Get_正規形列(l_配列, p_r長).ToDictionary(static x => x.A_位置, static x => x.A_正規形);
                for (var l_位置 = 0; l_位置 + p_r長 <= l_配列.Length; l_位置++)
                {
                    bool? l_期待 = l_正規形群.TryGetValue(l_位置, out var l_正規形) ? l_リードのrmer.Contains(l_正規形) : null;
                    Assert.Equal(l_期待, l_表.Is現れた(l_先頭 + l_位置));
                    l_有 += l_期待 == true ? 1 : 0;
                    l_無 += l_期待 == false ? 1 : 0;
                }

                l_先頭 += l_配列.Length + 1;
            }

            Assert.True(l_有 > 1_000);
            Assert.True(l_無 > 100);
        }

        /// <summary>
        /// どの配列も r より短ければ空になる
        /// </summary>
        [Fact]
        public void V_調べるrmerが無ければ空()
        {
            Assert.True(new リード支持の表(["ACGT", "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN"], 21, C_スレッド数).A_Is空);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列のところどころから、向き・読み誤り・N・小文字・はみ出しを混ぜたリードを切り出す
        /// </summary>
        /// <param name="p_配列群">元の配列</param>
        /// <param name="p_本数">作る本数</param>
        /// <returns></returns>
        private static List<string> Get_リード群(string[] p_配列群, int p_本数)
        {
            var l_乱数 = new Random(11);
            var l_長い配列群 = p_配列群.Where(static x => x.Length > C_リード長).ToArray();
            List<string> l_リード群 = ["ACGT", string.Empty, new string('N', C_リード長)];
            for (var l_番号 = 0; l_番号 < p_本数; l_番号++)
            {
                var l_配列 = l_長い配列群[l_番号 % 5 == 0 ? l_乱数.Next(l_長い配列群.Length) : 0];
                var l_開始 = l_乱数.Next(l_配列.Length - C_リード長);
                var l_片 = l_配列.Substring(l_開始, C_リード長).ToCharArray();
                foreach (var _ in Enumerable.Range(0, l_番号 % 3))
                {
                    l_片[l_乱数.Next(C_リード長)] = Consts.塩基文字[l_乱数.Next(4)];
                }

                if (l_番号 % 7 == 0)
                {
                    l_片[l_乱数.Next(C_リード長)] = 'N';
                }

                var l_文字列 = new string(l_片);
                l_文字列 = l_番号 % 11 == 0 ? l_文字列[..70] + l_文字列[70..75].ToLowerInvariant() + l_文字列[75..] : l_文字列;
                l_文字列 = l_番号 % 13 == 0 ? l_文字列 + Get_乱数配列(20, l_番号) : l_文字列;
                l_リード群.Add(l_番号 % 2 == 0 ? l_文字列 : Util.V_逆相補_曖昧塩基あり(l_文字列));
            }

            return l_リード群;
        }

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion
    }
}
