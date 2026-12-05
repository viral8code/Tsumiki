using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// EliminationJoiner のテスト。A + R + B と C + R + D の 2 か所に反復 R があるゲノムで、C 側だけがギャップで繋がっている
    /// </summary>
    public class EliminationJoinerTests
    {
        #region 定数

        /// <summary>
        /// 反復の両側の配列の長さ
        /// </summary>
        private const int C_側の長さ = 1200;

        /// <summary>
        /// 反復の長さ
        /// </summary>
        private const int C_反復長 = 300;

        /// <summary>
        /// 入口の片が反復に載る長さ
        /// </summary>
        private const int C_入口の長さ = 100;

        /// <summary>
        /// 出口の片が反復に載る長さ
        /// </summary>
        private const int C_出口の長さ = 80;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードをずらす幅
        /// </summary>
        private const int C_リードのずれ = 5;

        #endregion

        #region フィールド

        /// <summary>
        /// 反復と、その両側の配列 (反復に接する塩基は互いに違う)
        /// </summary>
        private static readonly string _R = V_生成_配列(C_反復長, 1), _A = V_生成_配列(C_側の長さ, 2) + "A", _B = "G" + V_生成_配列(C_側の長さ, 3), _C = V_生成_配列(C_側の長さ, 4) + "C", _D = "T" + V_生成_配列(C_側の長さ, 5), _E = V_生成_配列(C_側の長さ, 6) + "G";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 残った入口 A と出口 B を R で繋ぎ、C と D の間のギャップも R で埋めて、R だけの配列を外す。配列の向きにはよらない
        /// </summary>
        /// <param name="p_ギャップ">C と D の間のギャップ</param>
        /// <param name="p_逆にする配列">逆相補で渡す配列の番号 (ビットごと)</param>
        [Theory]
        [InlineData("NNNNNNNNNN", 0)]
        [InlineData("n", 0)]
        [InlineData("NNNNNNNNNN", 1)]
        [InlineData("NNNNNNNNNN", 2)]
        [InlineData("NNNNNNNNNN", 4)]
        [InlineData("n", 13)]
        [InlineData("NNNNNNNNNN", 15)]
        public void 繋いだ配列群_片方の組が繋がっていれば残りの組を反復で繋ぐ(string p_ギャップ, int p_逆にする配列)
        {
            List<(string A_ID, string A_配列)> l_配列群 = [("A", _A + _R[..C_入口の長さ]), ("R", _R), ("B", _R[^C_出口の長さ..] + _B), ("CD", Get_繋がった組(p_ギャップ))];
            l_配列群 = [.. l_配列群.Select((x, i) => ((p_逆にする配列 >> i) & 1) == 0 ? x : (x.A_ID, Get_逆相補(x.A_配列)))];

            var l_結果 = EliminationJoiner.Get_繋いだ配列群(l_配列群, () => Get_索引([_A + _R + _B, _C + _R + _D]), out var l_候補数, out var l_繋いだ数);

            Assert.Equal((1, 1), (l_候補数, l_繋いだ数));
            Assert.Equal([Get_正準形(_A + _R + _B), Get_正準形(_C + _R + _D)], l_結果.Select(x => Get_正準形(x.A_配列)));
        }

        /// <summary>
        /// どちらの組も繋がっていない、3 本目の入口がある、残った 2 本が同じ配列の両端にある、のどれかなら何もせず、リードの索引も作らない
        /// </summary>
        /// <param name="p_場合">場合の番号</param>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(2)]
        public void 繋いだ配列群_消去法で決まらなければ何もしない(int p_場合)
        {
            List<(string A_ID, string A_配列)> l_配列群 = p_場合 switch
            {
                0 => [("A", _A + _R[..C_入口の長さ]), ("R", _R), ("B", _R[^C_出口の長さ..] + _B), ("C", _C + _R[..C_入口の長さ]), ("D", _R[^C_出口の長さ..] + _D)],
                1 => [("A", _A + _R[..C_入口の長さ]), ("R", _R), ("B", _R[^C_出口の長さ..] + _B), ("CD", Get_繋がった組("N")), ("E", _E + _R[..C_入口の長さ])],
                _ => [("BA", _R[^C_出口の長さ..] + _B + _A + _R[..C_入口の長さ]), ("R", _R), ("CD", Get_繋がった組("N"))],
            };

            var l_結果 = EliminationJoiner.Get_繋いだ配列群(l_配列群, () => throw new InvalidOperationException(), out var l_候補数, out var l_繋いだ数);

            Assert.Equal((0, 0), (l_候補数, l_繋いだ数));
            Assert.Equal(l_配列群, l_結果);
        }

        /// <summary>
        /// 配列に無い 3 本目の枝がリードにあれば、繋がない
        /// </summary>
        /// <param name="p_Is入口">3 本目の枝が反復の入口にあるか (そうでなければ出口)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 繋いだ配列群_リードに3本目の枝があれば繋がない(bool p_Is入口)
        {
            List<(string A_ID, string A_配列)> l_配列群 = [("A", _A + _R[..C_入口の長さ]), ("R", _R), ("B", _R[^C_出口の長さ..] + _B), ("CD", Get_繋がった組("N"))];
            var l_3本目 = p_Is入口 ? _E + _R : _R + Get_逆相補(_E);

            var l_結果 = EliminationJoiner.Get_繋いだ配列群(l_配列群, () => Get_索引([_A + _R + _B, _C + _R + _D, l_3本目]), out var l_候補数, out var l_繋いだ数);

            Assert.Equal((1, 0), (l_候補数, l_繋いだ数));
            Assert.Equal(l_配列群, l_結果);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ギャップで繋がった C と D
        /// </summary>
        /// <param name="p_ギャップ">ギャップ</param>
        /// <returns>配列</returns>
        private static string Get_繋がった組(string p_ギャップ)
        {
            return _C + _R[..C_出口の長さ] + p_ギャップ + _R[^C_入口の長さ..] + _D;
        }

        /// <summary>
        /// 乱数の種を固定した配列 (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成_配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 逆相補 (未確認の繋ぎ目の印はそのまま)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>逆相補</returns>
        private static string Get_逆相補(string p_配列)
        {
            return Util.V_逆相補_曖昧塩基あり(p_配列);
        }

        /// <summary>
        /// 配列とその逆相補の小さいほう
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>正準形</returns>
        private static string Get_正準形(string p_配列)
        {
            var l_逆相補 = Get_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆相補) < 0 ? p_配列 : l_逆相補;
        }

        /// <summary>
        /// 配列を隙間なく覆うリードの索引
        /// </summary>
        /// <param name="p_ゲノム群">配列</param>
        /// <returns>索引</returns>
        private static ReadMinimizerIndex Get_索引(string[] p_ゲノム群)
        {
            return ReadMinimizerIndex.V_構築(() => p_ゲノム群.SelectMany(g => Enumerable.Range(0, ((g.Length - C_リード長) / C_リードのずれ) + 1).Select(i => g.Substring(i * C_リードのずれ, C_リード長))));
        }

        #endregion
    }
}
