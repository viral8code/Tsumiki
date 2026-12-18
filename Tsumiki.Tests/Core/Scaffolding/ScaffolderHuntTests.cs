using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// Hunt ら (2014) の scaffold の試験の組の形を、端ごとの候補の選びと相互の確かめで確かめる
    /// </summary>
    public class ScaffolderHuntTests
    {
        #region 定数

        /// <summary>
        /// 確定に要求する支持数 (Scaffolder の支持数の下限と同じ)
        /// </summary>
        private const ulong C_支持数の下限 = 3UL;

        /// <summary>
        /// 分かれ道の無い繋がりの支持数
        /// </summary>
        private const ulong C_太い支持数 = 200UL;

        /// <summary>
        /// 期待に対する比で決める形で、1 つの繋がりに期待する本数
        /// </summary>
        private const double C_期待本数 = 200D;

        /// <summary>
        /// 拮抗する分かれ道の片方の支持数
        /// </summary>
        private const ulong C_拮抗の支持数 = 100UL;

        /// <summary>
        /// 優勢な分かれ道の支持数
        /// </summary>
        private const ulong C_多い支持数 = 180UL;

        /// <summary>
        /// 劣勢な分かれ道の支持数
        /// </summary>
        private const ulong C_少ない支持数 = 20UL;

        /// <summary>
        /// contig A
        /// </summary>
        private const int C_A = 1;

        /// <summary>
        /// contig B
        /// </summary>
        private const int C_B = 2;

        /// <summary>
        /// contig C
        /// </summary>
        private const int C_C = 3;

        /// <summary>
        /// contig D
        /// </summary>
        private const int C_D = 4;

        /// <summary>
        /// contig E
        /// </summary>
        private const int C_E = 5;

        /// <summary>
        /// contig F
        /// </summary>
        private const int C_F = 6;

        /// <summary>
        /// contig G
        /// </summary>
        private const int C_G = 7;

        /// <summary>
        /// contig H
        /// </summary>
        private const int C_H = 8;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 試験 1: 2 本の直列を繋ぐ
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験1_2本の直列を繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_空の隣接(C_B);
            V_足す_辺(l_隣接, Get_正(C_A), Get_正(C_B), C_太い支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_B))]);
        }

        /// <summary>
        /// 試験 2: 逆向きの配列を挟む 3 本の直列を、向きを含めて繋ぐ
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験2_逆向きを挟む直列を向きごと繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_空の隣接(C_C);
            V_足す_辺(l_隣接, Get_正(C_A), Get_逆(C_B), C_太い支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_逆(C_B), Get_正(C_C), C_太い支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_逆(C_B)), (Get_逆(C_B), Get_正(C_C))]);
        }

        /// <summary>
        /// 試験 3: 分かれ道が拮抗すれば、分かれる端は繋がない
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験3_分かれ道が拮抗すれば繋がない(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_分かれ道(C_拮抗の支持数, C_拮抗の支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_B))]);
        }

        /// <summary>
        /// 試験 4: 分かれ道の多い側 (C) を繋ぎ、少ない側 (D) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験4_分かれ道の多い側を繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_分かれ道(C_多い支持数, C_少ない支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_B)), (Get_正(C_B), Get_正(C_C))]);
        }

        /// <summary>
        /// 試験 5: 分かれ道の多い側 (D) を繋ぎ、少ない側 (C) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験5_分かれ道の逆の多い側を繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_分かれ道(C_少ない支持数, C_多い支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_B)), (Get_正(C_B), Get_正(C_D))]);
        }

        /// <summary>
        /// 試験 6: 泡の 2 つの道が拮抗すれば、どこも繋がない
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験6_泡が拮抗すればどこも繋がない(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_泡(C_拮抗の支持数, C_拮抗の支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, []);
        }

        /// <summary>
        /// 試験 7: 泡の多い道 (B) を繋ぎ、少ない道の配列 (D) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験7_泡の多い道を繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_泡(C_多い支持数, C_少ない支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_B)), (Get_正(C_B), Get_正(C_C))]);
        }

        /// <summary>
        /// 試験 8: 泡の多い道 (D) を繋ぎ、少ない道の配列 (B) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験8_泡の逆の多い道を繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_泡(C_少ない支持数, C_多い支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [(Get_正(C_A), Get_正(C_D)), (Get_正(C_D), Get_正(C_C))]);
        }

        /// <summary>
        /// 試験 9: 両脇に直列のある泡が拮抗すれば、両脇の直列だけを繋ぐ
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験9_両脇のある泡が拮抗すれば両脇だけを繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_両脇のある泡(C_拮抗の支持数, C_拮抗の支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [.. Get_両脇の辺()]);
        }

        /// <summary>
        /// 試験 10: 両脇に直列のある泡の多い道 (D) を通して全体を繋ぎ、少ない道の配列 (H) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験10_両脇のある泡の多い道を通して繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_両脇のある泡(C_多い支持数, C_少ない支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [.. Get_両脇の辺(), (Get_正(C_C), Get_正(C_D)), (Get_正(C_D), Get_正(C_E))]);
        }

        /// <summary>
        /// 試験 11: 両脇に直列のある泡の多い道 (H) を通して全体を繋ぎ、少ない道の配列 (D) は 1 本で残す
        /// </summary>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら生の支持数で決める形)</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_外す_相互でない辺_試験11_両脇のある泡の逆の多い道を通して繋ぐ(bool p_Is期待に対する比)
        {
            var l_隣接 = Get_両脇のある泡(C_少ない支持数, C_多い支持数, p_Is期待に対する比);
            V_確かめる(l_隣接, [.. Get_両脇の辺(), (Get_正(C_C), Get_正(C_H)), (Get_正(C_H), Get_正(C_E))]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// contig の + の向きの頂点
        /// </summary>
        /// <param name="p_contigID">contig の ID</param>
        /// <returns>頂点番号</returns>
        private static int Get_正(int p_contigID)
        {
            return p_contigID << 1;
        }

        /// <summary>
        /// contig の − の向きの頂点
        /// </summary>
        /// <param name="p_contigID">contig の ID</param>
        /// <returns>頂点番号</returns>
        private static int Get_逆(int p_contigID)
        {
            return (p_contigID << 1) | 1;
        }

        /// <summary>
        /// ID が 1 から p_最大のID までの contig の、候補の無い隣接を作る
        /// </summary>
        /// <param name="p_最大のID">contig の ID の最大</param>
        /// <returns>頂点ごとの候補</returns>
        private static List<Scaffold候補>[] Get_空の隣接(int p_最大のID)
        {
            return [.. Enumerable.Range(0, (p_最大のID + 1) << 1).Select(static _ => new List<Scaffold候補>())];
        }

        /// <summary>
        /// x から y へ続く辺を、逆向きの辺と同じ支持数で足す (Scaffolder の対称化と同じ)
        /// </summary>
        /// <param name="p_隣接">頂点ごとの候補</param>
        /// <param name="p_元">出る頂点</param>
        /// <param name="p_先">入る頂点</param>
        /// <param name="p_支持数">支持するペアの数</param>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か (偽なら期待本数を分からないままにして、生の支持数で決める形にする)</param>
        private static void V_足す_辺(List<Scaffold候補>[] p_隣接, int p_元, int p_先, ulong p_支持数, bool p_Is期待に対する比)
        {
            p_隣接[p_元].Add(Get_候補(p_先, p_支持数, p_Is期待に対する比));
            p_隣接[p_先 ^ 1].Add(Get_候補(p_元 ^ 1, p_支持数, p_Is期待に対する比));
        }

        /// <summary>
        /// 1 つの候補を作る
        /// </summary>
        /// <param name="p_行き先">入る頂点</param>
        /// <param name="p_支持数">支持するペアの数</param>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か</param>
        /// <returns>候補</returns>
        private static Scaffold候補 Get_候補(int p_行き先, ulong p_支持数, bool p_Is期待に対する比)
        {
            return p_Is期待に対する比 ? new Scaffold候補(p_行き先, p_支持数, 0, p_支持数 / C_期待本数, C_期待本数) : new Scaffold候補(p_行き先, p_支持数, 0, 0D);
        }

        /// <summary>
        /// 試験 3〜5 の形: A → B のあと、B → C と B → D に分かれる
        /// </summary>
        /// <param name="p_Cへの支持数">B → C の支持数</param>
        /// <param name="p_Dへの支持数">B → D の支持数</param>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か</param>
        /// <returns>頂点ごとの候補</returns>
        private static List<Scaffold候補>[] Get_分かれ道(ulong p_Cへの支持数, ulong p_Dへの支持数, bool p_Is期待に対する比)
        {
            var l_隣接 = Get_空の隣接(C_D);
            V_足す_辺(l_隣接, Get_正(C_A), Get_正(C_B), C_太い支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_B), Get_正(C_C), p_Cへの支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_B), Get_正(C_D), p_Dへの支持数, p_Is期待に対する比);
            return l_隣接;
        }

        /// <summary>
        /// 試験 6〜8 の形: A → B → C と A → D → C の泡
        /// </summary>
        /// <param name="p_B側の支持数">A → B と B → C の支持数</param>
        /// <param name="p_D側の支持数">A → D と D → C の支持数</param>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か</param>
        /// <returns>頂点ごとの候補</returns>
        private static List<Scaffold候補>[] Get_泡(ulong p_B側の支持数, ulong p_D側の支持数, bool p_Is期待に対する比)
        {
            var l_隣接 = Get_空の隣接(C_D);
            V_足す_辺(l_隣接, Get_正(C_A), Get_正(C_B), p_B側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_B), Get_正(C_C), p_B側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_A), Get_正(C_D), p_D側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_D), Get_正(C_C), p_D側の支持数, p_Is期待に対する比);
            return l_隣接;
        }

        /// <summary>
        /// 試験 9〜11 の形: A → B → C と E → F → G の間の、C → D → E と C → H → E の泡
        /// </summary>
        /// <param name="p_D側の支持数">C → D と D → E の支持数</param>
        /// <param name="p_H側の支持数">C → H と H → E の支持数</param>
        /// <param name="p_Is期待に対する比">期待に対する比で決める形か</param>
        /// <returns>頂点ごとの候補</returns>
        private static List<Scaffold候補>[] Get_両脇のある泡(ulong p_D側の支持数, ulong p_H側の支持数, bool p_Is期待に対する比)
        {
            var l_隣接 = Get_空の隣接(C_H);
            foreach (var (l_元, l_先) in Get_両脇の辺())
            {
                V_足す_辺(l_隣接, l_元, l_先, C_太い支持数, p_Is期待に対する比);
            }

            V_足す_辺(l_隣接, Get_正(C_C), Get_正(C_D), p_D側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_D), Get_正(C_E), p_D側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_C), Get_正(C_H), p_H側の支持数, p_Is期待に対する比);
            V_足す_辺(l_隣接, Get_正(C_H), Get_正(C_E), p_H側の支持数, p_Is期待に対する比);
            return l_隣接;
        }

        /// <summary>
        /// 試験 9〜11 の両脇の直列 (A → B → C と E → F → G) の辺
        /// </summary>
        /// <returns>出る頂点と入る頂点の組</returns>
        private static (int A_元, int A_先)[] Get_両脇の辺()
        {
            return [(Get_正(C_A), Get_正(C_B)), (Get_正(C_B), Get_正(C_C)), (Get_正(C_E), Get_正(C_F)), (Get_正(C_F), Get_正(C_G))];
        }

        /// <summary>
        /// 端ごとに候補を選び、相互の確かめのあとに残る辺 (両向き) が、期待の辺とその逆向きの組と一致することを確かめる
        /// </summary>
        /// <param name="p_隣接">頂点ごとの候補</param>
        /// <param name="p_期待の辺">残ると期待する辺 (片向きだけ書く)</param>
        private static void V_確かめる(List<Scaffold候補>[] p_隣接, (int A_元, int A_先)[] p_期待の辺)
        {
            var l_確定辺 = new (int A_行き先, int A_ギャップ長)?[p_隣接.Length];
            for (var l_頂点 = 2; l_頂点 < p_隣接.Length; l_頂点++)
            {
                Scaffolder.V_確定_Scaffold辺(p_隣接, l_頂点, Consts.ペア結合閾値の既定値, C_支持数の下限, l_確定辺);
            }

            _ = Scaffolder.V_外す_相互でない辺(l_確定辺);
            var l_残った辺 = Enumerable.Range(2, l_確定辺.Length - 2).Where(x => l_確定辺[x] is not null).Select(x => (x, l_確定辺[x]!.Value.A_行き先)).Order().ToList();
            var l_期待 = p_期待の辺.SelectMany(static x => new[] { (x.A_元, x.A_先), (x.A_先 ^ 1, x.A_元 ^ 1) }).Order().ToList();
            Assert.Equal(l_期待, l_残った辺);
        }

        #endregion
    }
}
