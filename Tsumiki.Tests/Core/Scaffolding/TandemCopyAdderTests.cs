using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終配列の縦の反復に写しを足す処理 (TandemCopyAdder) の検証<br/>
    /// G = A (1,000 bp) + 単位の繰り返し + B (1,000 bp)、リードは G の 250 bp の窓 (5 bp おき) を 2 回ずつ、リード長 250 (窓 212 bp)
    /// </summary>
    public class TandemCopyAdderTests
    {
        #region 定数

        /// <summary>
        /// 縦の反復の両脇の長さ
        /// </summary>
        private const int C_脇の長さ = 1000;

        /// <summary>
        /// 縦の反復の単位の長さ
        /// </summary>
        private const int C_単位長 = 60;

        /// <summary>
        /// ゲノムの乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 5151;

        /// <summary>
        /// 代表リード長
        /// </summary>
        private const int C_リード長 = 250;

        /// <summary>
        /// リードの窓をずらす幅
        /// </summary>
        private const int C_リードのずれ = 5;

        /// <summary>
        /// 配列 ID S1
        /// </summary>
        private const string C_ID_S1 = "S1";

        /// <summary>
        /// 配列 ID S2
        /// </summary>
        private const string C_ID_S2 = "S2";

        /// <summary>
        /// 場面 写しが 1 つ足りない
        /// </summary>
        private const string C_場面_足りない = "足りない";

        /// <summary>
        /// 場面 参照どおり
        /// </summary>
        private const string C_場面_参照どおり = "参照どおり";

        /// <summary>
        /// 場面 写しが少ない
        /// </summary>
        private const string C_場面_写しが少ない = "写しが少ない";

        /// <summary>
        /// 写しが少ない場面で、最終配列に残す単位の頭の長さ
        /// </summary>
        private const int C_単位の頭 = 20;

        /// <summary>
        /// 単純な配列の場面の、単位の長さ
        /// </summary>
        private const int C_単純な単位長 = 5;

        /// <summary>
        /// 位相がそろう場面の、単位の長さ
        /// </summary>
        private const int C_位相の単位長 = 20;

        /// <summary>
        /// 近すぎる場面の、2 つの反復の間の長さ
        /// </summary>
        private const int C_反復の間 = 100;

        /// <summary>
        /// 近すぎる場面の、2 つ目の反復の単位の長さ
        /// </summary>
        private const int C_2つ目の単位長 = 70;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 足すか: 単位 60 bp × 3 の G で、最終配列が単位 × 2 なら 1 つ足して G にする。最終配列が G なら足さない。<br/>
        /// G が単位 × 2 で最終配列が単位 + 単位の頭 20 bp なら、写しが 2 つに満たないので候補にせず、写しが少ない数を数える
        /// </summary>
        /// <param name="p_場面">場面</param>
        /// <param name="p_Is足す">写しを足すはずか</param>
        [Theory]
        [InlineData(C_場面_足りない, true)]
        [InlineData(C_場面_参照どおり, false)]
        [InlineData(C_場面_写しが少ない, false)]
        public void 足すか_足した形にしか無い窓がリードにあるときだけ足す(string p_場面, bool p_Is足す)
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(C_単位長);
            var l_G = p_場面 == C_場面_写しが少ない ? l_A + V_繰り返す(l_単位, 2) + l_B : l_A + V_繰り返す(l_単位, 3) + l_B;
            var l_元の配列 = p_場面 switch
            {
                C_場面_足りない => l_A + V_繰り返す(l_単位, 2) + l_B,
                C_場面_写しが少ない => l_A + l_単位 + l_単位[..C_単位の頭] + l_B,
                _ => l_G,
            };

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_元の配列)], l_G);

            Assert.Equal(C_ID_S1, Assert.Single(l_結果).A_ID);
            Assert.Equal(p_Is足す ? l_G : l_元の配列, l_結果[0].A_配列);
            Assert.Equal((p_Is足す ? 1 : 0, p_Is足す ? C_単位長 : 0), (l_統計.A_足した数, l_統計.A_足した長さ));
            Assert.True(p_場面 != C_場面_写しが少ない || l_統計.A_写しが少ない数 >= 1);
            Assert.True(p_場面 == C_場面_写しが少ない || l_統計.A_候補の数 >= 1);
        }

        /// <summary>
        /// 2 つ足す: 単位 60 bp × 4 の G で、最終配列が単位 × 2 なら、1 つ足した形には G にしか無い窓が無いので、2 つ足して G にする (足した長さ 120 bp)
        /// </summary>
        [Fact]
        public void 二つ足す_1つ足した形で足りなければ2つ足す()
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(C_単位長);
            var l_G = l_A + V_繰り返す(l_単位, 4) + l_B;

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_A + V_繰り返す(l_単位, 2) + l_B)], l_G);

            Assert.Equal(l_G, l_結果[0].A_配列);
            Assert.Equal((1, 2 * C_単位長), (l_統計.A_足した数, l_統計.A_足した長さ));
        }

        /// <summary>
        /// 単純な配列: 周期 5 bp の配列 × 30 の最終配列に × 33 の G のリードがあっても足さない。<br/>
        /// この反復は周期 15・20・25 などで何度も見つかるので、単純な配列の数は 2 以上
        /// </summary>
        [Fact]
        public void 単純な配列_周期10以下の繰り返しは候補にしない()
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(C_単純な単位長);
            var l_元の配列 = l_A + V_繰り返す(l_単位, 30) + l_B;

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_元の配列)], l_A + V_繰り返す(l_単位, 33) + l_B);

            Assert.Equal(l_元の配列, l_結果[0].A_配列);
            Assert.Equal(0, l_統計.A_足した数);
            Assert.True(l_統計.A_単純な配列の数 >= 2);
        }

        /// <summary>
        /// 位相がそろう: 単位 20 bp × 12 (240 bp ≥ 212 + 20 − 1) の最終配列に × 13 の G のリードがあっても、足した形にしか無い窓が無いので足さない
        /// </summary>
        [Fact]
        public void 位相がそろう_窓の位相がそろった反復は候補にしない()
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(C_位相の単位長);
            var l_元の配列 = l_A + V_繰り返す(l_単位, 12) + l_B;

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_元の配列)], l_A + V_繰り返す(l_単位, 13) + l_B);

            Assert.Equal(l_元の配列, l_結果[0].A_配列);
            Assert.Equal(0, l_統計.A_足した数);
            Assert.True(l_統計.A_位相がそろう数 >= 1);
        }

        /// <summary>
        /// ほかの所に出る窓: 単位 × 2 の配列と単位 × 3 の配列 (G) を最終配列に並べ、リードが G から来るなら、<br/>
        /// 決め手の窓が G の配列に出るので、どちらも足さない
        /// </summary>
        [Fact]
        public void ほかの所に出る窓_最終配列のほかの所に出る窓は決め手にしない()
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(C_単位長);
            var l_G = l_A + V_繰り返す(l_単位, 3) + l_B;
            var l_足りない = l_A + V_繰り返す(l_単位, 2) + l_B;

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_足りない), (C_ID_S2, l_G)], l_G);

            Assert.Equal([(C_ID_S1, l_足りない), (C_ID_S2, l_G)], l_結果);
            Assert.Equal(0, l_統計.A_足した数);
        }

        /// <summary>
        /// 近すぎる: A + U1 × 3 + C (100 bp) + U2 × 3 + B の G で、最終配列が U1 × 2・U2 × 2 なら、<br/>
        /// どちらも足す形に決まるが、U2 の片が U1 の片と重なるので U1 だけ 1 つ足す
        /// </summary>
        [Fact]
        public void 近すぎる_前に足す反復と片が重なる反復は足さない()
        {
            var (l_A, l_U1, l_B) = V_生成_縦の反復(C_単位長);
            var l_C = V_生成_ゲノム(C_反復の間, C_ゲノムの種 + 4);
            var l_U2 = V_生成_ゲノム(C_2つ目の単位長, C_ゲノムの種 + 5);
            var l_G = l_A + V_繰り返す(l_U1, 3) + l_C + V_繰り返す(l_U2, 3) + l_B;
            var l_元の配列 = l_A + V_繰り返す(l_U1, 2) + l_C + V_繰り返す(l_U2, 2) + l_B;

            var (l_結果, l_統計) = V_足す([(C_ID_S1, l_元の配列)], l_G);

            Assert.Equal(l_A + V_繰り返す(l_U1, 3) + l_C + V_繰り返す(l_U2, 2) + l_B, l_結果[0].A_配列);
            Assert.Equal((1, 1), (l_統計.A_足した数, l_統計.A_近すぎる数));
        }

        /// <summary>
        /// 反復群: 単位 15 bp × 4 の反復は周期 15 で 1 つだけ見つかり、周期 30・45 の反復は周期 15 の反復と重なるので除く
        /// </summary>
        [Fact]
        public void 反復群_約数の周期の反復と重なる反復は除く()
        {
            var (l_A, l_単位, l_B) = V_生成_縦の反復(15);

            var l_反復群 = TandemCopyAdder.Get_反復群(l_A + V_繰り返す(l_単位, 4) + l_B);

            var l_反復 = Assert.Single(l_反復群, static x => x.A_周期 == 15);
            Assert.InRange(l_反復.A_始め, C_脇の長さ - 15, C_脇の長さ);
            Assert.DoesNotContain(l_反復群, static x => x.A_周期 is 30 or 45);
        }

        /// <summary>
        /// 反復群: 短い周期と N を混ぜた乱数の配列で、1 塩基ずつ比べた続きから作った反復と同じになる
        /// </summary>
        [Fact]
        public void 反復群_1塩基ずつ比べた結果と同じになる()
        {
            var l_乱数 = new Random(C_ゲノムの種);
            for (var l_回 = 0; l_回 < 40; l_回++)
            {
                var l_配列 = V_生成_反復の多い配列(l_乱数, 5 + l_乱数.Next(600));
                Assert.Equal(Get_素直な反復群(l_配列), TandemCopyAdder.Get_反復群(l_配列));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// G のリードの索引を作り、配列群に写しを足す
        /// </summary>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_G">リードを切り出すゲノム</param>
        /// <returns>写しを足した配列群と統計</returns>
        private static (List<(string A_ID, string A_配列)> A_結果, 縦の反復に写しを足した統計 A_統計) V_足す(List<(string A_ID, string A_配列)> p_配列群, string p_G)
        {
            var l_リード = V_リードの窓(p_G);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード.Concat(l_リード).ToList());
            var l_結果 = TandemCopyAdder.Get_写しを足した配列群(p_配列群, l_索引, C_リード長, out var l_統計);
            return (l_結果, l_統計);
        }

        /// <summary>
        /// 縦の反復を挟む両脇 A・B と、反復の単位を作る
        /// </summary>
        /// <param name="p_単位長">単位の長さ</param>
        /// <returns>A、単位、B</returns>
        private static (string A_A, string A_単位, string A_B) V_生成_縦の反復(int p_単位長)
        {
            return (V_生成_ゲノム(C_脇の長さ, C_ゲノムの種), V_生成_ゲノム(p_単位長, C_ゲノムの種 + 1), V_生成_ゲノム(C_脇の長さ, C_ゲノムの種 + 2));
        }

        /// <summary>
        /// 前に出た所の写しと、乱数の塩基と、N を混ぜて配列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string V_生成_反復の多い配列(Random p_乱数, int p_長さ)
        {
            var l_配列 = new List<char>();
            while (l_配列.Count < p_長さ)
            {
                var l_周期 = 11 + p_乱数.Next(40);
                var l_続ける長さ = p_乱数.Next(120);
                for (var l_番目 = 0; l_番目 < l_続ける長さ; l_番目++)
                {
                    l_配列.Add(l_配列.Count >= l_周期 ? l_配列[^l_周期] : Consts.塩基文字[p_乱数.Next(4)]);
                }

                l_配列.Add(p_乱数.Next(5) == 0 ? 'N' : Consts.塩基文字[p_乱数.Next(4)]);
            }

            return string.Concat(l_配列.Take(p_長さ));
        }

        /// <summary>
        /// 1 塩基ずつ比べて反復を集める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>反復の始め、終わり (含まない)、周期 (始め、周期の順)</returns>
        private static List<(int A_始め, int A_終わり, int A_周期)> Get_素直な反復群(string p_配列)
        {
            List<(int A_始め, int A_終わり, int A_周期)> l_採った = [];
            for (var l_周期 = TandemCopyAdder.C_周期の最小; l_周期 <= Math.Min(TandemCopyAdder.C_周期の最大, p_配列.Length - 1); l_周期++)
            {
                var l_続き = 0;
                for (var l_位置 = 0; l_位置 + l_周期 <= p_配列.Length; l_位置++)
                {
                    if (l_位置 + l_周期 < p_配列.Length && p_配列[l_位置] != 'N' && p_配列[l_位置] == p_配列[l_位置 + l_周期])
                    {
                        l_続き++;
                        continue;
                    }

                    var l_始め = l_位置 - l_続き;
                    var l_終わり = l_位置 + l_周期;
                    if (l_続き >= TandemCopyAdder.C_続きの下限 && !l_採った.Any(x => x.A_周期 < l_周期 && l_周期 % x.A_周期 == 0 && l_始め < x.A_終わり && x.A_始め < l_終わり && Math.Min(l_終わり, x.A_終わり) - Math.Max(l_始め, x.A_始め) >= (l_終わり - l_始め) / 2))
                    {
                        l_採った.Add((l_始め, l_終わり, l_周期));
                    }

                    l_続き = 0;
                }
            }

            return [.. l_採った.OrderBy(static x => x.A_始め).ThenBy(static x => x.A_周期)];
        }

        /// <summary>
        /// 配列を指定の回数だけ繋ぐ
        /// </summary>
        /// <param name="p_配列">繋ぐ配列</param>
        /// <param name="p_回数">回数</param>
        /// <returns>繋いだ配列</returns>
        private static string V_繰り返す(string p_配列, int p_回数)
        {
            return string.Concat(Enumerable.Repeat(p_配列, p_回数));
        }

        /// <summary>
        /// 乱数の種を固定したゲノム (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>ゲノム</returns>
        private static string V_生成_ゲノム(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列の C_リード長 の窓を C_リードのずれ おきに切り出す<br/>
        /// 末尾まで届く窓も含める
        /// </summary>
        /// <param name="p_配列">切り出す元の配列</param>
        /// <returns>リードの一覧</returns>
        private static List<string> V_リードの窓(string p_配列)
        {
            return [.. Enumerable.Range(0, ((p_配列.Length - C_リード長) / C_リードのずれ) + 1).Select(i => p_配列.Substring(i * C_リードのずれ, C_リード長))];
        }

        #endregion
    }
}
