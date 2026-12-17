using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// ギャップの端の k-mer 索引が、前の作り (キーごとにギャップの番号の一覧を持つ辞書) と同じ答えを、同じ並びで返すことの検証
    /// </summary>
    public class ギャップkmer索引Tests
    {
        #region 定数

        /// <summary>
        /// 曖昧な塩基の文字
        /// </summary>
        private const char C_曖昧な塩基 = 'N';

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 21;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ギャップの端どうしで k-mer を共有し (1 → 2 → 3 個のギャップ、同じギャップの 2 度目、逆相補を含む)、N を含む配列で、キーの数と、引いたギャップの番号の並びが前の作りと同じ
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(99)]
        public void V_前の作りと同じ答えを同じ並びで返す(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_共有 = Get_乱数配列(p_k長 + 10, l_乱数);
            List<string> l_端群 = [];
            for (var l_ギャップ = 0; l_ギャップ < 40; l_ギャップ++)
            {
                var l_端 = Get_乱数配列(l_乱数.Next(p_k長 - 3, (2 * p_k長) + 30), l_乱数);
                if (l_ギャップ % 7 == 0)
                {
                    l_端 += l_共有;
                }
                else if (l_ギャップ % 7 == 1)
                {
                    l_端 = Util.V_逆相補(l_共有) + l_端;
                }
                else if (l_ギャップ % 7 == 2 && l_端.Length > 10)
                {
                    l_端 = l_端[..5] + C_曖昧な塩基 + l_端[6..];
                }

                l_端群.Add(l_端);
            }

            var l_前 = new Dictionary<KmerKey, List<int>>();
            var l_新 = new ギャップkmer索引(p_k長);
            for (var l_ギャップ = 0; l_ギャップ < l_端群.Count; l_ギャップ++)
            {
                foreach (var l_配列 in new[] { l_端群[l_ギャップ], l_端群[(l_ギャップ * 3) % l_端群.Count], l_端群[l_ギャップ] })
                {
                    V_登録_前の作り(l_前, l_配列, p_k長, l_ギャップ);
                    l_新.V_登録_配列(l_配列, l_ギャップ);
                }
            }

            Assert.Equal(l_前.Count, l_新.A_キー数);
            Assert.Contains(l_前.Values, static x => x.Count >= 3);
            List<string> l_リード群 = [];
            foreach (var l_端 in l_端群)
            {
                for (var l_端の位置 = 0; l_端の位置 + p_k長 + 20 <= l_端.Length; l_端の位置 += 7)
                {
                    var l_断片 = l_端.Substring(l_端の位置, p_k長 + 20);
                    l_リード群.Add(l_断片);
                    if (!l_断片.Contains(C_曖昧な塩基))
                    {
                        l_リード群.Add(Util.V_逆相補(l_断片));
                    }
                }
            }

            l_リード群.Add(l_共有 + l_端群[3]);
            l_リード群.Add(Get_乱数配列(p_k長 + 50, l_乱数));
            l_リード群.Add(Get_乱数配列(p_k長 - 1, l_乱数));
            foreach (var l_リード in l_リード群)
            {
                var l_期待 = Get_一致するギャップ_前の作り(l_前, l_リード, p_k長);
                var l_実際 = l_新.Get_一致するギャップ(l_リード);
                Assert.Equal(l_期待 is null, l_実際 is null);
                if (l_期待 is not null)
                {
                    Assert.Equal(l_期待.ToList(), l_実際!.ToList());
                }
            }
        }

        /// <summary>
        /// 空の索引はキーが 0 個で、何も当たらない
        /// </summary>
        [Fact]
        public void V_空の索引は何も当たらない()
        {
            var l_索引 = new ギャップkmer索引(21);

            Assert.Equal(0, l_索引.A_キー数);
            Assert.Null(l_索引.Get_一致するギャップ(Get_乱数配列(60, new Random(1))));
        }

        /// <summary>
        /// ギャップの番号 0 と、1 つのキーに 1 → 2 → 3 個と増える番号が、入れた順で返る
        /// </summary>
        [Fact]
        public void V_番号0と増える番号が入れた順で返る()
        {
            var l_配列 = Get_乱数配列(C_k長, new Random(2));
            var l_索引 = new ギャップkmer索引(C_k長);

            l_索引.V_登録_配列(l_配列, 5);
            Assert.Equal([5], l_索引.Get_一致するギャップ(l_配列)!.ToList());
            l_索引.V_登録_配列(l_配列, 0);
            l_索引.V_登録_配列(l_配列, 5);
            Assert.Equal([5, 0], l_索引.Get_一致するギャップ(l_配列)!.ToList());
            l_索引.V_登録_配列(Util.V_逆相補(l_配列), 3);
            Assert.Equal([5, 0, 3], l_索引.Get_一致するギャップ(l_配列)!.ToList());
            Assert.Equal(1, l_索引.A_キー数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 前の作りの登録 (キーごとの一覧に、無ければ番号を足す)
        /// </summary>
        /// <param name="p_索引">前の作りの索引</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        private static void V_登録_前の作り(Dictionary<KmerKey, List<int>> p_索引, string p_配列, int p_k長, int p_ギャップ番号)
        {
            var l_窓 = new WideRollingKmer(p_k長);
            foreach (var l_塩基 in p_配列)
            {
                if (!l_窓.Is成功_追加(l_塩基, out var l_窓の鍵))
                {
                    continue;
                }

                var l_鍵 = l_窓の鍵.Get_複製();
                if (!p_索引.TryGetValue(l_鍵, out var l_一覧))
                {
                    l_一覧 = [];
                    p_索引[l_鍵] = l_一覧;
                }

                if (!l_一覧.Contains(p_ギャップ番号))
                {
                    l_一覧.Add(p_ギャップ番号);
                }
            }
        }

        /// <summary>
        /// 前の作りの引き方 (見つけた順に HashSet へ入れる)
        /// </summary>
        /// <param name="p_索引">前の作りの索引</param>
        /// <param name="p_リード">リード</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>当たったギャップの番号、無ければ null</returns>
        private static HashSet<int>? Get_一致するギャップ_前の作り(Dictionary<KmerKey, List<int>> p_索引, string p_リード, int p_k長)
        {
            HashSet<int>? l_見つかった = null;
            var l_窓 = new WideRollingKmer(p_k長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_鍵) && p_索引.TryGetValue(l_鍵, out var l_一覧))
                {
                    l_見つかった ??= [];
                    foreach (var l_g in l_一覧)
                    {
                        _ = l_見つかった.Add(l_g);
                    }
                }
            }

            return l_見つかった;
        }

        /// <summary>
        /// 乱数の塩基配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns>A・C・G・T の配列</returns>
        private static string Get_乱数配列(int p_長さ, Random p_乱数)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        #endregion
    }
}
