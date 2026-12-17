using Tsumiki.Commons;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 環状の複製単位に同じ反復が 2 回現れる形の解きほぐしを固定する
    /// </summary>
    public class CircularRepeatResolutionTests
    {
        #region 定数

        /// <summary>
        /// 曖昧 kmer
        /// </summary>
        private const int C_曖昧kmer = int.MinValue;

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 8;

        /// <summary>
        /// unitig R
        /// </summary>
        private const string C_unitigR = "CTCCGTCAGCTTGTTTGGAGCAGA";

        /// <summary>
        /// unitig A
        /// </summary>
        private const string C_unitigA = "GAGCAGAGTCGTTCTGCGAGGACAGTTCGCGAGCCCTCCGTC";

        /// <summary>
        /// unitig B
        /// </summary>
        private const string C_unitigB = "GAGCAGACCGTCTGTAACAGCTGTATTGAGGTCGTCTCCGTC";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// A の次は B、B の次は A というペア証拠があれば、入口と出口が同じ unitig の環でも 1 本道に解ける
        /// </summary>
        [Fact]
        public void V_解決_短い反復_入口と出口に同じunitigが立つ環でも解ける()
        {
            var (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, _) = Get_環();
            var l_頂点数 = l_グラフ.A_出辺.Count;
            Dictionary<(int, int), ulong> l_ペア連結 = new()
            {
                [(l_先頭配列, l_中間配列)] = 30UL,
                [(l_中間配列, l_先頭配列)] = 28UL,
            };
            var l_解決数 = l_グラフ.V_解決_短い反復(l_unitig配列, [], l_ペア連結, p_反復長の上限: 500, p_優勢閾値: 0.8M, p_最小証拠数: 5UL);
            Assert.Equal(1, l_解決数);
            Assert.Equal(l_頂点数 + 2, l_グラフ.A_出辺.Count);
            Assert.Equal(C_unitigR, l_unitig配列[l_頂点数]);
            var l_Aの次 = Assert.Single(l_グラフ.A_出辺[l_先頭配列]);
            var l_Bの次 = Assert.Single(l_グラフ.A_出辺[l_中間配列]);
            Assert.NotEqual(l_Aの次, l_Bの次);
            Assert.Equal(C_unitigR, l_unitig配列[l_Aの次]);
            Assert.Equal(C_unitigR, l_unitig配列[l_Bの次]);
            Assert.Equal(l_中間配列, Assert.Single(l_グラフ.A_出辺[l_Aの次]));
            Assert.Equal(l_先頭配列, Assert.Single(l_グラフ.A_出辺[l_Bの次]));
        }

        /// <summary>
        /// A の次は A、B の次は B というペア証拠があれば、2 本の独立した環に解ける
        /// </summary>
        [Fact]
        public void V_解決_短い反復_2本の環に分かれる対応付けも同じように解ける()
        {
            var (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, _) = Get_環();
            Dictionary<(int, int), ulong> l_ペア連結 = new()
            {
                [(l_先頭配列, l_先頭配列)] = 30UL,
                [(l_中間配列, l_中間配列)] = 28UL,
            };
            var l_解決数 = l_グラフ.V_解決_短い反復(l_unitig配列, [], l_ペア連結, p_反復長の上限: 500, p_優勢閾値: 0.8M, p_最小証拠数: 5UL);
            Assert.Equal(1, l_解決数);
            var l_Aの次 = Assert.Single(l_グラフ.A_出辺[l_先頭配列]);
            var l_Bの次 = Assert.Single(l_グラフ.A_出辺[l_中間配列]);
            Assert.NotEqual(l_Aの次, l_Bの次);
            Assert.Equal(l_先頭配列, Assert.Single(l_グラフ.A_出辺[l_Aの次]));
            Assert.Equal(l_中間配列, Assert.Single(l_グラフ.A_出辺[l_Bの次]));
        }

        /// <summary>
        /// 1 本の環と 2 本の環の証拠が拮抗していれば解決せずグラフを変えない
        /// </summary>
        [Fact]
        public void V_解決_短い反復_どちらの対応付けとも決まらなければ触らない()
        {
            var (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, l_反復配列) = Get_環();
            Dictionary<(int, int), ulong> l_ペア連結 = new()
            {
                [(l_先頭配列, l_中間配列)] = 15UL,
                [(l_中間配列, l_先頭配列)] = 14UL,
                [(l_先頭配列, l_先頭配列)] = 13UL,
                [(l_中間配列, l_中間配列)] = 12UL,
            };
            var l_頂点数 = l_グラフ.A_出辺.Count;
            var l_解決数 = l_グラフ.V_解決_短い反復(l_unitig配列, [], l_ペア連結, p_反復長の上限: 500, p_優勢閾値: 0.8M, p_最小証拠数: 5UL);
            Assert.Equal(0, l_解決数);
            Assert.Equal(l_頂点数, l_グラフ.A_出辺.Count);
            Assert.Equal(2, l_グラフ.A_出辺[l_反復配列].Count);
        }

        /// <summary>
        /// 反復を跨ぐペアの証拠数が最小証拠数に届かなければ解決せずグラフを変えない
        /// </summary>
        [Fact]
        public void V_解決_短い反復_跨いだペアが足りなければ触らない()
        {
            var (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, l_反復配列) = Get_環();
            Dictionary<(int, int), ulong> l_ペア連結 = new()
            {
                [(l_先頭配列, l_中間配列)] = 2UL,
                [(l_中間配列, l_先頭配列)] = 1UL,
            };
            var l_解決数 = l_グラフ.V_解決_短い反復(l_unitig配列, [], l_ペア連結, p_反復長の上限: 500, p_優勢閾値: 0.8M, p_最小証拠数: 10UL);
            Assert.Equal(0, l_解決数);
            Assert.Equal(2, l_グラフ.A_出辺[l_反復配列].Count);
        }

        /// <summary>
        /// 反復の長さが上限を超えていれば解決せずグラフを変えない
        /// </summary>
        [Fact]
        public void V_解決_短い反復_反復が長すぎれば触らない()
        {
            var (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, l_反復配列) = Get_環();
            Dictionary<(int, int), ulong> l_ペア連結 = new()
            {
                [(l_先頭配列, l_中間配列)] = 30UL,
                [(l_中間配列, l_先頭配列)] = 28UL,
            };
            var l_解決数 = l_グラフ.V_解決_短い反復(l_unitig配列, [], l_ペア連結, p_反復長の上限: C_unitigR.Length - 1, p_優勢閾値: 0.8M, p_最小証拠数: 5UL);
            Assert.Equal(0, l_解決数);
            Assert.Equal(2, l_グラフ.A_出辺[l_反復配列].Count);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// A ・ B ・ R の unitig 配列と、それらから作った kmer 辞書を組み立てる
        /// </summary>
        /// <returns></returns>
        private static (List<string> A_unitig配列, Dictionary<KmerKey, (int, int)> A_kmer辞書) Get_構成()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            List<string> l_unitig配列 = [string.Empty, string.Empty];
            Dictionary<KmerKey, (int, int)> l_kmer辞書 = [];
            var l_ID = 1;
            foreach (var l_配列 in new[]
            {
                C_unitigA,
                C_unitigB,
                C_unitigR
            }

            )
            {
                l_unitig配列.Add(l_配列);
                l_unitig配列.Add(Util.V_逆相補(l_配列));
                for (var l_配列の位置 = C_k長; l_配列の位置 <= l_配列.Length; l_配列の位置++)
                {
                    var l_開始位置 = l_配列の位置 - C_k長;
                    var l_キー = new KmerKey(l_配列.AsSpan(l_開始位置, C_k長));
                    V_登録(l_kmer辞書, l_キー, l_ID, l_開始位置);
                    V_登録(l_kmer辞書, l_キー.Get_逆相補(), -l_ID, l_配列.Length - l_配列の位置);
                }

                l_ID++;
            }

            return (l_unitig配列, l_kmer辞書);
        }

        /// <summary>
        /// k-mer を、それが載る unitig と開始位置の辞書へ登録する
        /// </summary>
        /// <param name="p_辞書">登録先の辞書</param>
        /// <param name="p_キー">登録する k-mer</param>
        /// <param name="p_ID">unitig ID</param>
        /// <param name="p_位置">unitig 内の開始位置</param>
        private static void V_登録(Dictionary<KmerKey, (int, int)> p_辞書, KmerKey p_キー, int p_ID, int p_位置)
        {
            if (p_辞書.TryGetValue(p_キー, out var l_既存))
            {
                if (l_既存.Item1 is not C_曖昧kmer && l_既存.Item1 != p_ID)
                {
                    p_辞書[p_キー] = (C_曖昧kmer, 0);
                }

                return;
            }

            p_辞書[p_キー] = (p_ID, p_位置);
        }

        /// <summary>
        /// A R B R の環を組み、R が入次数 2 ・出次数 2 になっていることまで確かめる
        /// </summary>
        /// <returns></returns>
        private static (UnitigGraph A_グラフ, List<string> A_unitig配列, int A_先頭配列, int A_中間配列, int A_反復配列) Get_環()
        {
            var (l_unitig配列, l_kmer辞書) = Get_構成();
            var l_グラフ = UnitigGraph.Get_グラフ(l_unitig配列, l_kmer辞書, C_k長, C_曖昧kmer);
            var l_先頭配列 = ContigMaker.Get_頂点番号(1);
            var l_中間配列 = ContigMaker.Get_頂点番号(2);
            var l_反復配列 = ContigMaker.Get_頂点番号(3);
            Assert.Equal(2, l_グラフ.A_出辺[l_反復配列].Count);
            Assert.Equal(2, l_グラフ.Get_入次数(l_反復配列));
            Assert.Equal(new HashSet<int> { l_先頭配列, l_中間配列 }, [..l_グラフ.A_出辺[l_反復配列]]);
            return (l_グラフ, l_unitig配列, l_先頭配列, l_中間配列, l_反復配列);
        }

        #endregion
    }
}
