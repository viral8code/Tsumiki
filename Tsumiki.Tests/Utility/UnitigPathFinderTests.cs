using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 区間ごとの経路探索が、k-mer を 1 つずつ辿る探索と同じ答えを返すことを確かめる
    /// </summary>
    public class UnitigPathFinderTests
    {
        #region 定数

        /// <summary>
        /// 比べる探索のスレッド数
        /// </summary>
        private const int C_スレッド数 = 4;

        /// <summary>
        /// 状態数の上限に掛からない値
        /// </summary>
        private const int C_十分な上限 = 4_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 分岐、ふくらみ、環、折り返しの多い乱数の集合で、すべての組の答えが同じ
        /// </summary>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_濃さ">すべての k-mer のうち集合に入れる割合 (%)</param>
        /// <param name="p_種">乱数の種</param>
        [Theory]
        [InlineData(3, 40, 1)]
        [InlineData(3, 70, 2)]
        [InlineData(5, 20, 3)]
        [InlineData(5, 30, 4)]
        [InlineData(5, 45, 5)]
        [InlineData(7, 22, 6)]
        [InlineData(7, 28, 7)]
        [InlineData(7, 35, 8)]
        public void V_乱数の集合で一致(int p_k長, int p_濃さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            var l_kmer群 = Enumerable.Range(0, 1 << (2 * p_k長)).Where(_ => l_乱数.Next(100) < p_濃さ).Select(x => Get_kmer(x, p_k長)).ToList();
            var l_件数 = V_比較(l_kmer群, p_k長, l_乱数, 1_000, 24, 60);
            Assert.True(l_件数 > 0);
        }

        /// <summary>
        /// 反復と環のある配列で、状態数の上限の前後も含めて答えが同じ
        /// </summary>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_種">乱数の種</param>
        [Theory]
        [InlineData(21, 11)]
        [InlineData(33, 12)]
        [InlineData(63, 13)]
        public void V_反復のある配列で一致(int p_k長, int p_種)
        {
            var l_乱数 = new Random(p_種);
            var l_反復 = Get_乱数列(l_乱数, 150);
            List<byte> l_配列 = [];
            for (var l_回 = 0; l_回 < 8; l_回++)
            {
                l_配列.AddRange(Get_乱数列(l_乱数, 60 + l_乱数.Next(80)));
                var l_写し = l_反復.ToArray();
                if (l_回 % 3 == 0)
                {
                    l_写し[70] = (byte)((l_写し[70] % 4) + 1);
                }

                l_配列.AddRange(l_回 % 4 == 3 ? Get_逆相補(l_写し) : l_写し);
            }

            var l_環 = Get_乱数列(l_乱数, 90 + p_k長);
            var l_kmer群 = Get_kmer群([.. l_配列], p_k長).Concat(Get_kmer群([.. l_環, .. l_環.Take(p_k長 - 1)], p_k長)).ToList();
            var l_件数 = V_比較(l_kmer群, p_k長, l_乱数, 600, 300, 700);
            Assert.True(l_件数 > 0);
        }

        /// <summary>
        /// 手で読める 1 本道で、埋める配列が返る
        /// </summary>
        [Fact]
        public void V_一本道の配列を返す()
        {
            var l_集合 = new LocalKmerSet(3);
            byte[] l_配列 = [1, 1, 2, 1, 4, 4, 2, 2];
            foreach (var l_kmer in Get_kmer群(l_配列, 3))
            {
                l_集合.V_登録(l_kmer);
            }

            var l_探索器 = Get_探索器(l_集合, Get_kmer群(l_配列, 3), 3);
            Assert.Equal("AT", l_探索器.Get_経路([1, 1, 2], [4, 2, 2], 2, C_十分な上限));
            Assert.Null(l_探索器.Get_経路([1, 1, 2], [4, 2, 2], 1, C_十分な上限));
        }

        /// <summary>
        /// 偶数の k と 64 を超える k は扱わない
        /// </summary>
        [Fact]
        public void V_扱わないkではnull()
        {
            Assert.Null(UnitigPathFinder.Get_探索器(new LocalKmerSet(4), [], 4, C_スレッド数));
            Assert.Null(UnitigPathFinder.Get_探索器(new LocalKmerSet(65), [], 65, C_スレッド数));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数で選んだ組について 2 つの探索の答えを比べ、経路が見つかった組を数える
        /// </summary>
        /// <param name="p_kmer群">集合に入れる k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_組数">比べる組の数</param>
        /// <param name="p_最大長の上限">埋める長さの上限に使う最大の値</param>
        /// <param name="p_小さい上限">状態数の上限に使う小さい値の最大</param>
        /// <returns>経路が見つかった組の数</returns>
        private static int V_比較(List<byte[]> p_kmer群, int p_k長, Random p_乱数, int p_組数, int p_最大長の上限, int p_小さい上限)
        {
            var l_集合 = new LocalKmerSet(p_k長);
            foreach (var l_kmer in p_kmer群)
            {
                l_集合.V_登録(l_kmer);
            }

            var l_探索器 = Get_探索器(l_集合, p_kmer群, p_k長);
            var l_件数 = 0;
            for (var l_組 = 0; l_組 < p_組数; l_組++)
            {
                var l_左 = p_kmer群[p_乱数.Next(p_kmer群.Count)];
                var l_目標 = p_乱数.Next(3) == 0 ? p_kmer群[p_乱数.Next(p_kmer群.Count)] : Get_歩いた先(l_集合, l_左, p_乱数.Next(p_k長 + p_最大長の上限), p_乱数);
                if (p_乱数.Next(4) == 0)
                {
                    l_目標 = Get_逆相補(l_目標);
                }

                var l_最大長 = p_乱数.Next(p_最大長の上限);
                var l_上限 = p_乱数.Next(2) == 0 ? C_十分な上限 : p_乱数.Next(1, p_小さい上限);
                var (l_経路, l_判定) = ConstrainedPathFinder.Get_経路(l_左, l_目標, 0, l_最大長, l_集合, p_k長, l_上限);
                var l_答え = l_判定 == ギャップ充填判定.充填済み ? l_経路 : null;
                Assert.Equal(l_答え, l_探索器.Get_経路(l_左, l_目標, l_最大長, l_上限));
                l_件数 += l_答え is null ? 0 : 1;
            }

            return l_件数;
        }

        /// <summary>
        /// k-mer の並びから探索器を作る
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_kmer群">集合に入れた k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static UnitigPathFinder Get_探索器(LocalKmerSet p_集合, IEnumerable<byte[]> p_kmer群, int p_k長)
        {
            return UnitigPathFinder.Get_探索器(p_集合, p_kmer群.Select(x => TrustedKmerIndex.Get_正規形_中(x)).Distinct().ToArray(), p_k長, C_スレッド数)!;
        }

        /// <summary>
        /// 集合の中を乱数で進んだ先の k-mer
        /// </summary>
        /// <param name="p_集合">k-mer 集合</param>
        /// <param name="p_左">始まりの k-mer</param>
        /// <param name="p_歩数">進む歩数 (行き止まりなら途中で止まる)</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns></returns>
        private static byte[] Get_歩いた先(LocalKmerSet p_集合, byte[] p_左, int p_歩数, Random p_乱数)
        {
            var l_今 = p_左;
            for (var l_歩 = 0; l_歩 < p_歩数; l_歩++)
            {
                var l_続き = Enumerable.Range(1, 4).Select(x => (byte[])[.. l_今.AsSpan(1), (byte)x]).Where(x => p_集合.Haskmer(x)).ToArray();
                if (l_続き.Length == 0)
                {
                    break;
                }

                l_今 = l_続き[p_乱数.Next(l_続き.Length)];
            }

            return l_今;
        }

        /// <summary>
        /// 番号を塩基 ID の並びにする
        /// </summary>
        /// <param name="p_番号">2 bit ずつ読む番号</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static byte[] Get_kmer(int p_番号, int p_k長)
        {
            return [.. Enumerable.Range(0, p_k長).Select(x => (byte)(((p_番号 >> (2 * x)) & 3) + 1))];
        }

        /// <summary>
        /// 配列に現れる k-mer
        /// </summary>
        /// <param name="p_配列">塩基 ID の並び</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static IEnumerable<byte[]> Get_kmer群(byte[] p_配列, int p_k長)
        {
            return Enumerable.Range(0, p_配列.Length - p_k長 + 1).Select(x => p_配列[x..(x + p_k長)]);
        }

        /// <summary>
        /// 乱数の塩基 ID の並び
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns></returns>
        private static byte[] Get_乱数列(Random p_乱数, int p_長さ)
        {
            return [.. Enumerable.Range(0, p_長さ).Select(_ => (byte)p_乱数.Next(1, 5))];
        }

        /// <summary>
        /// 塩基 ID の並びの逆相補
        /// </summary>
        /// <param name="p_配列">塩基 ID の並び</param>
        /// <returns></returns>
        private static byte[] Get_逆相補(byte[] p_配列)
        {
            return [.. p_配列.Reverse().Select(x => (byte)(5 - x))];
        }

        #endregion
    }
}
