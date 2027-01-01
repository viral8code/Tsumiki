using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 信頼できる k-mer の表が、足し引きのあとも、辞書と同じ中身を同じ順に持つことの検証
    /// </summary>
    public class 信頼kmer表Tests
    {
        #region 定数

        /// <summary>
        /// 足し引きする回数
        /// </summary>
        private const int C_足し引きの回数 = 20_000;

        /// <summary>
        /// 並列に作る表の件数
        /// </summary>
        private const int C_並列に作る件数 = 50_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 足し引きを重ねても、件の有無、値、並び順が辞書と同じになる (外した件の場所を、あとから足した件が使う順も同じ)
        /// </summary>
        /// <param name="p_語数">鍵の語数</param>
        /// <param name="p_見込み">初めに見込む件数</param>
        [Theory]
        [InlineData(1, 0)]
        [InlineData(1, 5_000)]
        [InlineData(2, 0)]
        [InlineData(3, 100)]
        [InlineData(4, 0)]
        [InlineData(5, 0)]
        [InlineData(9, 0)]
        public void V_足し引きのあとも辞書と同じ(int p_語数, int p_見込み)
        {
            var l_乱数 = new Random(p_語数 + p_見込み);
            var l_表 = new 信頼kmer表(p_語数, p_見込み);
            Dictionary<string, ulong> l_辞書 = [];
            for (var l_回 = 0; l_回 < C_足し引きの回数; l_回++)
            {
                var l_鍵 = Get_鍵(p_語数, (ulong)l_乱数.Next(3_000));
                if (l_乱数.Next(5) < 3)
                {
                    Assert.Equal(l_辞書.TryAdd(Get_文字列(l_鍵), (ulong)l_回), l_表.Is成功_追加(l_鍵, (ulong)l_回));
                }
                else
                {
                    Assert.Equal(l_辞書.Remove(Get_文字列(l_鍵)), l_表.Is成功_除去(l_鍵));
                }
            }

            V_確かめる(l_表, l_辞書);
            var l_鍵群 = Enumerable.Range(0, 3_100).SelectMany(x => Get_鍵(p_語数, (ulong)x)).ToArray();
            var l_番号群 = new int[3_100];
            l_表.V_引く_まとめて(l_鍵群, l_番号群);
            Assert.Equal(Enumerable.Range(0, 3_100).Select(x => l_表.Get_番号(Get_鍵(p_語数, (ulong)x))), l_番号群);
        }

        /// <summary>
        /// 塊から並列に作った表が、塊の順に 1 件ずつ足した辞書と同じになる
        /// </summary>
        /// <param name="p_語数">鍵の語数</param>
        /// <param name="p_スレッド数">使うスレッド数</param>
        [Theory]
        [InlineData(1, 1)]
        [InlineData(1, 4)]
        [InlineData(3, 4)]
        [InlineData(5, 4)]
        public void V_塊から作っても1件ずつ足したのと同じ(int p_語数, int p_スレッド数)
        {
            var l_乱数 = new Random(p_語数);
            Dictionary<string, ulong> l_辞書 = [];
            List<(ulong[]? A_塊, int A_語数)> l_塊群 = [];
            foreach (var l_束 in Enumerable.Range(0, C_並列に作る件数).OrderBy(_ => l_乱数.Next()).Chunk(7_001).ToList())
            {
                var l_塊 = new ulong[(l_束.Length + 10) * (p_語数 + 1)];
                for (var l_番目 = 0; l_番目 < l_束.Length; l_番目++)
                {
                    var l_鍵 = Get_鍵(p_語数, (ulong)l_束[l_番目]);
                    l_鍵.CopyTo(l_塊, l_番目 * (p_語数 + 1));
                    l_塊[(l_番目 * (p_語数 + 1)) + p_語数] = (ulong)l_束[l_番目] + 2UL;
                    l_辞書.Add(Get_文字列(l_鍵), (ulong)l_束[l_番目] + 2UL);
                }

                l_塊群.Add((l_塊, l_束.Length * (p_語数 + 1)));
            }

            V_確かめる(信頼kmer表.Get_作成(p_語数, l_塊群, uint.MaxValue, p_スレッド数), l_辞書);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 番号の順に並べた件が、辞書を列挙した順と同じで、鍵から引いた番号もその件を指すことを確かめる
        /// </summary>
        /// <param name="p_表">確かめる表</param>
        /// <param name="p_辞書">同じ足し引きをした辞書</param>
        private static void V_確かめる(信頼kmer表 p_表, Dictionary<string, ulong> p_辞書)
        {
            var l_番号群 = Enumerable.Range(0, p_表.A_番号の上限).Where(p_表.Is使用中).ToList();
            Assert.Equal(p_辞書.Count, p_表.Count);
            Assert.Equal(p_辞書.Select(x => (x.Key, x.Value)), l_番号群.Select(x => (Get_文字列(p_表.Get_鍵(x).ToArray()), p_表.Get_値の参照(x))));
            Assert.Equal(l_番号群, l_番号群.Select(x => p_表.Get_番号(p_表.Get_鍵(x))));
        }

        /// <summary>
        /// 元の数から、語ごとに違う鍵を作る
        /// </summary>
        /// <param name="p_語数">鍵の語数</param>
        /// <param name="p_元">元の数</param>
        /// <returns></returns>
        private static ulong[] Get_鍵(int p_語数, ulong p_元)
        {
            return [.. Enumerable.Range(0, p_語数).Select(x => x == 0 ? p_元 : (p_元 / 7UL) * (0x9E37_79B9UL + (ulong)x))];
        }

        /// <summary>
        /// 鍵を文字列にする
        /// </summary>
        /// <param name="p_鍵">鍵の語の並び</param>
        /// <returns></returns>
        private static string Get_文字列(ulong[] p_鍵)
        {
            return string.Join(',', p_鍵);
        }

        #endregion
    }
}
