using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// キーを持たない unitig の k-mer の表が、今の登録の決まりで作った辞書と同じ答えを返すことの検証
    /// </summary>
    public class Unitigkmer表Tests
    {
        #region 定数

        /// <summary>
        /// 曖昧な k-mer の番兵 (ContigMaker と同じ値)
        /// </summary>
        private const int C_番兵 = int.MinValue;

        /// <summary>
        /// 曖昧な塩基の文字
        /// </summary>
        private const char C_曖昧な塩基 = 'N';

        /// <summary>
        /// 回文のk長
        /// </summary>
        private const int C_回文のk長 = 32;

        /// <summary>
        /// 曖昧な塩基のk長
        /// </summary>
        private const int C_曖昧な塩基のk長 = 45;

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 21;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じ unitig の中の繰り返しと、unitig をまたぐ同じ k-mer を含む乱数の unitig 群で、件数・曖昧の数・すべてのキーと無いキーの答え・走査した中身が辞書と同じ
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(45)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(99)]
        [InlineData(263)]
        public void V_今の辞書と同じ答えを返す(int p_k長)
        {
            var l_配列群 = Get_unitig配列群(p_k長, p_k長);
            var (l_辞書, l_期待の曖昧数) = Get_今の辞書(l_配列群, p_k長);
            var l_表 = new Unitigkmer表(l_配列群, p_k長, C_番兵);

            Assert.Equal(l_期待の曖昧数, l_表.V_登録_全unitig(4));
            Assert.True(l_期待の曖昧数 > 0, "曖昧な k-mer が無く、曖昧の道を確かめられない");
            Assert.Equal(l_辞書.Count, l_表.Count);
            foreach (var (l_キー, l_値) in l_辞書)
            {
                Assert.True(l_表.TryGetValue(l_キー, out var l_表の値));
                Assert.Equal(l_値, l_表の値);
            }

            var l_乱数 = new Random(p_k長 + 1);
            for (var l_インデックス = 0; l_インデックス < 2_000; l_インデックス++)
            {
                var l_キー = new KmerKey(Get_乱数配列(p_k長, l_乱数).AsSpan());
                Assert.Equal(l_辞書.TryGetValue(l_キー, out var l_値), l_表.TryGetValue(l_キー, out var l_表の値));
                Assert.Equal(l_値, l_表の値);
            }

            Assert.False(l_表.TryGetValue(new KmerKey(Get_乱数配列(p_k長 + 1, l_乱数).AsSpan()), out _));
            Assert.Equal(l_辞書.OrderBy(static x => x.Value).ThenBy(static x => x.Key.GetHashCode()).Select(static x => (x.Key, x.Value)), l_表.OrderBy(static x => x.Value).ThenBy(static x => x.Key.GetHashCode()).Select(static x => (x.Key, x.Value)));
        }

        /// <summary>
        /// まとめて進む数が、1 つずつ引いて同じ unitig の次の位置が返り続ける数と同じになる (unitig の端、曖昧な k-mer、繰り返し、違う塩基で止まる)
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(33)]
        [InlineData(65)]
        [InlineData(99)]
        public void V_まとめて進む数は1つずつ引いた数と同じ(int p_k長)
        {
            var l_配列群 = Get_unitig配列群(p_k長, p_k長);
            var l_表 = new Unitigkmer表(l_配列群, p_k長, C_番兵);
            _ = l_表.V_登録_全unitig(4);
            var l_乱数 = new Random(p_k長 + 2);
            var l_途中で止まった数 = 0;
            for (var l_回 = 0; l_回 < 600; l_回++)
            {
                var l_リード = (l_配列群[l_乱数.Next(2, l_配列群.Count)] + l_配列群[l_乱数.Next(2, l_配列群.Count)]).ToCharArray();
                if (l_回 % 2 == 0)
                {
                    l_リード[l_乱数.Next(l_リード.Length)] = Consts.塩基文字[l_乱数.Next(4)];
                }

                for (var l_位置 = l_乱数.Next(7); l_位置 + p_k長 <= l_リード.Length; l_位置 += 11)
                {
                    if (!l_表.TryGetValue(new KmerKey(l_リード.AsSpan(l_位置, p_k長)), out var l_値) || l_値.A_unitigID == C_番兵)
                    {
                        continue;
                    }

                    var l_期待 = 0;
                    while (l_位置 + l_期待 + 1 + p_k長 <= l_リード.Length && l_表.TryGetValue(new KmerKey(l_リード.AsSpan(l_位置 + l_期待 + 1, p_k長)), out var l_次) && l_次 == (l_値.A_unitigID, l_値.A_開始位置 + l_期待 + 1))
                    {
                        l_期待++;
                    }

                    Assert.Equal(l_期待, l_表.Get_続く数(l_値.A_unitigID, l_値.A_開始位置, l_リード.AsSpan(l_位置 + p_k長)));
                    l_途中で止まった数 += l_位置 + l_期待 + p_k長 < l_リード.Length ? 1 : 0;
                }
            }

            Assert.True(l_途中で止まった数 > 100);
        }

        /// <summary>
        /// 逆相補が自分と同じ k-mer (偶数の k の回文) も、辞書と同じ答えを返す
        /// </summary>
        [Fact]
        public void V_回文のkmerも辞書と同じ()
        {
            var l_半分 = Get_乱数配列(16, new Random(7));
            var l_回文 = l_半分 + Util.V_逆相補(l_半分);
            var l_乱数 = new Random(8);
            List<string> l_配列群 = [string.Empty, string.Empty];
            foreach (var l_配列 in new[] { Get_乱数配列(40, l_乱数) + l_回文 + Get_乱数配列(40, l_乱数), Get_乱数配列(70, l_乱数) })
            {
                l_配列群.Add(l_配列);
                l_配列群.Add(Util.V_逆相補(l_配列));
            }

            var (l_辞書, l_期待の曖昧数) = Get_今の辞書(l_配列群, C_回文のk長);
            var l_表 = new Unitigkmer表(l_配列群, C_回文のk長, C_番兵);

            Assert.Equal(l_期待の曖昧数, l_表.V_登録_全unitig(1));
            Assert.Equal(l_辞書.Count, l_表.Count);
            var l_回文キー = new KmerKey(l_回文.AsSpan());
            Assert.True(l_表.TryGetValue(l_回文キー, out var l_表の値));
            Assert.Equal(l_辞書[l_回文キー], l_表の値);
        }

        /// <summary>
        /// A・C・G・T 以外の文字を含む unitig でも、順鎖の k-mer は KmerKey と同じ詰め方で照合して見つかる
        /// </summary>
        [Fact]
        public void V_曖昧な塩基を含むunitigの順鎖も引ける()
        {
            var l_乱数 = new Random(9);
            var l_配列 = Get_乱数配列(60, l_乱数) + C_曖昧な塩基 + Get_乱数配列(60, l_乱数);
            List<string> l_配列群 = [string.Empty, string.Empty, l_配列, Get_曖昧を残した逆相補(l_配列)];
            var l_表 = new Unitigkmer表(l_配列群, C_曖昧な塩基のk長, C_番兵);
            _ = l_表.V_登録_全unitig(1);

            for (var l_位置 = 0; l_位置 + C_曖昧な塩基のk長 <= l_配列.Length; l_位置++)
            {
                Assert.True(l_表.TryGetValue(new KmerKey(l_配列.AsSpan(l_位置, C_曖昧な塩基のk長)), out var l_値), $"{l_位置} の k-mer が見つからない");
                Assert.Equal((1, l_位置), l_値);
            }
        }

        /// <summary>
        /// 放したあとは何も引けず、件数は 0
        /// </summary>
        [Fact]
        public void V_放したあとは何も引けない()
        {
            var l_配列群 = Get_unitig配列群(C_k長, 3);
            var l_表 = new Unitigkmer表(l_配列群, C_k長, C_番兵);
            _ = l_表.V_登録_全unitig(1);
            var l_キー = new KmerKey(l_配列群[2].AsSpan(0, C_k長));
            Assert.True(l_表.TryGetValue(l_キー, out _));

            l_表.V_解放();

            Assert.False(l_表.TryGetValue(l_キー, out _));
            Assert.Empty(l_表);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の unitig 群 (先頭の 2 つは空、番号 n の順鎖が 2n、逆鎖が 2n + 1)。k より短いもの、同じ unitig の中の繰り返し、ほかの unitig の一部の写しを含む
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>unitig の配列群</returns>
        private static List<string> Get_unitig配列群(int p_k長, int p_種)
        {
            var l_乱数 = new Random(p_種);
            List<string> l_順鎖群 = [];
            for (var l_インデックス = 0; l_インデックス < 24; l_インデックス++)
            {
                l_順鎖群.Add(Get_乱数配列(l_乱数.Next(p_k長 - 5, (3 * p_k長) + 40), l_乱数));
            }

            var l_繰り返し = Get_乱数配列(p_k長 + 7, l_乱数);
            l_順鎖群.Add(Get_乱数配列(20, l_乱数) + l_繰り返し + Get_乱数配列(15, l_乱数) + l_繰り返し + Get_乱数配列(20, l_乱数));
            for (var l_インデックス = 0; l_インデックス < 6; l_インデックス++)
            {
                var l_元 = l_順鎖群[l_乱数.Next(l_順鎖群.Count)];
                if (l_元.Length < p_k長 + 5)
                {
                    continue;
                }

                var l_写し = l_元.Substring(l_乱数.Next(l_元.Length - p_k長 - 4), p_k長 + 4);
                l_順鎖群.Add(Get_乱数配列(30, l_乱数) + (l_インデックス % 2 == 0 ? l_写し : Util.V_逆相補(l_写し)) + Get_乱数配列(30, l_乱数));
            }

            List<string> l_配列群 = [string.Empty, string.Empty];
            foreach (var l_配列 in l_順鎖群)
            {
                l_配列群.Add(l_配列);
                l_配列群.Add(Util.V_逆相補(l_配列));
            }

            return l_配列群;
        }

        /// <summary>
        /// 今の ContigMaker の決まりで辞書を作る (番号の順に、位置ごとに順鎖、順鎖の逆相補。違う番号で既にあれば番兵にする)
        /// </summary>
        /// <param name="p_配列群">unitig の配列群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>辞書と、番兵にした回数</returns>
        private static (Dictionary<KmerKey, (int, int)> A_辞書, int A_曖昧数) Get_今の辞書(List<string> p_配列群, int p_k長)
        {
            Dictionary<KmerKey, (int, int)> l_辞書 = [];
            var l_曖昧数 = 0;
            for (var l_ID = 1; (2 * l_ID) < p_配列群.Count; l_ID++)
            {
                var l_配列 = p_配列群[2 * l_ID];
                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    var l_順鎖 = new KmerKey(l_配列.AsSpan(l_位置, p_k長));
                    l_曖昧数 += V_登録(l_辞書, l_順鎖, l_ID, l_位置);
                    l_曖昧数 += V_登録(l_辞書, l_順鎖.Get_逆相補(), -l_ID, l_配列.Length - p_k長 - l_位置);
                }
            }

            return (l_辞書, l_曖昧数);
        }

        /// <summary>
        /// 今の ContigMaker と同じ決まりで 1 件登録する
        /// </summary>
        /// <param name="p_辞書">辞書</param>
        /// <param name="p_キー">k-mer</param>
        /// <param name="p_ID">符号付きの unitig 番号</param>
        /// <param name="p_位置">開始位置</param>
        /// <returns>番兵にしたら 1</returns>
        private static int V_登録(Dictionary<KmerKey, (int, int)> p_辞書, KmerKey p_キー, int p_ID, int p_位置)
        {
            if (p_辞書.TryGetValue(p_キー, out var l_既存))
            {
                if (l_既存.Item1 == C_番兵 || l_既存.Item1 == p_ID)
                {
                    return 0;
                }

                p_辞書[p_キー] = (C_番兵, 0);
                return 1;
            }

            p_辞書[p_キー] = (p_ID, p_位置);
            return 0;
        }

        /// <summary>
        /// 逆相補 (A・C・G・T 以外の文字はそのまま残す。Util.V_逆相補 は例外にする)
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <returns>逆相補</returns>
        private static string Get_曖昧を残した逆相補(string p_配列)
        {
            return string.Concat(p_配列.Reverse().Select(static x => x == C_曖昧な塩基 ? x : Util.V_逆相補(x.ToString())[0]));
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
