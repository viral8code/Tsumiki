using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 端どうしの短い完全な重なりを畳んで繋ぐ処理 (EndOverlapJoiner) の検証
    /// </summary>
    public class EndOverlapJoinerTests
    {
        #region 定数

        /// <summary>
        /// 模擬ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 6000;

        /// <summary>
        /// x の始まり (ゲノムでの位置)
        /// </summary>
        private const int C_x開始 = 3000;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 2211;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードを切り出す刻み
        /// </summary>
        private const int C_刻み = 5;

        /// <summary>
        /// 既定の重なりの長さ
        /// </summary>
        private const int C_重なり = 18;

        /// <summary>
        /// 重なりを越えて別へ続くリードの、u の端より手前の長さ
        /// </summary>
        private const int C_別へ続くリードの手前 = 100;

        /// <summary>
        /// 重なりを越えて別へ続くリードの、u の端より先の別の配列の長さ
        /// </summary>
        private const int C_別の続きの長さ = 40;

        /// <summary>
        /// 先頭だけ x と同じ別の配列 y の長さ
        /// </summary>
        private const int C_y長 = 1000;

        #endregion

        #region テスト

        /// <summary>
        /// 重なりの長さごとに繋ぐかを見る: リードは重なりを越えず (左のリードは u の中、右のリードは x の中だけ)、
        /// 12〜100 bp の重なりなら畳んで 1 本にし (ゲノムそのもの)、11 bp 以下は候補にせず、101 bp 以上は確かめずに繋がない
        /// </summary>
        /// <param name="p_重なり">u の末尾と x の先頭の重なりの長さ</param>
        /// <param name="p_期待する候補数">互いにただ 1 つの組の数</param>
        /// <param name="p_期待する繋いだ数">繋いだ辺の数</param>
        /// <param name="p_期待する長くて調べない数">確かめなかった組の数</param>
        [Theory]
        [InlineData(18, 1, 1, 0)]
        [InlineData(12, 1, 1, 0)]
        [InlineData(100, 1, 1, 0)]
        [InlineData(11, 0, 0, 0)]
        [InlineData(101, 1, 0, 1)]
        public void 重なりの長さ_12から100bpなら畳んで繋ぐ(int p_重なり, int p_期待する候補数, int p_期待する繋いだ数, int p_期待する長くて調べない数)
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("u", l_G[..(C_x開始 + p_重なり)]), ("x", l_G[C_x開始..]) };
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, C_x開始 + p_重なり));

            var l_結果 = EndOverlapJoiner.Get_繋いだ配列群(l_配列群, l_索引, out var l_候補数, out var l_長くて調べない数, out var l_続くリードで除いた数, out var l_繋いだ数);

            Assert.Equal(p_期待する候補数, l_候補数);
            Assert.Equal(p_期待する繋いだ数, l_繋いだ数);
            Assert.Equal(p_期待する長くて調べない数, l_長くて調べない数);
            Assert.Equal(0, l_続くリードで除いた数);
            Assert.Equal(p_期待する繋いだ数 == 1 ? [l_G] : l_配列群.Select(static x => x.A_配列).ToArray(), l_結果.Select(static x => x.A_配列).ToArray());
        }

        /// <summary>
        /// 向き: x を逆相補で渡しても、畳んで 1 本にし、ゲノムかその逆相補と一致する
        /// </summary>
        [Fact]
        public void 向き_xを逆相補で渡しても畳んで繋ぐ()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("u", l_G[..(C_x開始 + C_重なり)]), ("x", Util.V_逆相補_曖昧塩基あり(l_G[C_x開始..])) };
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, C_x開始 + C_重なり));

            var l_結果 = EndOverlapJoiner.Get_繋いだ配列群(l_配列群, l_索引, out _, out _, out _, out var l_繋いだ数);

            Assert.Equal(1, l_繋いだ数);
            var l_配列 = Assert.Single(l_結果).A_配列;
            Assert.True(l_配列 == l_G || l_配列 == Util.V_逆相補_曖昧塩基あり(l_G));
        }

        /// <summary>
        /// 続くリード: 重なりを越えて別の配列へ続くリードが 1 本でもあれば繋がない (u の端から右へ続く場面と、x の端から左へ続く場面)。
        /// 重なりを越えて x のとおりに続くリードなら繋ぐ
        /// </summary>
        /// <param name="p_場面">0 = u の端から右へ別の配列が続く、1 = x の端から左へ別の配列が続く、2 = u の端から x のとおりに続く</param>
        /// <param name="p_期待する繋いだ数">繋いだ辺の数</param>
        [Theory]
        [InlineData(0, 0)]
        [InlineData(1, 0)]
        [InlineData(2, 1)]
        public void 続くリード_重なりを越えて別へ続くリードがあれば繋がない(int p_場面, int p_期待する繋いだ数)
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_u末尾 = C_x開始 + C_重なり;
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("u", l_G[..l_u末尾]), ("x", l_G[C_x開始..]) };
            var l_別 = V_生成(C_別の続きの長さ, C_種 + 1);
            var l_足すリード = p_場面 switch
            {
                0 => l_G[(l_u末尾 - C_別へ続くリードの手前)..l_u末尾] + l_別,
                1 => l_別 + l_G.Substring(C_x開始, C_別へ続くリードの手前),
                _ => l_G.Substring(l_u末尾 - C_別へ続くリードの手前, C_別へ続くリードの手前 + C_別の続きの長さ),
            };
            var l_索引 = ReadMinimizerIndex.V_構築(() => [.. V_越えないリード群(l_G, C_x開始, l_u末尾), l_足すリード]);

            var l_結果 = EndOverlapJoiner.Get_繋いだ配列群(l_配列群, l_索引, out var l_候補数, out _, out var l_続くリードで除いた数, out var l_繋いだ数);

            Assert.Equal(1, l_候補数);
            Assert.Equal(p_期待する繋いだ数, l_繋いだ数);
            Assert.Equal(1 - p_期待する繋いだ数, l_続くリードで除いた数);
            Assert.Equal(2 - p_期待する繋いだ数, l_結果.Count);
        }

        /// <summary>
        /// 相手がただ 1 つでない: x と先頭の重なりが同じ別の配列 y があると、u の相手が 2 つになり、候補にせず繋がない
        /// </summary>
        [Fact]
        public void 相手がただ1つでない_同じ先頭の別の配列があれば繋がない()
        {
            var l_G = V_生成(C_ゲノム長, C_種);
            var l_重なりの配列 = l_G.Substring(C_x開始, C_重なり);
            var l_y = l_重なりの配列 + V_生成(C_y長 - C_重なり, C_種 + 2);
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("u", l_G[..(C_x開始 + C_重なり)]), ("x", l_G[C_x開始..]), ("y", l_y) };
            var l_索引 = ReadMinimizerIndex.V_構築(() => V_越えないリード群(l_G, C_x開始, C_x開始 + C_重なり));

            var l_結果 = EndOverlapJoiner.Get_繋いだ配列群(l_配列群, l_索引, out var l_候補数, out _, out _, out var l_繋いだ数);

            Assert.Equal(0, l_候補数);
            Assert.Equal(0, l_繋いだ数);
            Assert.Equal(3, l_結果.Count);
        }

        #endregion

        #region 補助

        /// <summary>
        /// A・C・G・T の乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)])]);
        }

        /// <summary>
        /// 重なりを越えないリードを刻みごとに切り出す: 左のリードは u の終わりまで、右のリードは x の始まりから。奇数番目は逆相補で入れる
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_x開始">x の始まり</param>
        /// <param name="p_u終わり">u の終わり (重なりの終わり)</param>
        /// <returns>リード</returns>
        private static List<string> V_越えないリード群(string p_ゲノム, int p_x開始, int p_u終わり)
        {
            var l_リード群 = new List<string>();
            for (var l_ゲノムの位置 = 0; l_ゲノムの位置 + C_リード長 <= p_ゲノム.Length; l_ゲノムの位置 += C_刻み)
            {
                if (l_ゲノムの位置 + C_リード長 <= p_u終わり || l_ゲノムの位置 >= p_x開始)
                {
                    var l_リード = p_ゲノム.Substring(l_ゲノムの位置, C_リード長);
                    l_リード群.Add(l_リード群.Count % 2 == 0 ? l_リード : Util.V_逆相補_曖昧塩基あり(l_リード));
                }
            }

            return l_リード群;
        }

        #endregion
    }
}
