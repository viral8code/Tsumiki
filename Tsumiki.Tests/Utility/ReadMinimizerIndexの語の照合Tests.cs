using Tsumiki.Commons;
using Tsumiki.Utilities;
using Xunit;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// minimizer 索引の、語ごとの照合と 1 回で振り分ける組み立てを、リードを 1 本ずつ愚直に探した結果と比べて検証する
    /// </summary>
    public sealed class ReadMinimizerIndexの語の照合Tests
    {
        #region 定数

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 20270103;

        /// <summary>
        /// 前後から取り出す長さ
        /// </summary>
        private const int C_前後の長さ = 7;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 出てくる箇所の向きごとの数・次に続く塩基の数・前後の塩基が、愚直に探した結果と同じになる<br/>
        /// (語の境目のどこから始まる照合も、スタックに置ける語数を超える長い問い合わせも、N で切れるリードも、どこかで必ず通る)
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        /// <param name="p_リード長">リードの長さの上限</param>
        /// <param name="p_リード数">リードの数</param>
        [Theory]
        [InlineData(27, 150, 600)]
        [InlineData(17, 150, 600)]
        [InlineData(27, 1400, 120)]
        public void V_構築_どの長さで引いても愚直に探した結果と同じ(int p_窓の種数, int p_リード長, int p_リード数)
        {
            var l_乱数 = new Random(C_乱数の種 + p_窓の種数 + p_リード長);
            var l_反復 = Get_乱数の配列(l_乱数, 130);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 12).Select(x => Get_乱数の配列(l_乱数, 200) + (x % 3 == 0 ? l_反復 : x % 3 == 1 ? Util.V_逆相補(l_反復) : string.Empty)));
            List<string> l_リード群 = [];
            for (var l_回 = 0; l_回 < p_リード数; l_回++)
            {
                var l_長さ = l_乱数.Next(10, p_リード長 + 1);
                var l_元の並び = l_ゲノム.Substring(l_乱数.Next(l_ゲノム.Length - l_長さ + 1), l_長さ);
                var l_リード = (l_乱数.Next(2) == 0 ? l_元の並び : Util.V_逆相補(l_元の並び)).ToCharArray();
                if (l_乱数.Next(4) == 0)
                {
                    l_リード[l_乱数.Next(l_長さ)] = l_乱数.Next(2) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                }

                l_リード群.Add(new string(l_リード));
            }

            string[] l_区間群 = [.. l_リード群.SelectMany(static x => x.Split('N')).Where(static x => x.Length > 0)];
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);
            Assert.Equal(l_区間群.Sum(static x => (long)x.Length), l_索引.A_塩基数);
            for (var l_回 = 0; l_回 < 1500; l_回++)
            {
                var l_元 = l_回 % 4 == 0 ? l_ゲノム : l_区間群[l_乱数.Next(l_区間群.Length)];
                if (l_元.Length < l_索引.A_最短の問い合わせ長)
                {
                    continue;
                }

                var l_長さ = l_乱数.Next(l_索引.A_最短の問い合わせ長, Math.Min(l_元.Length, p_リード長) + 1);
                var l_問い = l_元.Substring(l_乱数.Next(l_元.Length - l_長さ + 1), l_長さ);
                l_問い = l_乱数.Next(2) == 0 ? l_問い : Util.V_逆相補(l_問い);
                var l_順の場所群 = Get_場所群(l_区間群, l_問い);
                var l_逆の場所群 = Get_場所群(l_区間群, Util.V_逆相補(l_問い));
                Assert.Equal((l_順の場所群.Count, l_逆の場所群.Count), l_索引.Get_向きごとの出現数(l_問い));
                Assert.Equal(Math.Min(2, l_順の場所群.Count + l_逆の場所群.Count), l_索引.Get_出現数(l_問い, 2));
                List<(string A_前, string A_続き)> l_期待 = [.. l_順の場所群.Select(x => Get_前後(x.A_区間, x.A_開始, l_長さ)), .. l_逆の場所群.Select(x => Get_前後(Util.V_逆相補(x.A_区間), x.A_区間.Length - x.A_開始 - l_長さ, l_長さ))];
                Assert.Equal(l_期待.Order(), l_索引.Get_前後群(l_問い, C_前後の長さ, int.MaxValue).Order());
                Assert.Equal(Consts.塩基文字.Select(x => l_期待.Count(y => y.A_続き.StartsWith(x))), l_索引.Get_続く塩基の数(l_問い));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の塩基配列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)])]);
        }

        /// <summary>
        /// 問いが出てくる場所を、区間を 1 つずつ探して集める
        /// </summary>
        /// <param name="p_区間群">N で切ったリード</param>
        /// <param name="p_問い">探す配列</param>
        /// <returns>区間と、その中の開始位置</returns>
        private static List<(string A_区間, int A_開始)> Get_場所群(string[] p_区間群, string p_問い)
        {
            List<(string A_区間, int A_開始)> l_場所群 = [];
            foreach (var l_区間 in p_区間群)
            {
                for (var l_開始 = l_区間.IndexOf(p_問い, StringComparison.Ordinal); l_開始 >= 0; l_開始 = l_区間.IndexOf(p_問い, l_開始 + 1, StringComparison.Ordinal))
                {
                    l_場所群.Add((l_区間, l_開始));
                }
            }

            return l_場所群;
        }

        /// <summary>
        /// 区間の中の範囲の、前後の塩基
        /// </summary>
        /// <param name="p_区間">区間</param>
        /// <param name="p_開始">範囲の開始</param>
        /// <param name="p_長さ">範囲の長さ</param>
        /// <returns>直前と直後の塩基</returns>
        private static (string A_前, string A_続き) Get_前後(string p_区間, int p_開始, int p_長さ)
        {
            var l_終わり = p_開始 + p_長さ;
            return (p_区間[Math.Max(0, p_開始 - C_前後の長さ)..p_開始], p_区間[l_終わり..Math.Min(p_区間.Length, l_終わり + C_前後の長さ)]);
        }

        #endregion
    }
}
