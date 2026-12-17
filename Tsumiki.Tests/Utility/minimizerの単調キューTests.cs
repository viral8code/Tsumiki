using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// minimizer 集めを単調キューにしても、窓ごとに最小を探し直す素朴な集め方と同じ値と位置を渡すことの検証
    /// </summary>
    public class minimizerの単調キューTests
    {
        #region 定数

        /// <summary>
        /// 1 語に詰める文字数
        /// </summary>
        private const int C_語あたりの文字数 = 32;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ランダムな配列・同じ塩基が続く配列・短い周期の配列で、素朴な集め方と同じ
        /// </summary>
        /// <param name="p_種類">配列の種類 (0 ランダム、1 同じ塩基の連続、2 周期 3、3 周期 16)</param>
        /// <param name="p_窓の種数">窓の種数</param>
        [Theory]
        [InlineData(0, ReadMinimizerIndex.C_窓の種数)]
        [InlineData(0, ReadMinimizerIndex.C_短い問い合わせ用の窓の種数)]
        [InlineData(1, ReadMinimizerIndex.C_窓の種数)]
        [InlineData(2, ReadMinimizerIndex.C_窓の種数)]
        [InlineData(3, ReadMinimizerIndex.C_窓の種数)]
        [InlineData(0, 1)]
        public void V_素朴な集め方と同じ(int p_種類, int p_窓の種数)
        {
            var l_乱数 = new Random(100 + p_種類);
            var l_文字群 = Enumerable.Range(0, 3_000).Select(i => p_種類 switch
            {
                1 => 2,
                2 => i % 3,
                3 => (i % 16) & 3,
                _ => l_乱数.Next(4),
            }).ToArray();
            var l_語 = new ulong[(l_文字群.Length + C_語あたりの文字数 - 1) / C_語あたりの文字数];
            for (var l_文字群の番号 = 0; l_文字群の番号 < l_文字群.Length; l_文字群の番号++)
            {
                l_語[l_文字群の番号 / C_語あたりの文字数] |= (ulong)l_文字群[l_文字群の番号] << (62 - (2 * (l_文字群の番号 % C_語あたりの文字数)));
            }

            foreach (var (l_開始, l_長さ) in new[] { (0L, 3_000), (5L, 200), (17L, ReadMinimizerIndex.C_種長 + p_窓の種数 - 1), (40L, ReadMinimizerIndex.C_種長 + p_窓の種数 - 2), (100L, 151), (1_000L, 1_999) })
            {
                var l_期待 = Get_素朴な集め(l_文字群, l_開始, l_長さ, p_窓の種数);
                List<(uint A_値, long A_位置)> l_実際 = [];
                ReadMinimizerIndex.V_集める_minimizer(l_語, l_開始, l_長さ, p_窓の種数, (l_値, l_位置) => l_実際.Add((l_値, l_位置)));
                Assert.Equal(l_期待, l_実際);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 窓ごとに最小のハッシュ (同じなら左のもの) を探し直す素朴な集め方 (単調キューにする前の形)
        /// </summary>
        /// <param name="p_文字群">2 bit の文字の並び</param>
        /// <param name="p_開始">区間の開始位置</param>
        /// <param name="p_長さ">区間の長さ</param>
        /// <param name="p_窓の種数">窓の種数</param>
        /// <returns>渡す値と位置の並び</returns>
        private static List<(uint A_値, long A_位置)> Get_素朴な集め(int[] p_文字群, long p_開始, int p_長さ, int p_窓の種数)
        {
            var l_種長 = ReadMinimizerIndex.C_種長;
            var l_マスク = (1UL << (2 * l_種長)) - 1UL;
            var l_種数 = p_長さ - l_種長 + 1;
            List<(uint A_値, long A_位置)> l_結果 = [];
            if (l_種数 <= 0)
            {
                return l_結果;
            }

            var l_正準値 = new uint[l_種数];
            var l_ハッシュ = new ulong[l_種数];
            var l_順 = 0UL;
            var l_逆 = 0UL;
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_文字 = p_文字群[p_開始 + l_位置];
                l_順 = ((l_順 << 2) | (uint)l_文字) & l_マスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_文字) << (2 * (l_種長 - 1)));
                if (l_位置 >= l_種長 - 1)
                {
                    var l_値 = (uint)Math.Min(l_順, l_逆);
                    l_正準値[l_位置 - l_種長 + 1] = l_値;
                    l_ハッシュ[l_位置 - l_種長 + 1] = ReadMinimizerIndex.Get_ハッシュ(l_値);
                }
            }

            var l_前 = -1;
            for (var l_窓 = 0; l_窓 + p_窓の種数 <= l_種数; l_窓++)
            {
                var l_最小位置 = l_窓;
                for (var l_窓の種 = l_窓 + 1; l_窓の種 < l_窓 + p_窓の種数; l_窓の種++)
                {
                    if (l_ハッシュ[l_窓の種] < l_ハッシュ[l_最小位置])
                    {
                        l_最小位置 = l_窓の種;
                    }
                }

                if (l_最小位置 != l_前)
                {
                    l_結果.Add((l_正準値[l_最小位置], p_開始 + l_最小位置));
                    l_前 = l_最小位置;
                }
            }

            return l_結果;
        }

        #endregion
    }
}
