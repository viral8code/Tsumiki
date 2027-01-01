using Tsumiki.Cores.Mapping;
using Tsumiki.Cores.Polishing;

namespace Tsumiki.Tests.Core.Polishing
{
    /// <summary>
    /// 区間の両端だけに書いた票が、1 塩基ずつ数えた票と同じになることの検証
    /// </summary>
    public class 塩基の得票Tests
    {
        #region 定数

        /// <summary>
        /// 載せるリードの数
        /// </summary>
        private const int C_リード数 = 2_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// N を挟む配列に、区間と違う塩基を並列に足しても、1 塩基ずつ数えた票と同じ
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        [Theory]
        [InlineData(1)]
        [InlineData(2)]
        [InlineData(3)]
        public void Get_まとめた票_1塩基ずつ数えた票と同じ(int p_種)
        {
            var l_乱数 = new Random(p_種);
            List<char[]> l_配列群 = [.. new[] { 1_000, 1, 70, 0 }.Select(x => Enumerable.Range(0, x).Select(_ => l_乱数.Next(30) == 0 ? 'N' : "ACGT"[l_乱数.Next(4)]).ToArray())];
            var l_期待 = l_配列群.Select(static x => new int[x.Length * 塩基の得票.C_塩基の種類]).ToArray();
            List<(int A_配列番号, int A_開始, int A_終了, byte A_塩基)> l_足す群 = [];
            for (var l_回 = 0; l_回 < C_リード数; l_回++)
            {
                var l_配列番号 = l_乱数.Next(3);
                var l_配列 = l_配列群[l_配列番号];
                var l_開始 = l_乱数.Next(l_配列.Length);
                var l_終了 = l_開始;
                for (var l_長さ = l_乱数.Next(1, 80); l_終了 < l_配列.Length && l_終了 < l_開始 + l_長さ && l_配列[l_終了] != 'N'; l_終了++)
                {
                    l_期待[l_配列番号][(l_終了 * 塩基の得票.C_塩基の種類) + 塩基の詰め替え.Get_値(l_配列[l_終了])]++;
                }

                var l_塩基 = (byte)((塩基の詰め替え.Get_値(l_配列[l_開始]) + l_乱数.Next(1, 塩基の得票.C_塩基の種類)) % 塩基の得票.C_塩基の種類);
                l_期待[l_配列番号][(l_開始 * 塩基の得票.C_塩基の種類) + l_塩基]++;
                l_足す群.Add((l_配列番号, l_開始, l_終了, l_塩基));
            }

            var l_得票 = new 塩基の得票(l_配列群);
            _ = Parallel.ForEach(l_足す群, x =>
            {
                if (x.A_終了 > x.A_開始)
                {
                    l_得票.V_足す_区間(x.A_配列番号, x.A_開始, x.A_終了);
                }

                l_得票.V_足す_塩基(x.A_配列番号, x.A_開始, x.A_塩基);
            });
            Assert.Equal(l_期待, l_得票.Get_まとめた票());
        }

        #endregion
    }
}
