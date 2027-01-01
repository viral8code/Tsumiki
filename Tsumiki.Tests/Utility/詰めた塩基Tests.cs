using Tsumiki.Commons;
using Tsumiki.Utilities;
using Xunit;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 塩基を 2 bit に詰めた並びの読み書きの検証
    /// </summary>
    public class 詰めた塩基Tests
    {
        #region 定数

        /// <summary>
        /// リードに混ぜる、塩基ではない文字 (塩基の文字と 1 bit だけ違うものと、8 bit に収まらないものを含む)
        /// </summary>
        private const string C_塩基でない文字 = "NRYacgt@BDEFIUV\0\u0141\u4E00\uFFFF";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 文字から詰めた並びと印が、1 文字ずつ見た答えと同じことを確かめる
        /// </summary>
        /// <param name="p_品質下限"></param>
        /// <param name="p_Is品質なし"></param>
        [Theory]
        [InlineData(0, false)]
        [InlineData(34, false)]
        [InlineData(66, false)]
        [InlineData(34, true)]
        public void Has曖昧_詰める_1文字ずつ見た答えと同じ(int p_品質下限, bool p_Is品質なし)
        {
            var l_乱数 = new Random(p_品質下限 + 1);
            for (var l_回 = 0; l_回 < 2_000; l_回++)
            {
                var l_長さ = l_乱数.Next(210);
                var l_Is汚れ = l_乱数.Next(2) == 0;
                var l_配列 = new string([.. Enumerable.Range(0, l_長さ).Select(_ => l_Is汚れ && l_乱数.Next(30) == 0 ? C_塩基でない文字[l_乱数.Next(C_塩基でない文字.Length)] : Consts.塩基文字[l_乱数.Next(4)])]);
                var l_クオリティ = new string([.. Enumerable.Range(0, l_長さ).Select(_ => l_Is汚れ && l_乱数.Next(40) == 0 ? char.MaxValue : (char)(33 + (l_Is汚れ ? l_乱数.Next(42) : 41)))]);
                var l_語 = Get_汚した語(詰めた塩基.Get_語数(l_長さ), l_乱数);
                var l_曖昧 = Get_汚した語(l_語.Length, l_乱数);
                var l_Has曖昧 = 詰めた塩基.Has曖昧_詰める(l_配列, p_Is品質なし ? null : l_クオリティ, p_品質下限, l_語, l_曖昧);
                var l_期待 = Enumerable.Range(0, l_長さ).Select(x => p_Is品質なし || l_クオリティ[x] >= p_品質下限 ? Util.Get_塩基ID(l_配列[x]) : Consts.無効な塩基).ToArray();
                Assert.Equal(l_期待.Contains(Consts.無効な塩基), l_Has曖昧);
                Assert.Equal(l_期待, Enumerable.Range(0, l_長さ).Select(x => 詰めた塩基.Get_64個の印(l_曖昧, x) >> 63 != 0UL ? Consts.無効な塩基 : (byte)((詰めた塩基.Get_32塩基(l_語, x) >> 62) + 1UL)));
                Assert.Equal(ulong.MaxValue, 詰めた塩基.Get_64個の印(l_曖昧, l_長さ));

                var l_語2 = Get_汚した語(l_語.Length, l_乱数);
                var l_曖昧2 = Get_汚した語(l_語.Length, l_乱数);
                詰めた塩基.V_詰める(l_期待, l_語2, l_曖昧2);
                Assert.Equal(l_曖昧, l_曖昧2);
                Assert.Equal(l_期待.Select(static x => x == Consts.無効な塩基 ? (byte)1 : x), Enumerable.Range(0, l_長さ).Select(x => (byte)((詰めた塩基.Get_32塩基(l_語2, x) >> 62) + 1UL)));
                for (var l_位置 = 0; l_位置 <= l_長さ; l_位置++)
                {
                    Assert.Equal(Get_次(l_期待, l_位置, static x => x == Consts.無効な塩基), 詰めた塩基.Get_次の印(l_曖昧, l_位置, p_Is付いていない: false, l_長さ));
                    Assert.Equal(Get_次(l_期待, l_位置, static x => x != Consts.無効な塩基), 詰めた塩基.Get_次の印(l_曖昧, l_位置, p_Is付いていない: true, l_長さ));
                }
            }
        }

        /// <summary>
        /// 一部をバイト列に写して読み戻した並びと、その逆相補が、元の塩基と合うことを確かめる
        /// </summary>
        [Fact]
        public void V_写す_バイト列_読み戻しと逆相補が元と合う()
        {
            var l_乱数 = new Random(5);
            for (var l_回 = 0; l_回 < 3_000; l_回++)
            {
                var l_塩基列 = Enumerable.Range(0, 1 + l_乱数.Next(300)).Select(_ => (byte)(1 + l_乱数.Next(4))).ToArray();
                var l_語 = new ulong[詰めた塩基.Get_語数(l_塩基列.Length)];
                詰めた塩基.V_詰める(l_塩基列, l_語, new ulong[l_語.Length]);
                var l_開始 = l_乱数.Next(l_塩基列.Length);
                var l_長さ = 1 + l_乱数.Next(l_塩基列.Length - l_開始);
                var l_バイト列 = new byte[(l_長さ + 3) / 4];
                詰めた塩基.V_写す_バイト列(l_語, l_開始, l_長さ, l_バイト列);
                var l_読んだ語 = Get_汚した語(l_語.Length, l_乱数);
                詰めた塩基.V_読む_バイト列(l_バイト列, l_読んだ語);
                var l_逆相補 = Get_汚した語(l_語.Length, l_乱数);
                詰めた塩基.V_逆相補(l_読んだ語, l_長さ, l_逆相補);
                for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
                {
                    Assert.Equal(l_塩基列[l_開始 + l_位置] - 1UL, 詰めた塩基.Get_32塩基(l_読んだ語, l_位置) >> 62);
                    Assert.Equal(4UL - l_塩基列[l_開始 + l_長さ - 1 - l_位置], 詰めた塩基.Get_32塩基(l_逆相補, l_位置) >> 62);
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 前の中身が残っている書き込み先
        /// </summary>
        /// <param name="p_語数"></param>
        /// <param name="p_乱数"></param>
        /// <returns></returns>
        private static ulong[] Get_汚した語(int p_語数, Random p_乱数)
        {
            return [.. Enumerable.Range(0, p_語数).Select(_ => (ulong)p_乱数.NextInt64())];
        }

        /// <summary>
        /// 条件に合う次の塩基の位置
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_位置">探し始める位置</param>
        /// <param name="p_条件"></param>
        /// <returns>無ければ塩基列の長さ</returns>
        private static int Get_次(byte[] p_塩基列, int p_位置, Func<byte, bool> p_条件)
        {
            while (p_位置 < p_塩基列.Length && !p_条件(p_塩基列[p_位置]))
            {
                p_位置++;
            }

            return p_位置;
        }

        #endregion
    }
}
