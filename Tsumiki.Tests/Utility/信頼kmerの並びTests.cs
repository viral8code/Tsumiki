using Tsumiki.Commons;
using Tsumiki.Utilities;
using Xunit;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 信頼できる k-mer を繋いだ並びの検証
    /// </summary>
    public class 信頼kmerの並びTests
    {
        #region 公開メソッド

        /// <summary>
        /// 並びで調べた窓ごとの答えが、k-mer の集合を 1 つずつ引いた答えと同じことを確かめる (反復・枝分かれ・欠けた k-mer・誤り・N・両鎖を含む)
        /// </summary>
        /// <param name="p_k長"></param>
        /// <param name="p_スレッド数"></param>
        [Theory]
        [InlineData(9, 1)]
        [InlineData(15, 2)]
        [InlineData(21, 4)]
        [InlineData(31, 1)]
        [InlineData(32, 4)]
        [InlineData(33, 4)]
        [InlineData(63, 1)]
        [InlineData(63, 4)]
        [InlineData(64, 4)]
        public void Get_続きの最後_集合を引いた答えと同じ(int p_k長, int p_スレッド数)
        {
            var l_乱数 = new Random((p_k長 * 10) + p_スレッド数);
            var l_真の配列 = Get_反復のある配列(l_乱数);
            var l_集合 = Get_正規形の集合(l_真の配列, p_k長);
            _ = l_集合.RemoveWhere(_ => l_乱数.Next(200) == 0);
            foreach (var l_Is部分表 in new[] { false, p_k長 > 部分kmerの表.C_部分長 }.Distinct())
            {
                var l_並び = 信頼kmerの並び.Get_作成([.. l_集合], p_k長, l_Is部分表, null, p_スレッド数);
                for (var l_回 = 0; l_回 < 600; l_回++)
                {
                    var l_塩基列 = Get_リード(l_乱数, l_真の配列, p_k長);
                    var l_語 = new ulong[信頼kmerの並び.Get_詰める語数(l_塩基列.Length)];
                    var l_曖昧 = new ulong[l_語.Length];
                    信頼kmerの並び.V_詰める(l_塩基列, l_語, l_曖昧);
                    V_比べる_窓ごと(l_塩基列, l_語, l_曖昧, l_並び, l_集合, l_乱数);
                    var l_位置 = l_乱数.Next(l_塩基列.Length);
                    if (l_塩基列[l_位置] != Consts.無効な塩基)
                    {
                        l_塩基列[l_位置] = (byte)(1 + l_乱数.Next(4));
                        信頼kmerの並び.V_置き換える(l_語, l_位置, l_塩基列[l_位置] - 1UL);
                        V_比べる_窓ごと(l_塩基列, l_語, l_曖昧, l_並び, l_集合, l_乱数);
                    }
                }
            }
        }

        /// <summary>
        /// 並びから作る短い並びの表が、k-mer を 1 つずつ登録した表と同じことを確かめる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(15)]
        [InlineData(31)]
        [InlineData(63)]
        public void A_部分表_1つずつ登録した表と同じ(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_集合 = Get_正規形の集合(Get_反復のある配列(l_乱数), p_k長);
            var l_期待 = 部分kmerの表.Get_作成(l_集合, p_k長, 1);
            var l_実際 = 信頼kmerの並び.Get_作成([.. l_集合], p_k長, p_Is部分表を作る: true, null, 4).A_部分表!;
            for (var l_値 = 0U; l_値 <= 部分kmerの表.C_マスク; l_値 += 1U)
            {
                if (l_期待.Has並び(l_値) != l_実際.Has並び(l_値))
                {
                    Assert.Fail($"{l_値}");
                }
            }
        }

        /// <summary>
        /// 信頼できる k-mer が 1 つも無いとき、どの窓も信頼できないことを確かめる
        /// </summary>
        [Fact]
        public void Get_続きの最後_空の集合ではどの窓も信頼できない()
        {
            var l_並び = 信頼kmerの並び.Get_作成([], 31, p_Is部分表を作る: true, null, 4);
            var l_塩基列 = Enumerable.Range(0, 100).Select(static x => (byte)(1 + (x * x % 4))).ToArray();
            var l_語 = new ulong[信頼kmerの並び.Get_詰める語数(l_塩基列.Length)];
            var l_曖昧 = new ulong[l_語.Length];
            信頼kmerの並び.V_詰める(l_塩基列, l_語, l_曖昧);
            for (var l_窓 = 0; l_窓 <= 69; l_窓++)
            {
                _ = l_並び.Get_続きの最後(l_語, l_曖昧, l_窓, 69, out var l_Is信頼);
                Assert.False(l_Is信頼);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どの窓から始めても、続きの窓の答えが集合を引いた答えと同じことを確かめる
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_語"></param>
        /// <param name="p_曖昧"></param>
        /// <param name="p_並び"></param>
        /// <param name="p_集合"></param>
        /// <param name="p_乱数"></param>
        private static void V_比べる_窓ごと(byte[] p_塩基列, ulong[] p_語, ulong[] p_曖昧, 信頼kmerの並び p_並び, HashSet<UInt128> p_集合, Random p_乱数)
        {
            var l_k長 = p_並び.A_k長;
            var l_期待 = Enumerable.Range(0, p_塩基列.Length - l_k長 + 1).Select(x => Get_正規形(p_塩基列.AsSpan(x, l_k長)) is { } l_正規形 && p_集合.Contains(l_正規形)).ToArray();
            var l_最後の窓 = l_期待.Length - 1 - (p_乱数.Next(2) * p_乱数.Next(l_期待.Length));
            for (var l_窓 = p_乱数.Next(2) * p_乱数.Next(l_最後の窓 + 1); l_窓 <= l_最後の窓;)
            {
                var l_続きの最後 = p_並び.Get_続きの最後(p_語, p_曖昧, l_窓, l_最後の窓, out var l_Is信頼);
                Assert.InRange(l_続きの最後, l_窓, l_最後の窓);
                for (; l_窓 <= l_続きの最後; l_窓++)
                {
                    Assert.Equal(l_期待[l_窓], l_Is信頼);
                }
            }
        }

        /// <summary>
        /// 同じ並び・少し違う並び・逆向きの並びが散らばった配列
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <returns>塩基 ID 列</returns>
        private static byte[] Get_反復のある配列(Random p_乱数)
        {
            var l_配列 = Enumerable.Range(0, 6_000).Select(_ => (byte)(1 + p_乱数.Next(4))).ToList();
            var l_反復 = l_配列.GetRange(1_000, 300);
            l_配列.InsertRange(3_000, l_反復);
            l_配列.InsertRange(4_500, l_反復.Select(x => p_乱数.Next(60) == 0 ? (byte)(1 + p_乱数.Next(4)) : x));
            l_配列.InsertRange(5_500, l_反復.AsEnumerable().Reverse().Select(static x => (byte)(5 - x)));
            l_配列.InsertRange(200, Enumerable.Repeat((byte)1, 90));
            l_配列.InsertRange(700, Enumerable.Range(0, 120).Select(static x => (byte)(1 + (x % 3))));
            return [.. l_配列];
        }

        /// <summary>
        /// 配列の一部に、誤りと N を入れ、半分は逆相補にしたリード
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <param name="p_真の配列"></param>
        /// <param name="p_k長">これより短くしない</param>
        /// <returns></returns>
        private static byte[] Get_リード(Random p_乱数, byte[] p_真の配列, int p_k長)
        {
            var l_長さ = p_k長 + p_乱数.Next(260);
            var l_開始 = p_乱数.Next(p_真の配列.Length - l_長さ);
            var l_リード = p_真の配列[l_開始..(l_開始 + l_長さ)];
            if (p_乱数.Next(2) == 0)
            {
                l_リード = [.. l_リード.Reverse().Select(static x => (byte)(5 - x))];
            }

            for (var l_誤り = p_乱数.Next(6); l_誤り > 0; l_誤り--)
            {
                l_リード[p_乱数.Next(l_長さ)] = (byte)(1 + p_乱数.Next(4));
            }

            for (var l_曖昧 = p_乱数.Next(4) == 0 ? p_乱数.Next(4) : 0; l_曖昧 > 0; l_曖昧--)
            {
                l_リード[p_乱数.Next(l_長さ)] = Consts.無効な塩基;
            }

            return l_リード;
        }

        /// <summary>
        /// 配列に現れる k-mer の正規形の集合
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static HashSet<UInt128> Get_正規形の集合(byte[] p_塩基列, int p_k長)
        {
            return [.. Enumerable.Range(0, p_塩基列.Length - p_k長 + 1).Select(x => Get_正規形(p_塩基列.AsSpan(x, p_k長))!.Value)];
        }

        /// <summary>
        /// k-mer の正規形
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns>曖昧塩基を含むなら null</returns>
        private static UInt128? Get_正規形(ReadOnlySpan<byte> p_kmer)
        {
            UInt128 l_順 = 0;
            UInt128 l_逆 = 0;
            for (var l_位置 = 0; l_位置 < p_kmer.Length; l_位置++)
            {
                if (p_kmer[l_位置] == Consts.無効な塩基)
                {
                    return null;
                }

                l_順 = (l_順 << 2) | (UInt128)(p_kmer[l_位置] - 1);
                l_逆 |= (UInt128)(4 - p_kmer[l_位置]) << (2 * l_位置);
            }

            return l_順 < l_逆 ? l_順 : l_逆;
        }

        #endregion
    }
}
