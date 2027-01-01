using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 局所アセンブリ用の集合が、前に入れた配列と一致する所を飛ばしても、1 つずつ入れた集合と同じ中身になることの検証
    /// </summary>
    public class LocalKmerSetTests
    {
        #region 公開メソッド

        /// <summary>
        /// 同じ場所を両方の向きから読み、読み誤りと曖昧塩基と反復と折り返しを含む配列を入れても、k-mer の種類と、有る無しの答えが同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(1)]
        [InlineData(6)]
        [InlineData(17)]
        [InlineData(31)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(63)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(97)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(191)]
        public void V_飛ばしても1つずつ入れた集合と同じ(int p_k長)
        {
            for (var l_種 = 0; l_種 < 3; l_種++)
            {
                var l_乱数 = new Random((p_k長 * 10) + l_種);
                var l_単位 = Get_乱数配列(7, l_乱数);
                var l_片 = Get_乱数配列(p_k長 + 20, l_乱数);
                var l_元 = Get_乱数配列(p_k長 + 300, l_乱数) + string.Concat(Enumerable.Repeat(l_単位, (p_k長 / 7) + 10)) + l_片 + Util.V_逆相補(l_片) + Get_乱数配列(50, l_乱数) + l_片 + new string('A', p_k長 + 9);
                var l_集合 = new LocalKmerSet(p_k長);
                HashSet<string> l_素朴 = [];
                for (var l_本目 = 0; l_本目 < 120; l_本目++)
                {
                    var l_長さ = l_乱数.Next(0, p_k長 + 130);
                    var l_開始 = l_乱数.Next(l_元.Length - l_長さ + 1);
                    var l_並び = l_元.Substring(l_開始, l_長さ);
                    var l_リード = (l_乱数.Next(2) == 0 ? l_並び : Util.V_逆相補(l_並び)).ToCharArray();
                    for (var l_誤り = l_乱数.Next(4); l_誤り > 0 && l_長さ > 0; l_誤り--)
                    {
                        l_リード[l_乱数.Next(l_長さ)] = l_乱数.Next(4) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }

                    var l_配列 = new string(l_リード);
                    l_集合.V_登録_配列(l_配列);
                    for (var l_位置 = 0; l_位置 + p_k長 <= l_長さ; l_位置++)
                    {
                        var l_kmer = l_配列.Substring(l_位置, p_k長);
                        if (!l_kmer.Contains('N'))
                        {
                            _ = l_素朴.Add(Get_正規形(l_kmer));
                        }
                    }
                }

                var l_単独 = Get_乱数配列(p_k長, l_乱数);
                l_集合.V_登録(Util.V_変換_塩基列(l_単独));
                _ = l_素朴.Add(Get_正規形(l_単独));
                l_集合.V_登録_配列(l_単独);
                Assert.Equal(l_素朴.Count, l_集合.A_種類数);
                Assert.Equal(l_素朴.Select(x => string.Join(',', new KmerKey(x.AsSpan()).A_パック済みデータ)).Order(), Enumerable.Range(0, l_集合.A_種類数).Select(x => string.Join(',', l_集合.Get_鍵(x).ToArray())).Order());
                foreach (var l_kmer in l_素朴.Concat(Enumerable.Range(0, 50).Select(_ => Get_乱数配列(p_k長, l_乱数))))
                {
                    var l_期待 = l_素朴.Contains(Get_正規形(l_kmer));
                    Assert.Equal(l_期待, l_集合.Haskmer(Util.V_変換_塩基列(l_kmer)));
                    Assert.Equal(l_期待, l_集合.Haskmer(Util.V_変換_塩基列(Util.V_逆相補(l_kmer))));
                    if (p_k長 <= TrustedKmerIndex.C_パック値のk上限)
                    {
                        var (l_上位, l_下位) = TrustedKmerIndex.Get_正規形_値(Util.V_変換_塩基列(l_kmer));
                        Assert.Equal(l_期待, l_集合.Haskmer_正規形(l_上位, l_下位));
                    }
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列とその逆相補のうち、文字の順で小さいほう
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns></returns>
        private static string Get_正規形(string p_配列)
        {
            var l_逆 = Util.V_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆) <= 0 ? p_配列 : l_逆;
        }

        /// <summary>
        /// 乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_乱数"></param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, Random p_乱数)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        #endregion
    }
}
