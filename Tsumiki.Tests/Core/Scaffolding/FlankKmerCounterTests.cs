using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Scaffolding;
using Xunit;

namespace Tsumiki.Tests.Core.Scaffolding
{
    /// <summary>
    /// 両脇のリードの k-mer の数え方と、塩基の支えの判定を、手で数えられる入力で検証する
    /// </summary>
    public sealed class FlankKmerCounterTests
    {
        #region 定数

        /// <summary>
        /// 数える k-mer の長さ
        /// </summary>
        private const int C_k長 = 3;

        /// <summary>
        /// 確かな塩基の品質
        /// </summary>
        private const byte C_高い品質 = 30;

        /// <summary>
        /// 確かでない塩基の品質
        /// </summary>
        private const byte C_低い品質 = 10;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 逆相補のリードは同じ k-mer として数え、N をまたぐ k-mer は数えない
        /// </summary>
        [Fact]
        public void Get_数えた表_両方の向きを合わせて数える()
        {
            var l_表 = FlankKmerCounter.Get_数えた表([Get_リード("AACG", C_低い品質), Get_リード("CGTT", C_低い品質), Get_リード("ANCCC", C_低い品質)], C_k長);
            Assert.Equal(new Dictionary<ulong, (int A_数, bool A_Is確か)> { [Get_値("AAC")] = (2, false), [Get_値("ACG")] = (2, false), [Get_値("CCC")] = (1, false) }, l_表);
        }

        /// <summary>
        /// 確かなものだけなら、2 回以上出る k-mer と、品質の高いリードに出る k-mer を、両方の向きで集める
        /// </summary>
        /// <param name="p_本数">同じリードの本数</param>
        /// <param name="p_品質">リードの品質</param>
        /// <param name="p_Is確か">確かなものに入るはずか</param>
        [Theory]
        [InlineData(1, C_低い品質, false)]
        [InlineData(1, C_高い品質, true)]
        [InlineData(2, C_低い品質, true)]
        public void Get_両方の向き_確かなものだけを集める(int p_本数, byte p_品質, bool p_Is確か)
        {
            var l_表 = FlankKmerCounter.Get_数えた表([.. Enumerable.Repeat(Get_リード("AAC", p_品質), p_本数)], C_k長);
            HashSet<ulong> l_両方 = [Get_値("AAC"), Get_値("GTT")];
            Assert.Equal(l_両方, FlankKmerCounter.Get_両方の向き(l_表, C_k長, false));
            Assert.Equal(p_Is確か ? l_両方 : [], FlankKmerCounter.Get_両方の向き(l_表, C_k長, true));
        }

        /// <summary>
        /// 出現数で選ぶときは、品質が高くても、下限より少ない k-mer を集めない
        /// </summary>
        /// <param name="p_本数">同じリードの本数</param>
        /// <param name="p_品質">リードの品質</param>
        /// <param name="p_Is集める">集めるはずか</param>
        [Theory]
        [InlineData(2, C_高い品質, false)]
        [InlineData(3, C_低い品質, true)]
        public void Get_両方の向き_出現数で_下限以上だけを集める(int p_本数, byte p_品質, bool p_Is集める)
        {
            var l_表 = FlankKmerCounter.Get_数えた表([.. Enumerable.Repeat(Get_リード("AAC", p_品質), p_本数)], C_k長);
            HashSet<ulong> l_両方 = [Get_値("AAC"), Get_値("GTT")];
            Assert.Equal(p_Is集める ? l_両方 : [], FlankKmerCounter.Get_両方の向き_出現数で(l_表, C_k長, 3));
        }

        /// <summary>
        /// 確かに違うリードがあるときは、確かに同じリードがそれより多いときだけ書く
        /// </summary>
        /// <param name="p_同じ数">同じ塩基のリードの数</param>
        /// <param name="p_確かに同じ数">そのうち品質の高いリードの数</param>
        /// <param name="p_確かに違う数">違う塩基で、品質の高いリードの数</param>
        /// <param name="p_期待">書けるはずか</param>
        [Theory]
        [InlineData(1, 0, 0, false)]
        [InlineData(2, 0, 0, true)]
        [InlineData(1, 1, 0, true)]
        [InlineData(3, 2, 2, false)]
        [InlineData(3, 2, 1, true)]
        [InlineData(8, 0, 1, false)]
        public void Is書ける_確かに違うリードより多いときだけ(int p_同じ数, int p_確かに同じ数, int p_確かに違う数, bool p_期待)
        {
            Assert.Equal(p_期待, new 塩基の支え(p_同じ数, p_確かに同じ数, p_確かに違う数).Is書ける(2));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 全部の塩基が同じ品質のリード
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_品質">品質</param>
        /// <returns>配列と品質</returns>
        private static (string A_配列, byte[] A_品質) Get_リード(string p_配列, byte p_品質)
        {
            return (p_配列, [.. Enumerable.Repeat(p_品質, p_配列.Length)]);
        }

        /// <summary>
        /// k-mer を詰めた値
        /// </summary>
        /// <param name="p_kmer">k-mer の配列</param>
        /// <returns>値</returns>
        private static ulong Get_値(string p_kmer)
        {
            return FlankReadPathFiller.Get_値(p_kmer);
        }

        #endregion
    }
}
