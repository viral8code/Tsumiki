using Tsumiki.Cores.Evaluation;
using Tsumiki.Core;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// アセンブリの長さの統計を求める処理の検証
    /// </summary>
    public class AssemblyStatsReporterTests
    {
        #region 定数

        /// <summary>
        /// 塩基配列 ACGTACGTAC
        /// </summary>
        private const string C_塩基配列_ACGTACGTAC = "ACGTACGTAC";

        /// <summary>
        /// 塩基配列 ggccaattNN
        /// </summary>
        private const string C_塩基配列_ggccaattNN = "ggccaattNN";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 書式 seq1 ACGTACGTAC  seq2 ACGT
        /// </summary>
        private const string C_書式_seq1_ACGTACGTAC__seq2_ACGT = ">seq1\nACGTACGTAC\n>seq2\nACGT\n";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 入力が空ならすべて 0 を返すことを確かめる
        /// </summary>
        [Fact]
        public void V_入力が空ならすべて0を返す()
        {
            var l_統計 = AssemblyStatsReporter.Get_統計([]);
            Assert.Equal(0, l_統計.A_配列数);
            Assert.Equal(0L, l_統計.A_総延長);
            Assert.Equal(0, l_統計.A_N50);
            Assert.Equal(0, l_統計.A_L50);
            Assert.Equal(0D, l_統計.A_GC率);
        }

        /// <summary>
        /// 配列が 1 本なら N50 はその長さと等しいことを確かめる
        /// </summary>
        [Fact]
        public void V_配列が1本ならN50はその長さと等しい()
        {
            var l_統計 = AssemblyStatsReporter.Get_統計([C_塩基配列_ACGTACGTAC]);
            Assert.Equal(1, l_統計.A_配列数);
            Assert.Equal(10L, l_統計.A_総延長);
            Assert.Equal(10, l_統計.A_N50);
            Assert.Equal(1, l_統計.A_L50);
            Assert.Equal(10, l_統計.A_最大長);
            Assert.Equal(10, l_統計.A_最小長);
        }

        /// <summary>
        /// 既知の例で N50 と L50 を正しく求めることを確かめる
        /// </summary>
        [Fact]
        public void V_既知の例でN50とL50を求める()
        {
            List<string> l_配列群 = [
                new string('A', 100),
                new string('A', 90),
                new string('A', 80),
                new string('A', 70),
                new string('A', 60),
                new string('A', 50),
                new string('A', 40),
                new string('A', 30),
                new string('A', 20),
                new string('A', 10),
            ];
            var l_統計 = AssemblyStatsReporter.Get_統計(l_配列群);
            Assert.Equal(10, l_統計.A_配列数);
            Assert.Equal(550L, l_統計.A_総延長);
            Assert.Equal(70, l_統計.A_N50);
            Assert.Equal(4, l_統計.A_L50);
            Assert.Equal(100, l_統計.A_最大長);
            Assert.Equal(10, l_統計.A_最小長);
        }

        /// <summary>
        /// GC 率は N の連続を無視し、大文字小文字を区別しないことを確かめる
        /// </summary>
        [Fact]
        public void V_GC率はNの連続を無視し大文字小文字を区別しない()
        {
            var l_統計 = AssemblyStatsReporter.Get_統計([C_塩基配列_ggccaattNN]);
            Assert.Equal(50.0D, l_統計.A_GC率, precision: 6);
        }

        /// <summary>
        /// 大文字・小文字・N・ほかの曖昧塩基を混ぜた配列でも、GC 率が 1 文字ずつ数えた値と同じ
        /// </summary>
        [Fact]
        public void V_GC率は1文字ずつ数えた値と同じ()
        {
            var l_乱数 = new Random(25);
            var l_配列群 = Enumerable.Range(0, 40).Select(x => string.Concat(Enumerable.Range(0, 37 * x).Select(_ => "ACGTacgtNnRYSK"[l_乱数.Next(14)]))).ToArray();
            var l_数える文字 = string.Concat(l_配列群).Where(static x => x is not ('N' or 'n')).ToArray();
            var l_統計 = AssemblyStatsReporter.Get_統計(l_配列群);
            Assert.Equal(100D * l_数える文字.Count(static x => x is 'G' or 'g' or 'C' or 'c') / l_数える文字.Length, l_統計.A_GC率);
            Assert.Equal(l_配列群.Sum(static x => (long)x.Length), l_統計.A_総延長);
        }

        /// <summary>
        /// N の連続で分けた断片だけから contig N50 を求めることを確かめる
        /// </summary>
        [Fact]
        public void V_N分割統計は分割後に最小長を適用する()
        {
            var l_統計 = AssemblyStatsReporter.Get_N分割統計([new string('A', 600) + C_GUID書式 + new string('C', 400), new string('G', 300) + C_GUID書式 + new string('T', 300)], 500);
            Assert.Equal(1, l_統計.A_配列数);
            Assert.Equal(600L, l_統計.A_総延長);
            Assert.Equal(600, l_統計.A_最小長);
            Assert.Equal(600, l_統計.A_N50);
        }

        /// <summary>
        /// FASTA ファイルから配列を読み込んで統計を求めることを確かめる
        /// </summary>
        [Fact]
        public void V_FASTAファイルから配列を読み込んで統計を求める()
        {
            var l_パス = Path.GetTempFileName();
            try
            {
                File.WriteAllText(l_パス, C_書式_seq1_ACGTACGTAC__seq2_ACGT);
                var l_統計 = AssemblyStatsReporter.Get_統計_FASTA(l_パス);
                Assert.Equal(2, l_統計.A_配列数);
                Assert.Equal(14L, l_統計.A_総延長);
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        #endregion
    }
}
