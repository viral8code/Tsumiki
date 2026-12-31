using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 読み抜けの尾からアダプタの頭を学び、残ったリードを切る処理 (AdapterLearner) の検証
    /// </summary>
    public class AdapterLearnerTests
    {
        #region 定数

        /// <summary>
        /// Nextera のアダプタの頭 (16 塩基)
        /// </summary>
        private const string C_頭 = "CTGTCTCTTATACACA";

        /// <summary>
        /// リード 1 の側のアダプタ
        /// </summary>
        private const string C_アダプタ1 = "CTGTCTCTTATACACATCTCCGAGCCCACGAGACCTGTGGCGATCTCGTATG";

        /// <summary>
        /// リード 2 の側のアダプタ
        /// </summary>
        private const string C_アダプタ2 = "CTGTCTCTTATACACATCTGACGCTGCCGACGATATTCGCGGTGTAGATCTC";

        /// <summary>
        /// 重なりで読み抜けが見つかる挿入の長さ
        /// </summary>
        private const int C_長い挿入 = 50;

        /// <summary>
        /// 重なりでは見つからない挿入の長さ
        /// </summary>
        private const int C_短い挿入 = 25;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 75;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 20_261_231;

        /// <summary>
        /// Phred オフセット
        /// </summary>
        private const int C_Phredオフセット = 33;

        /// <summary>
        /// 作業ディレクトリの名前の頭
        /// </summary>
        private const string C_作業の頭 = "tsumiki-adapter-";

        /// <summary>
        /// GUID の書式
        /// </summary>
        private const string C_GUID書式 = "N";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じ頭の尾が 10 本以上あり、頭まで読めた尾の半分以上を占めるときだけ学ぶ
        /// </summary>
        /// <param name="p_同じ数">アダプタの頭を持つ尾の数</param>
        /// <param name="p_ばらばらの数">中身がばらばらな尾の数</param>
        /// <param name="p_Is学ぶ">学ぶはずか</param>
        [Theory]
        [InlineData(10, 0, true)]
        [InlineData(9, 0, false)]
        [InlineData(10, 10, true)]
        [InlineData(10, 11, false)]
        public void V_同じ頭の尾が十分にあるときだけ学ぶ(int p_同じ数, int p_ばらばらの数, bool p_Is学ぶ)
        {
            var l_乱数 = new Random(C_種);
            var l_尾群 = Enumerable.Range(0, p_同じ数).Select(static _ => C_アダプタ1).Concat(Enumerable.Range(0, p_ばらばらの数).Select(_ => Get_乱数の配列(l_乱数, C_短い挿入))).Append(C_頭[..^1]);
            Assert.Equal(p_Is学ぶ ? C_頭 : null, AdapterLearner.Get_アダプタの頭(l_尾群));
        }

        /// <summary>
        /// 違いが 1 つまでの最初の場所の手前で切り、1 塩基は残す
        /// </summary>
        /// <param name="p_配列">リードの配列</param>
        /// <param name="p_期待値">残す長さ</param>
        [Theory]
        [InlineData("GATTACA" + C_頭 + "TCTGG", 7)]
        [InlineData("GATTACACTGTCTCTTATACACT", 7)]
        [InlineData("GATTACACTGTCTCTTATACAGT", 23)]
        [InlineData(C_頭 + "TCT", 1)]
        [InlineData("GATTACACTGTCTCTTATACAC", 22)]
        [InlineData("", 0)]
        public void V_アダプタの頭の手前で切る(string p_配列, int p_期待値)
        {
            Assert.Equal(p_期待値, AdapterLearner.Get_アダプタを切った長さ(p_配列, C_頭));
            Assert.Equal(p_配列.Length, AdapterLearner.Get_アダプタを切った長さ(p_配列, null));
        }

        /// <summary>
        /// 長い挿入の読み抜けから学び、重なりでは見つからない短い挿入のペアも挿入の長さに切る (読み抜けが足りなければ残る)
        /// </summary>
        /// <param name="p_読み抜けの数">長い挿入の読み抜けのペアの数</param>
        /// <param name="p_切ったリード数">学んだアダプタで切るリードの数</param>
        [Theory]
        [InlineData(10, 2)]
        [InlineData(9, 0)]
        public void V_学んだアダプタで短い挿入のペアを切る(int p_読み抜けの数, int p_切ったリード数)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 2 };
            var l_作業 = Directory.CreateDirectory(Path.Combine(Path.GetTempPath(), C_作業の頭 + Guid.NewGuid().ToString(C_GUID書式))).FullName;
            try
            {
                var l_乱数 = new Random(C_種);
                List<string> l_挿入群 = [Get_乱数の配列(l_乱数, C_短い挿入), .. Enumerable.Range(0, p_読み抜けの数).Select(_ => Get_乱数の配列(l_乱数, C_長い挿入))];
                var (l_入力1, l_入力2, l_出力1, l_出力2) = (Path.Combine(l_作業, "in_1.fq"), Path.Combine(l_作業, "in_2.fq"), Path.Combine(l_作業, "out_1.fq"), Path.Combine(l_作業, "out_2.fq"));
                V_書く_FASTQ(l_入力1, l_挿入群.Select(static x => (x + C_アダプタ1)[..C_リード長]));
                V_書く_FASTQ(l_入力2, l_挿入群.Select(static x => (Util.V_逆相補(x) + C_アダプタ2)[..C_リード長]));
                var l_統計 = Preprocessor.V_前処理_リードファイル(l_入力1, l_入力2, l_出力1, l_出力2, C_Phredオフセット);
                Assert.Equal(p_切ったリード数, l_統計.A_アダプタで切ったリード数);
                Assert.Equal(p_読み抜けの数, l_統計.A_アダプタ検出ペア数);
                var l_行1 = File.ReadAllLines(l_出力1);
                var l_行2 = File.ReadAllLines(l_出力2);
                Assert.Equal(p_切ったリード数 > 0 ? l_挿入群[0] : (l_挿入群[0] + C_アダプタ1)[..C_リード長], l_行1[1]);
                Assert.Equal(p_切ったリード数 > 0 ? Util.V_逆相補(l_挿入群[0]) : (Util.V_逆相補(l_挿入群[0]) + C_アダプタ2)[..C_リード長], l_行2[1]);
                Assert.Equal((l_行1[1].Length, l_行2[1].Length), (l_行1[3].Length, l_行2[3].Length));
                Assert.Equal(l_挿入群[1], l_行1[5]);
            }
            finally
            {
                Directory.Delete(l_作業, recursive: true);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <param name="p_長さ"></param>
        /// <returns></returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        /// <summary>
        /// 品質の高い FASTQ を書く
        /// </summary>
        /// <param name="p_パス"></param>
        /// <param name="p_配列群"></param>
        private static void V_書く_FASTQ(string p_パス, IEnumerable<string> p_配列群)
        {
            File.WriteAllText(p_パス, string.Concat(p_配列群.Select(static (x, i) => $"@r{i}\n{x}\n+\n{new string('I', x.Length)}\n")));
        }

        #endregion
    }
}
