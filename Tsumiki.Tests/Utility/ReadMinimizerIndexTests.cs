using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// minimizer 索引の「出てくるか」が、リードとその逆相補を愚直に探した結果と一致することの検証
    /// </summary>
    public class ReadMinimizerIndexTests
    {
        #region 定数

        /// <summary>
        /// 表区切り
        /// </summary>
        private const string C_表区切り = "|";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 向きごとの出現数: 同じ向きのリード 2 本と、逆相補のリード 1 本を分けて数える
        /// </summary>
        [Fact]
        public void 向きごとの出現数はリードの向きで分かれる()
        {
            var l_配列 = "ATGCATTACGGATCCATTAGCAATCTGAACTTGATCCAGGTACGTTAGC";
            string[] l_リード群 = [l_配列, "TT" + l_配列, Util.V_逆相補(l_配列) + "GA"];
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);

            Assert.Equal((2, 1), l_索引.Get_向きごとの出現数(l_配列));
            Assert.Equal((1, 2), l_索引.Get_向きごとの出現数(Util.V_逆相補(l_配列)));
        }

        /// <summary>
        /// 愚直な照合と一致する
        /// </summary>
        /// <param name="p_種"></param>
        /// <param name="p_誤り率"></param>
        [Theory]
        [InlineData(1, 0.02D)]
        [InlineData(2, 0.0D)]
        [InlineData(3, 0.05D)]
        public void V_愚直な照合と一致する(int p_種, double p_誤り率)
        {
            var l_乱数 = new Random(p_種);
            var l_反復 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 20).Select(i => i % 7 == 3 ? l_反復 : new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])])));
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 400; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(20, 151);
                var l_開始 = l_乱数.Next(0, l_ゲノム.Length - l_長さ);
                var l_文字 = l_ゲノム.Substring(l_開始, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.NextDouble() < p_誤り率)
                    {
                        l_文字[l_文字の位置] = l_乱数.Next(10) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }
                }

                var l_リード = new string(l_文字);
                l_リード群.Add(l_乱数.Next(2) == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_全文 = string.Join(C_表区切り, l_リード群.SelectMany(static x => new[] { x, Get_逆相補(x) }));
            var l_調べる = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 3_000; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(ReadMinimizerIndex.C_最短の問い合わせ長, 90);
                var l_元 = l_インデックス % 3 == 0 ? l_ゲノム : l_リード群[l_乱数.Next(l_リード群.Count)];
                if (l_元.Length < l_長さ)
                {
                    continue;
                }

                var l_配列 = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                if (!l_配列.Contains('N'))
                {
                    l_調べる.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
                }
            }

            foreach (var l_配列 in l_調べる)
            {
                Assert.True(l_全文.Contains(l_配列, StringComparison.Ordinal) == l_索引.Has出現(l_配列), l_配列);
            }
        }

        /// <summary>
        /// 窓の種数 17 の索引 (直接作ったものと、既定の索引から窓違いで作ったもの) も、愚直な照合と一致する (31〜89 塩基の問い合わせ)
        /// </summary>
        /// <param name="p_種"></param>
        /// <param name="p_誤り率"></param>
        [Theory]
        [InlineData(1, 0.02D)]
        [InlineData(2, 0.0D)]
        [InlineData(3, 0.05D)]
        public void V_窓17の索引も愚直な照合と一致する(int p_種, double p_誤り率)
        {
            var (l_リード群, l_調べる, l_全文) = Get_照合データ(p_種, p_誤り率, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_窓17 = ReadMinimizerIndex.V_構築(() => l_リード群, 17);
            var l_既定から = ReadMinimizerIndex.V_構築(() => l_リード群).Get_窓違い(17);
            foreach (var l_配列 in l_調べる)
            {
                var l_期待 = l_全文.Contains(l_配列, StringComparison.Ordinal);
                Assert.True(l_期待 == l_窓17.Has出現(l_配列), l_配列);
                Assert.True(l_期待 == l_既定から.Has出現(l_配列), l_配列);
            }
        }

        /// <summary>
        /// 窓違いで作った窓 17 の索引と、窓 17 で直接作った索引は、同じ問い合わせに同じ出現数を返す
        /// </summary>
        [Fact]
        public void Get_窓違い17は窓17で直接作った索引と出現数が一致する()
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(1, 0.02D, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_窓17 = ReadMinimizerIndex.V_構築(() => l_リード群, 17);
            var l_既定から = ReadMinimizerIndex.V_構築(() => l_リード群).Get_窓違い(17);
            foreach (var l_配列 in l_調べる)
            {
                Assert.Equal(l_窓17.Get_出現数(l_配列, 100), l_既定から.Get_出現数(l_配列, 100));
            }
        }

        /// <summary>
        /// 窓 17 の索引は、最短の問い合わせ長 (31) に満たない 30 塩基の配列を拒む
        /// </summary>
        [Fact]
        public void V_窓17の索引は31塩基未満の配列を拒む()
        {
            var l_乱数 = new Random(4);
            var l_リード = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_リード], 17);
            _ = Assert.Throws<ArgumentException>(() => l_索引.Get_出現数(l_リード.AsSpan(0, 30), 1));
        }

        /// <summary>
        /// 既定の窓の索引は、最短の問い合わせ長 (41) に満たない 31〜40 塩基の配列を、今までどおり拒む
        /// </summary>
        /// <param name="p_長さ">問い合わせの長さ</param>
        [Theory]
        [InlineData(31)]
        [InlineData(35)]
        [InlineData(40)]
        public void V_既定の窓の索引は41塩基未満の配列を拒む(int p_長さ)
        {
            var l_乱数 = new Random(6);
            var l_リード = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_リード]);
            _ = Assert.Throws<ArgumentException>(() => l_索引.Get_出現数(l_リード.AsSpan(0, p_長さ), 1));
        }

        /// <summary>
        /// 錨の直前と直後を、リードが逆相補で入っていても錨の向きで返す
        /// </summary>
        [Fact]
        public void Get_前後群_錨の向きで前後を返す()
        {
            var l_乱数 = new Random(5);
            var l_ゲノム = new string([..Enumerable.Range(0, 300).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_ゲノム.Substring(50, 150), Get_逆相補(l_ゲノム.Substring(80, 150))]);
            var l_錨 = l_ゲノム.Substring(120, ReadMinimizerIndex.C_最短の問い合わせ長);
            var l_錨の終わり = 120 + ReadMinimizerIndex.C_最短の問い合わせ長;
            var l_前後群 = l_索引.Get_前後群(l_錨, 200, 10).OrderBy(x => x.A_前.Length).ToList();
            Assert.Equal([(l_ゲノム[80..120], l_ゲノム[l_錨の終わり..230]), (l_ゲノム[50..120], l_ゲノム[l_錨の終わり..200])], l_前後群);
        }

        /// <summary>
        /// 多くのリードに出てくる配列も、同じ場所を二重に数えずに上限まで数える
        /// </summary>
        /// <param name="p_上限">数え上げの上限</param>
        /// <param name="p_期待">期待する出現数</param>
        [Theory]
        [InlineData(100_000, 20_000)]
        [InlineData(5_000, 5_000)]
        public void Get_出現数_多く出てくる配列も上限まで重ねずに数える(int p_上限, int p_期待)
        {
            var l_乱数 = new Random(9);
            var l_単位 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => Enumerable.Repeat(l_単位, 20_000));
            Assert.Equal(p_期待, l_索引.Get_出現数(l_単位.AsSpan(5, ReadMinimizerIndex.C_最短の問い合わせ長), p_上限));
        }

        /// <summary>
        /// 全窓の判定は、窓ごとに「窓に N が無ければ Has 出現、あれば false」と一致する (窓 27 と窓 17 の索引、窓長 31〜60 のうち索引の最短以上)
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        [Theory]
        [InlineData(27)]
        [InlineData(17)]
        public void V_判定_出現_全窓は窓ごとのHas出現と一致する(int p_窓の種数)
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(7, 0.02D, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);
            var l_乱数 = new Random(11);
            for (var l_インデックス = 0; l_インデックス < 60; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(50, 401);
                var l_連結 = string.Concat(Enumerable.Range(0, 20).Select(_ => l_調べる[l_乱数.Next(l_調べる.Count)]));
                var l_文字 = l_連結.Substring(0, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.Next(40) == 0)
                    {
                        l_文字[l_文字の位置] = 'N';
                    }
                }

                var l_配列 = new string(l_文字);
                for (var l_窓 = Math.Max(31, l_索引.A_最短の問い合わせ長); l_窓 <= 60 && l_窓 <= l_配列.Length; l_窓++)
                {
                    var l_結果 = new bool[l_配列.Length - l_窓 + 1];
                    l_索引.V_判定_出現_全窓(l_配列.AsSpan(), l_窓, l_結果.AsSpan());
                    for (var l_結果の番号 = 0; l_結果の番号 < l_結果.Length; l_結果の番号++)
                    {
                        var l_窓の配列 = l_配列.AsSpan(l_結果の番号, l_窓);
                        var l_期待 = !l_窓の配列.Contains('N') && l_索引.Has出現(l_窓の配列);
                        Assert.True(l_期待 == l_結果[l_結果の番号], $"窓 {l_窓} の開始 {l_結果の番号}");
                    }
                }
            }
        }

        /// <summary>
        /// 続く塩基ごとの数が、その塩基を足した配列を総当たりで数えた数と一致する (逆鎖・反復・リードの端・N を含むリード・G の連なり・逆相補が自分と同じ配列)
        /// </summary>
        /// <param name="p_窓の種数"></param>
        [Theory]
        [InlineData(17)]
        [InlineData(ReadMinimizerIndex.C_窓の種数)]
        public void V_続く塩基の数は塩基を足して総当たりで数えた数と一致する(int p_窓の種数)
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(33, 0.01, 45);
            var (l_G_リード群, l_G_問い合わせ群) = Get_G_の連なりのデータ(34);
            var l_半分 = l_調べる.First(static x => x.Length >= 45)[..30];
            var l_回文 = l_半分 + Get_逆相補(l_半分);
            string[] l_全リード群 = [.. l_リード群, .. l_G_リード群, "ACGTT" + l_回文 + "GAT", l_回文 + "G", "T" + l_回文];
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_全リード群, p_窓の種数);
            var l_数えた = 0;
            foreach (var l_配列 in l_調べる.Take(400).Concat(l_G_問い合わせ群).Concat(l_G_問い合わせ群.Select(static x => x[..^3])).Append(l_回文))
            {
                var l_期待 = Consts.塩基文字.Select(x => Get_総当たりの数([.. l_全リード群], l_配列 + x)).ToArray();
                Assert.Equal(l_期待, l_索引.Get_続く塩基の数(l_配列));
                Assert.Equal(l_期待, Consts.塩基文字.Select(x => l_索引.Get_出現数(l_配列 + x, int.MaxValue)));
                l_数えた += l_期待.Count(static x => x > 0);
            }

            Assert.True(l_数えた > 300);
            Assert.True(l_索引.Get_続く塩基の数(l_回文).Sum() >= 4);
        }

        /// <summary>
        /// 窓に同じ種が並ぶ反復でも、出てくる数と続く塩基の数が総当たりの数と一致する
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        /// <param name="p_反復">繰り返す単位</param>
        [Theory]
        [InlineData(17, "G")]
        [InlineData(17, "AT")]
        [InlineData(17, "ACGT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "G")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "AT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "ACGT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "ACG")]
        public void Get_出現数_同じ種が並ぶ配列も総当たりの数と一致する(int p_窓の種数, string p_反復)
        {
            var l_乱数 = new Random(11);
            string l_乱数列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            string l_反復列(int p_長さ) => string.Concat(Enumerable.Repeat(p_反復, p_長さ / p_反復.Length + 1))[..p_長さ];
            var l_リード群 = Enumerable.Range(0, 40).Select(_ => l_乱数列(l_乱数.Next(0, 40)) + l_反復列(l_乱数.Next(30, 100)) + l_乱数列(l_乱数.Next(0, 40))).Select(x => l_乱数.Next(2) == 0 ? x : Get_逆相補(x)).ToList();
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);

            var l_最短 = l_索引.A_最短の問い合わせ長;
            for (var l_回 = 0; l_回 < 300; l_回++)
            {
                var l_元 = l_回 % 3 == 0 ? l_反復列(120) : l_リード群[l_乱数.Next(l_リード群.Count)];
                var l_長さ = Math.Min(l_元.Length, l_乱数.Next(l_最短, l_最短 + 30));
                if (l_長さ < l_最短)
                {
                    continue;
                }

                var l_調べる = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                Assert.Equal(Get_総当たりの数(l_リード群, l_調べる), l_索引.Get_出現数(l_調べる, int.MaxValue));
                Assert.Equal(Consts.塩基文字.Select(x => Get_総当たりの数(l_リード群, l_調べる + x)), l_索引.Get_続く塩基の数(l_調べる));
            }
        }

        /// <summary>
        /// 最初の窓の種の束が C_窓を替える束の大きさ を超える問い合わせ (G が 45 続いたあとに 20 塩基) も、Get_出現数・Has出現 がリードを総当たりで数えた数と一致する<br/>
        /// リードは、末尾に G が 60〜110 続く 300 本 (G の 15-mer の束が 4,096 項目を超える) と、問い合わせを 0〜5 本ずつ両方の向きで含む 160 本
        /// </summary>
        [Fact]
        public void Get_出現数_最初の窓の束が大きくても総当たりの数と一致する()
        {
            var (l_リード群, l_問い合わせ群) = Get_G_の連なりのデータ(21);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);

            foreach (var l_配列 in l_問い合わせ群)
            {
                var l_数 = Get_総当たりの数(l_リード群, l_配列);
                Assert.True(Math.Min(l_数, 1_000) == l_索引.Get_出現数(l_配列, 1_000), l_配列);
                Assert.True((l_数 > 0) == l_索引.Has出現(l_配列), l_配列);
            }

            Assert.Contains(l_問い合わせ群, x => Get_総当たりの数(l_リード群, x) > 0);
            Assert.Contains(l_問い合わせ群, x => Get_総当たりの数(l_リード群, x) == 0);
        }

        /// <summary>
        /// 最初の窓の種の束が大きい窓を含む配列でも、全窓の判定がリードを総当たりで探した結果と一致する (問い合わせ 6 つをつないだ配列、窓長 41・52・70)
        /// </summary>
        [Fact]
        public void V_判定_出現_全窓_最初の窓の束が大きくても総当たりと一致する()
        {
            var (l_リード群, l_問い合わせ群) = Get_G_の連なりのデータ(22);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_配列 = string.Concat(l_問い合わせ群.Take(6));
            foreach (var l_窓 in new[] { 41, 52, 70 })
            {
                var l_結果 = new bool[l_配列.Length - l_窓 + 1];
                l_索引.V_判定_出現_全窓(l_配列.AsSpan(), l_窓, l_結果.AsSpan());
                for (var l_結果の番号 = 0; l_結果の番号 < l_結果.Length; l_結果の番号++)
                {
                    Assert.True((Get_総当たりの数(l_リード群, l_配列.Substring(l_結果の番号, l_窓)) > 0) == l_結果[l_結果の番号], $"窓 {l_窓} の開始 {l_結果の番号}");
                }
            }
        }

        /// <summary>
        /// 全窓の判定は、窓長が索引の最短の問い合わせ長に満たない場合と、結果の長さが合わない場合に ArgumentException を投げる
        /// </summary>
        [Fact]
        public void V_判定_出現_全窓は窓の短さと結果の長さの違いを拒む()
        {
            var l_乱数 = new Random(12);
            var l_配列 = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_配列], 17);
            Assert.Throws<ArgumentException>(() => l_索引.V_判定_出現_全窓(l_配列.AsSpan(), 30, new bool[71]));
            Assert.Throws<ArgumentException>(() => l_索引.V_判定_出現_全窓(l_配列.AsSpan(), 41, new bool[10]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 逆相補
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static string Get_逆相補(string p_配列)
        {
            return new string([..p_配列.Reverse().Select(static x => x switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => 'N'
            })]);
        }

        /// <summary>
        /// G の連なりのリードと、G が 45 続いたあとに 20 塩基が続く問い合わせを作る<br/>
        /// リードは、乱数の 30〜60 塩基のあとに G が 60〜110 続く 300 本 (半分は逆相補) と、乱数の 20 塩基 + 問い合わせ + 乱数の 30 塩基を、問い合わせごとに 0〜5 本 (向きは交互)。<br/>
        /// 問い合わせは 32 個 (半分は逆相補の向きで問い合わせる)
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <returns>(リード群, 問い合わせ群)</returns>
        private static (List<string> A_リード群, List<string> A_問い合わせ群) Get_G_の連なりのデータ(int p_種)
        {
            var l_乱数 = new Random(p_種);
            string Get_乱数の配列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 300; l_インデックス++)
            {
                var l_リード = Get_乱数の配列(l_乱数.Next(30, 61)) + new string(Consts.塩基コード.G, l_乱数.Next(60, 111));
                l_リード群.Add(l_インデックス % 2 == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_問い合わせ群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 32; l_インデックス++)
            {
                var l_配列 = new string(Consts.塩基コード.G, 45) + Get_乱数の配列(20);
                for (var l_内側のインデックス = 0; l_内側のインデックス < l_インデックス % 6; l_内側のインデックス++)
                {
                    var l_リード = Get_乱数の配列(20) + l_配列 + Get_乱数の配列(30);
                    l_リード群.Add(l_内側のインデックス % 2 == 0 ? l_リード : Get_逆相補(l_リード));
                }

                l_問い合わせ群.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
            }

            return (l_リード群, l_問い合わせ群);
        }

        /// <summary>
        /// リードの中に、配列か逆相補が出てくる場所の数を総当たりで数える (重なりも別に数える)
        /// </summary>
        /// <param name="p_リード群">リード群</param>
        /// <param name="p_配列">配列</param>
        /// <returns>出てくる場所の数</returns>
        private static int Get_総当たりの数(List<string> p_リード群, string p_配列)
        {
            var l_逆 = Get_逆相補(p_配列);
            var l_数 = 0;
            foreach (var l_リード in p_リード群)
            {
                for (var l_配列の位置 = 0; l_配列の位置 + p_配列.Length <= l_リード.Length; l_配列の位置++)
                {
                    l_数 += (l_リード.AsSpan(l_配列の位置, p_配列.Length).SequenceEqual(p_配列) ? 1 : 0) + (l_リード.AsSpan(l_配列の位置, p_配列.Length).SequenceEqual(l_逆) ? 1 : 0);
                }
            }

            return l_数;
        }

        /// <summary>
        /// 愚直な照合と比べるための、リード群・問い合わせ群・全文を作る
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_誤り率">リードに入れる誤りの率</param>
        /// <param name="p_最短">問い合わせの最短長</param>
        /// <returns>(リード群, 問い合わせ群, リードとその逆相補をつないだ全文)</returns>
        private static (List<string> A_リード群, List<string> A_調べる, string A_全文) Get_照合データ(int p_種, double p_誤り率, int p_最短)
        {
            var l_乱数 = new Random(p_種);
            var l_反復 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 20).Select(i => i % 7 == 3 ? l_反復 : new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])])));
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 400; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(20, 151);
                var l_開始 = l_乱数.Next(0, l_ゲノム.Length - l_長さ);
                var l_文字 = l_ゲノム.Substring(l_開始, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.NextDouble() < p_誤り率)
                    {
                        l_文字[l_文字の位置] = l_乱数.Next(10) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }
                }

                var l_リード = new string(l_文字);
                l_リード群.Add(l_乱数.Next(2) == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_全文 = string.Join(C_表区切り, l_リード群.SelectMany(static x => new[] { x, Get_逆相補(x) }));
            var l_調べる = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 3_000; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(p_最短, 90);
                var l_元 = l_インデックス % 3 == 0 ? l_ゲノム : l_リード群[l_乱数.Next(l_リード群.Count)];
                if (l_元.Length < l_長さ)
                {
                    continue;
                }

                var l_配列 = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                if (!l_配列.Contains('N'))
                {
                    l_調べる.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
                }
            }

            return (l_リード群, l_調べる, l_全文);
        }

        #endregion
    }
}
