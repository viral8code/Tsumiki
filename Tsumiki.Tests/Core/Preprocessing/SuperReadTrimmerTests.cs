using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 合成リードを新しい部分だけに切り詰めても、引き継ぎの結果が変わらないことを確かめる
    /// </summary>
    public class SuperReadTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_trimmer_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 合成リードを作った k
        /// </summary>
        private const int C_前k長 = 21;

        /// <summary>
        /// 手で確かめるときの最も短い k
        /// </summary>
        private const int C_最短k長 = 25;

        /// <summary>
        /// 手で確かめるときの最も長い k
        /// </summary>
        private const int C_最長k長 = 45;

        /// <summary>
        /// 登録を残す最小の回数
        /// </summary>
        private const ulong C_カットオフ = 2UL;

        /// <summary>
        /// 塩基の文字
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_一時ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }
        }

        /// <summary>
        /// 丸ごと含まれるものは向きによらず残らず、端だけが新しいものは新しい窓の範囲だけが残る
        /// </summary>
        [Fact]
        public void V_含まれるものは残さず新しい端だけを残す()
        {
            var l_配列 = Get_乱数列(new Random(1), 230);
            var l_短縮器 = new SuperReadTrimmer(C_最短k長, C_最長k長);
            Assert.Equal([l_配列[..200]], Get_残る配列(l_短縮器, Get_合成リード(l_配列[..200])));
            Assert.True(l_短縮器.Isすべて既出(l_短縮器.Get_窓の値(l_配列[20..150])));
            Assert.Empty(Get_残る配列(l_短縮器, Get_合成リード(l_配列[20..150])));
            Assert.Empty(Get_残る配列(l_短縮器, Get_合成リード(Util.V_逆相補(l_配列[20..150]))));
            Assert.False(l_短縮器.Isすべて既出(l_短縮器.Get_窓の値(l_配列[100..210])));
            Assert.Equal([l_配列[(200 - C_最長k長 + 1)..210]], Get_残る配列(l_短縮器, Get_合成リード(l_配列[100..210])));
        }

        /// <summary>
        /// 深さ 0 の窓と読まれていない範囲で区切り、最も短い k に満たない切れ端は捨て、最も長い k に満たないものはそのまま残す
        /// </summary>
        [Fact]
        public void V_引き継がれない所で区切る()
        {
            var l_配列 = Get_乱数列(new Random(2), 200);
            var l_深さ0あり = Get_合成リード(l_配列);
            l_深さ0あり.A_カバレッジ[60] = 0;
            Assert.Equal([l_配列[..80], l_配列[61..]], Get_残る配列(new SuperReadTrimmer(C_最短k長, C_最長k長), l_深さ0あり));

            var l_印あり = Get_合成リード(l_配列) with
            {
                A_未観測の連続範囲 = [(50, 60)]
            };
            Assert.Equal([l_配列[..50], l_配列[(60 + KmerCarryOver.C_持ち越し検証のr長)..]], Get_残る配列(new SuperReadTrimmer(C_最短k長, C_最長k長), l_印あり));

            var l_短い端 = Get_合成リード(l_配列);
            l_短い端.A_カバレッジ[3] = 0;
            l_短い端.A_カバレッジ[14] = 0;
            Assert.Equal([l_配列[4..34], l_配列[15..]], Get_残る配列(new SuperReadTrimmer(C_最短k長, C_最長k長), l_短い端));
        }

        /// <summary>
        /// 読み誤り、読まれていない範囲、反復、逆向きの混ざる合成リードで、後のどの k でも、足される k-mer と深さと順番が切り詰める前と同じ
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        [Theory]
        [InlineData(11)]
        [InlineData(12)]
        [InlineData(13)]
        public void V_引き継ぎの結果が変わらない(int p_種)
        {
            var l_乱数 = new Random(p_種);
            int[] l_k群 = [25, 33, 61, 101, 151];
            var l_反復 = Get_乱数列(l_乱数, 260);
            var l_ゲノム = string.Concat(Get_乱数列(l_乱数, 700), l_反復, Get_乱数列(l_乱数, 500), Util.V_逆相補(l_反復), Get_乱数列(l_乱数, 600), l_反復);
            Dictionary<string, int> l_深さ = [];
            for (var l_位置 = 0; l_位置 + C_前k長 <= l_ゲノム.Length; l_位置++)
            {
                l_深さ[Get_正規形(l_ゲノム.Substring(l_位置, C_前k長))] = l_乱数.Next(1, 60);
            }

            List<引き継ぎ配列> l_合成リード群 = [.. Enumerable.Range(0, 300).Select(_ => Get_乱数の合成リード(l_乱数, l_ゲノム, l_深さ))];
            var l_短縮器 = new SuperReadTrimmer(l_k群.Min(), l_k群.Max());
            List<引き継ぎ配列> l_部分群 = [.. l_合成リード群.SelectMany(x => l_短縮器.Get_新しい部分(x, l_短縮器.Get_窓の値(x.A_配列)))];
            Assert.True(l_部分群.Sum(x => x.A_配列.Length) < l_合成リード群.Sum(x => x.A_配列.Length) / 2);
            foreach (var l_k長 in l_k群)
            {
                var l_期待 = this.Get_引き継ぎの結果(l_合成リード群, l_k長, l_ゲノム[..400]);
                Assert.True(l_期待.Count > 400 - l_k長 + 1);
                Assert.Equal(l_期待, this.Get_引き継ぎの結果(l_部分群, l_k長, l_ゲノム[..400]));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 既に k-mer のある集合へ引き継いだあとの、k-mer と深さの並び
        /// </summary>
        /// <param name="p_引き継ぎ">引き継ぐ配列</param>
        /// <param name="p_k長">足す先の k</param>
        /// <param name="p_登録済み">先に登録しておく配列</param>
        /// <returns></returns>
        private List<string> Get_引き継ぎの結果(List<引き継ぎ配列> p_引き継ぎ, int p_k長, string p_登録済み)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 2
            };
            var l_作業 = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(l_作業);
            using var l_索引 = new TrustedKmerIndex(l_作業, p_k長);
            var l_塩基列 = p_登録済み.Select(Util.Get_塩基ID).ToArray();
            for (var l_位置 = 0; l_位置 + p_k長 <= l_塩基列.Length; l_位置++)
            {
                l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
                l_索引.V_登録(l_塩基列.AsSpan(l_位置, p_k長));
            }

            _ = l_索引.V_カットオフ(C_カットオフ);
            _ = KmerCarryOver.V_引き継ぎ(p_引き継ぎ, l_索引, p_k長, 160, p_小分けの窓数: 2_000);
            return [.. l_索引.Get_信頼kmer一覧().Select(x => $"{string.Concat(x)} {l_索引.Get_カバレッジ(x)}")];
        }

        /// <summary>
        /// ゲノムから切り出し、一部に読み誤りと印を入れ、半分を逆向きにした合成リード
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_ゲノム">もとの配列</param>
        /// <param name="p_深さ">前の k の k-mer の深さ (正規形から引く)</param>
        /// <returns></returns>
        private static 引き継ぎ配列 Get_乱数の合成リード(Random p_乱数, string p_ゲノム, Dictionary<string, int> p_深さ)
        {
            var l_長さ = p_乱数.Next(60, 420);
            var l_塩基 = p_ゲノム.Substring(p_乱数.Next(p_ゲノム.Length - l_長さ), l_長さ).ToCharArray();
            if (p_乱数.Next(3) == 0)
            {
                l_塩基[p_乱数.Next(l_長さ)] = C_塩基[p_乱数.Next(4)];
            }

            var l_配列 = p_乱数.Next(2) == 0 ? new string(l_塩基) : Util.V_逆相補(new string(l_塩基));
            var l_カバレッジ = Enumerable.Range(0, l_長さ - C_前k長 + 1).Select(x => p_深さ.GetValueOrDefault(Get_正規形(l_配列.Substring(x, C_前k長)))).ToArray();
            var l_開始 = p_乱数.Next(l_長さ - KmerCarryOver.C_持ち越し検証のr長);
            var l_終了 = Math.Min(l_長さ - KmerCarryOver.C_持ち越し検証のr長, l_開始 + p_乱数.Next(20));
            return new 引き継ぎ配列(l_配列, l_カバレッジ, C_前k長, A_未観測の連続範囲: p_乱数.Next(8) == 0 ? [(l_開始, l_終了)] : null);
        }

        /// <summary>
        /// 深さがどこも同じ合成リード
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns></returns>
        private static 引き継ぎ配列 Get_合成リード(string p_配列)
        {
            return new 引き継ぎ配列(p_配列, [.. Enumerable.Repeat(30, p_配列.Length - C_前k長 + 1)], C_前k長);
        }

        /// <summary>
        /// 切り詰めて残った部分の配列 (カバレッジの長さも確かめる)
        /// </summary>
        /// <param name="p_短縮器">短縮器</param>
        /// <param name="p_合成リード">合成リード</param>
        /// <returns></returns>
        private static List<string> Get_残る配列(SuperReadTrimmer p_短縮器, 引き継ぎ配列 p_合成リード)
        {
            List<引き継ぎ配列> l_部分群 = [.. p_短縮器.Get_新しい部分(p_合成リード, p_短縮器.Get_窓の値(p_合成リード.A_配列))];
            Assert.All(l_部分群, x => Assert.Equal(x.A_配列.Length - C_前k長 + 1, x.A_カバレッジ.Length));
            return [.. l_部分群.Select(x => x.A_配列)];
        }

        /// <summary>
        /// 向きによらない表し方
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns></returns>
        private static string Get_正規形(string p_配列)
        {
            var l_逆相補 = Util.V_逆相補(p_配列);
            return string.CompareOrdinal(p_配列, l_逆相補) <= 0 ? p_配列 : l_逆相補;
        }

        /// <summary>
        /// 乱数の配列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns></returns>
        private static string Get_乱数列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => C_塩基[p_乱数.Next(4)])]);
        }

        #endregion
    }
}
