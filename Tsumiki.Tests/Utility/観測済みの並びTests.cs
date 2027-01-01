using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 観測済みの並び の、検証器へ直接渡した場合との一致
    /// </summary>
    public class 観測済みの並びTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// r-mer の長さ
        /// </summary>
        private const int C_r長 = 41;

        #endregion

        #region 内部変数

        /// <summary>
        /// リードを置くディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Directory.CreateTempSubdirectory("tsumiki_observed_tests_").FullName;

        #endregion

        #region テスト

        /// <summary>
        /// 前の分と少しずつ違う配列でも、全部を検証器で調べたときと同じ範囲になる
        /// </summary>
        [Fact]
        public void 前の分を使っても検証器へ直接渡した場合と同じ範囲になる()
        {
            var l_乱数 = new Random(7);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 4000).Select(_ => "ACGT"[l_乱数.Next(4)]));
            var l_パス = Path.Combine(this._作業ディレクトリ, "reads.fq");
            File.WriteAllText(l_パス, string.Concat(Enumerable.Range(0, 60).Select(x => l_ゲノム.Substring(l_乱数.Next(3850), 150)).Select(static (x, i) => $"@r{i}\n{x}\n+\n{new string('I', x.Length)}\n")));
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス], C_r長);
            ulong[] l_作業域 = [];
            string[] l_前の配列群 = [l_ゲノム[..1500], l_ゲノム[1400..3900]];
            var l_前の分 = 既知の並び.Get_作成([.. l_前の配列群.Select(x => (x, 観測済みの並び.Get_答え(x.Length, C_r長, Get_直接(l_検証器, x))))], C_r長);
            foreach (var l_変える数 in new[] { 0, 1, 5, 40 })
            {
                var l_塩基群 = l_ゲノム.ToCharArray();
                for (var l_回 = 0; l_回 < l_変える数; l_回++)
                {
                    l_塩基群[l_乱数.Next(l_塩基群.Length)] = "ACGTN"[l_乱数.Next(5)];
                }

                var l_配列 = new string(l_塩基群);
                foreach (var l_向き in new[] { l_配列, Commons.Util.V_逆相補_曖昧塩基あり(l_配列), l_配列[..C_r長], l_配列[..(C_r長 - 1)] })
                {
                    var l_期待 = Get_直接(l_検証器, l_向き);

                    Assert.Equal(l_期待, 観測済みの並び.Get_未観測の連続範囲(l_向き, l_検証器, l_前の分, C_r長, ref l_作業域));
                    Assert.Equal(l_期待, 観測済みの並び.Get_未観測の連続範囲(l_向き, l_検証器, null, C_r長, ref l_作業域));
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 作業ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, recursive: true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 検証器だけで調べた範囲
        /// </summary>
        /// <param name="p_検証器">検証器</param>
        /// <param name="p_配列">配列</param>
        /// <returns>範囲</returns>
        private static List<(int A_開始, int A_終了)> Get_直接(RepeatRMerVerifier p_検証器, string p_配列)
        {
            List<(int A_開始, int A_終了)> l_範囲 = [];
            p_検証器.V_収集_未観測の連続範囲(p_配列, 1, l_範囲);
            return l_範囲;
        }

        #endregion
    }
}
