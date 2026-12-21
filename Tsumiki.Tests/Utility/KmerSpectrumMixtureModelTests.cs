using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// k-mer スペクトルの 2 成分混合モデル (誤り=幾何分布、真の k-mer=単一コピー平均の整数倍に山を持つ負の二項混合) の EM 推定を、理論分布そのものから作ったヒストグラムで固定する
    /// </summary>
    public class KmerSpectrumMixtureModelTests
    {
        #region 定数

        /// <summary>
        /// 真のλ
        /// </summary>
        private const double C_真のλ = 30.0D;

        /// <summary>
        /// 真の誤り平均
        /// </summary>
        private const double C_真の誤り平均 = 3.0D;

        /// <summary>
        /// 真の誤り混合比
        /// </summary>
        private const double C_真の誤り混合比 = 0.35D;

        /// <summary>
        /// 低カバレッジの真のλ
        /// </summary>
        private const double C_低カバレッジの真のλ = 12.0D;

        /// <summary>
        /// 低カバレッジの真の誤り平均
        /// </summary>
        private const double C_低カバレッジの真の誤り平均 = 2.0D;

        /// <summary>
        /// 低カバレッジの真の誤り混合比
        /// </summary>
        private const double C_低カバレッジの真の誤り混合比 = 0.5D;

        /// <summary>
        /// 過分散の真のλ
        /// </summary>
        private const double C_過分散の真のλ = 120.0D;

        /// <summary>
        /// 真の過分散
        /// </summary>
        private const double C_真の過分散 = 8.0D;

        /// <summary>
        /// 反復配列
        /// </summary>
        private const double C_反復配列 = 0.15D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 事後誤り確率が観測域で再上昇したら信頼下限を unknown にする
        /// </summary>
        [Fact]
        public void V_事後誤り確率が観測域で再上昇したら信頼下限をunknownにする()
        {
            var l_事後 = new[]
            {
                0.9D,
                0.4D,
                0.2D,
                0.7D
            };
            var l_頻度 = new[]
            {
                100D,
                80D,
                10D,
                1D
            };
            Assert.Equal(ulong.MaxValue, KmerSpectrumMixtureModel.Get_単調な信頼下限(l_事後, l_頻度, 2UL));
            Assert.Equal(2UL, KmerSpectrumMixtureModel.Get_単調な信頼下限(l_事後, new[] { 100D, 80D, 10D, 0D }, 2UL));
        }

        /// <summary>
        /// 空のヒストグラムでは null を返す
        /// </summary>
        [Fact]
        public void V_空のヒストグラムではnullを返す()
        {
            Assert.Null(KmerSpectrumMixtureModel.Get_解析結果(new Dictionary<ulong, long>()));
        }

        /// <summary>
        /// 走査範囲が狭すぎる場合は null を返す
        /// </summary>
        [Fact]
        public void V_走査範囲が狭すぎる場合はnullを返す()
        {
            Dictionary<ulong, long> l_ヒストグラム = new()
            {
                [1UL] = 100L,
                [2UL] = 50L,
                [5UL] = 200L
            };
            Assert.Null(KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム));
        }

        /// <summary>
        /// 理論混合分布から、単一コピー平均を復元できる
        /// </summary>
        [Fact]
        public void V_理論混合分布から単一コピー平均を復元できる()
        {
            var l_コピー数別混合比 = Get_コピー数別混合比_単一コピー優勢();
            var l_ヒストグラム = Get_理論ヒストグラム(C_真のλ, C_真の誤り混合比, C_真の誤り平均, l_コピー数別混合比, p_上限: 300, p_総数: 1_000_000L);
            var l_結果 = KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム);
            Assert.NotNull(l_結果);
            Assert.InRange(l_結果!.A_単一コピー平均, C_真のλ - 2D, C_真のλ + 2D);
            Assert.InRange((double)l_結果.A_カットオフ, 1D, C_真のλ);
            Assert.True(l_結果.A_信頼下限 >= l_結果.A_カットオフ);
        }

        /// <summary>
        /// 低カバレッジ気味 (単一コピー平均が誤り成分の平均に近い) でも、谷が視認できるかどうかに関わらずモデルが分離できることを確かめる
        /// </summary>
        [Fact]
        public void V_低カバレッジでも成分を分離できる()
        {
            var l_コピー数別混合比 = Get_コピー数別混合比_単一コピー優勢();
            var l_ヒストグラム = Get_理論ヒストグラム(C_低カバレッジの真のλ, C_低カバレッジの真の誤り混合比, C_低カバレッジの真の誤り平均, l_コピー数別混合比, p_上限: 150, p_総数: 500_000L);
            var l_結果 = KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム);
            Assert.NotNull(l_結果);
            Assert.InRange(l_結果!.A_単一コピー平均, C_低カバレッジの真のλ - 2D, C_低カバレッジの真のλ + 2D);
        }

        /// <summary>
        /// 浅いデータでは、多コピーのプラスミドだけを残す当てはめを採らない (採るなら、2 回以上出る k-mer の過半数を残す)
        /// </summary>
        /// <param name="p_単一コピー平均">単一コピーの k-mer の平均の出現回数</param>
        [Theory]
        [InlineData(2D)]
        [InlineData(3.5D)]
        [InlineData(5D)]
        public void V_浅いデータで多コピーの配列だけを残す当てはめを採らない(double p_単一コピー平均)
        {
            var l_ヒストグラム = プラスミドのあるスペクトル.Get_ヒストグラム(p_単一コピー平均, 4_000_000L);
            var l_カットオフ = KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム)?.A_カットオフ ?? KmerHistogram.C_推奨カットオフの下限;
            var l_残る延べ数 = l_ヒストグラム.Where(x => x.Key >= l_カットオフ).Sum(x => (long)x.Key * x.Value);
            Assert.True(l_残る延べ数 * 2L >= l_ヒストグラム.Where(x => x.Key >= 2UL).Sum(x => (long)x.Key * x.Value), $"カットオフ {l_カットオフ}");
        }

        /// <summary>
        /// 過半数の判定は、出現回数 1 を分母に入れず、延べ数 (出現回数 × 種類数) で数える<br/>
        /// 2 回以上の延べ数は 2×10 + 3×10 + 10×5 = 100 で、3 以上は 80、4 以上はちょうど 50、11 以上は 0
        /// </summary>
        /// <param name="p_カットオフ"></param>
        /// <param name="p_期待"></param>
        [Theory]
        [InlineData(2UL, true)]
        [InlineData(3UL, true)]
        [InlineData(4UL, true)]
        [InlineData(11UL, false)]
        public void V_カットオフ以上が過半数を占めるかを延べ数で数える(ulong p_カットオフ, bool p_期待)
        {
            Assert.Equal(p_期待, KmerSpectrumMixtureModel.Is過半数を残す([1D, 2D, 3D, 10D], [1_000D, 10D, 10D, 5D], p_カットオフ));
        }

        /// <summary>
        /// 過分散のある理論混合分布から、単一コピー平均を復元できる
        /// </summary>
        [Fact]
        public void V_過分散のある分布から単一コピー平均を復元できる()
        {
            var l_ヒストグラム = Get_理論ヒストグラム_負の二項(C_過分散の真のλ, C_真の過分散, p_誤り混合比: 0.4D, p_誤り平均: 2.0D, Get_コピー数別混合比_単一コピー優勢(), p_上限: 900, p_総数: 5_000_000L);
            var l_結果 = KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム);
            Assert.NotNull(l_結果);
            Assert.InRange(l_結果!.A_単一コピー平均, C_過分散の真のλ * 0.8D, C_過分散の真のλ * 1.25D);
        }

        /// <summary>
        /// 山の帯 (0.6〜2.5 倍) に入る試行があれば、帯の中で尤度が最大のものを採る
        /// </summary>
        [Fact]
        public void Get_採用する試行_帯に入る試行があれば帯の中の最良を採る()
        {
            ヒストグラム試行結果?[] l_試行群 = [Get_試行(9D, -200D), Get_試行(279D, -100D), Get_試行(15D, -150D), null];
            Assert.Equal(15D, KmerSpectrumMixtureModel.Get_採用する試行(l_試行群, 9UL)!.Value.A_λ);
        }

        /// <summary>
        /// 帯に入る試行が無く、尤度が最大の試行の平均が帯より上なら採らない
        /// </summary>
        [Fact]
        public void Get_採用する試行_帯に入らず最良が帯より上なら採らない()
        {
            ヒストグラム試行結果?[] l_試行群 = [Get_試行(279D, -100D), Get_試行(40D, -150D)];
            Assert.Null(KmerSpectrumMixtureModel.Get_採用する試行(l_試行群, 9UL));
        }

        /// <summary>
        /// 帯に入る試行が無く、尤度が最大の試行の平均が帯より下なら、その試行を採る
        /// </summary>
        [Fact]
        public void Get_採用する試行_帯に入らず最良が帯より下ならその試行を採る()
        {
            ヒストグラム試行結果?[] l_試行群 = [Get_試行(20D, -100D), Get_試行(300D, -150D)];
            Assert.Equal(20D, KmerSpectrumMixtureModel.Get_採用する試行(l_試行群, 100UL)!.Value.A_λ);
        }

        /// <summary>
        /// 山が分からなければ、尤度が最大の試行を採る
        /// </summary>
        [Fact]
        public void Get_採用する試行_山が分からなければ尤度が最大の試行を採る()
        {
            ヒストグラム試行結果?[] l_試行群 = [Get_試行(279D, -100D), Get_試行(9D, -200D)];
            Assert.Equal(279D, KmerSpectrumMixtureModel.Get_採用する試行(l_試行群, null)!.Value.A_λ);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 単一コピー平均と対数尤度だけを決めた試行の結果を作る
        /// </summary>
        /// <param name="p_λ">単一コピー平均</param>
        /// <param name="p_対数尤度">対数尤度</param>
        /// <returns>試行の結果</returns>
        private static ヒストグラム試行結果 Get_試行(double p_λ, double p_対数尤度)
        {
            return new ヒストグラム試行結果(p_λ, A_誤り平均: 1.5D, A_誤り混合比: 0.5D, A_コピー数減衰率: 0.3D, A_過分散: 50D, p_対数尤度, A_反復回数: 10);
        }

        /// <summary>
        /// 負の二項分布の確率を返す
        /// </summary>
        /// <param name="p_出現回数">出現回数</param>
        /// <param name="p_μ">分布の平均</param>
        /// <param name="p_過分散">大きいほどポアソン分布に近い</param>
        /// <returns>確率</returns>
        private static double Get_負の二項確率(double p_出現回数, double p_μ, double p_過分散)
        {
            var l_和 = p_過分散 + p_μ;
            var l_log確率 = SpecialFunctions.Get_対数ガンマ(p_出現回数 + p_過分散) - SpecialFunctions.Get_対数ガンマ(p_過分散) - SpecialFunctions.Get_対数ガンマ(p_出現回数 + 1D) + (p_過分散 * Math.Log(p_過分散 / l_和)) + (p_出現回数 * Math.Log(p_μ / l_和));
            return Math.Exp(l_log確率);
        }

        /// <summary>
        /// 単一コピー成分を負の二項分布にした理論混合分布から、その通りのヒストグラムを作る
        /// </summary>
        /// <param name="p_λ"></param>
        /// <param name="p_過分散"></param>
        /// <param name="p_誤り混合比"></param>
        /// <param name="p_誤り平均"></param>
        /// <param name="p_コピー数別混合比"></param>
        /// <param name="p_上限"></param>
        /// <param name="p_総数"></param>
        /// <returns></returns>
        private static Dictionary<ulong, long> Get_理論ヒストグラム_負の二項(double p_λ, double p_過分散, double p_誤り混合比, double p_誤り平均, double[] p_コピー数別混合比, int p_上限, long p_総数)
        {
            Dictionary<ulong, long> l_ヒストグラム = [];
            for (var l_インデックス = 1UL; l_インデックス <= (ulong)p_上限; l_インデックス++)
            {
                var l_確率 = p_誤り混合比 * Get_幾何分布確率(l_インデックス, p_誤り平均);
                for (var l_コピー数別混合比の番号 = 1; l_コピー数別混合比の番号 <= p_コピー数別混合比.Length; l_コピー数別混合比の番号++)
                {
                    l_確率 += (1D - p_誤り混合比) * p_コピー数別混合比[l_コピー数別混合比の番号 - 1] * Get_負の二項確率(l_インデックス, l_コピー数別混合比の番号 * p_λ, p_過分散);
                }

                l_ヒストグラム[l_インデックス] = (long)Math.Round(l_確率 * p_総数);
            }

            return l_ヒストグラム;
        }

        /// <summary>
        /// 幾何分布の確率を返す
        /// </summary>
        /// <param name="p_出現回数">出現回数</param>
        /// <param name="p_平均">分布の平均</param>
        /// <returns>確率</returns>
        private static double Get_幾何分布確率(double p_出現回数, double p_平均)
        {
            var l_p = 1.0D / p_平均;
            return Math.Pow(1D - l_p, p_出現回数 - 1D) * l_p;
        }

        /// <summary>
        /// ポアソン分布の確率を返す
        /// </summary>
        /// <param name="p_出現回数">出現回数</param>
        /// <param name="p_μ">分布の平均</param>
        /// <returns>確率</returns>
        private static double Get_ポアソン確率(double p_出現回数, double p_μ)
        {
            var l_log階乗 = 0.0D;
            for (var l_出現回数の番号 = 2; l_出現回数の番号 <= p_出現回数; l_出現回数の番号++)
            {
                l_log階乗 += Math.Log(l_出現回数の番号);
            }

            return Math.Exp(-p_μ + p_出現回数 * Math.Log(p_μ) - l_log階乗);
        }

        /// <summary>
        /// 指定したパラメータ通りの理論混合分布から、その通りのヒストグラムを作る (サンプリングはしない
        /// </summary>
        /// <param name="p_λ"></param>
        /// <param name="p_誤り混合比"></param>
        /// <param name="p_誤り平均"></param>
        /// <param name="p_コピー数別混合比"></param>
        /// <param name="p_上限"></param>
        /// <param name="p_総数"></param>
        /// <returns></returns>
        private static Dictionary<ulong, long> Get_理論ヒストグラム(double p_λ, double p_誤り混合比, double p_誤り平均, double[] p_コピー数別混合比, int p_上限, long p_総数)
        {
            Dictionary<ulong, long> l_ヒストグラム = [];
            for (var l_インデックス = 1UL; l_インデックス <= (ulong)p_上限; l_インデックス++)
            {
                var l_確率 = p_誤り混合比 * Get_幾何分布確率(l_インデックス, p_誤り平均);
                for (var l_コピー数別混合比の番号 = 1; l_コピー数別混合比の番号 <= p_コピー数別混合比.Length; l_コピー数別混合比の番号++)
                {
                    l_確率 += (1D - p_誤り混合比) * p_コピー数別混合比[l_コピー数別混合比の番号 - 1] * Get_ポアソン確率(l_インデックス, l_コピー数別混合比の番号 * p_λ);
                }

                l_ヒストグラム[l_インデックス] = (long)Math.Round(l_確率 * p_総数);
            }

            return l_ヒストグラム;
        }

        /// <summary>
        /// 単一コピーが優勢なコピー数ごとの混合比を返す
        /// </summary>
        /// <returns>コピー数ごとの混合比</returns>
        private static double[] Get_コピー数別混合比_単一コピー優勢()
        {
            var l_比 = new double[10];
            var l_合計 = 0.0D;
            for (var l_インデックス = 0; l_インデックス < 10; l_インデックス++)
            {
                l_比[l_インデックス] = Math.Pow(C_反復配列, l_インデックス);
                l_合計 += l_比[l_インデックス];
            }

            for (var l_インデックス = 0; l_インデックス < 10; l_インデックス++)
            {
                l_比[l_インデックス] /= l_合計;
            }

            return l_比;
        }

        #endregion
    }
}
