namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 誤りの裾、単一コピーのゲノム、平均 100 の多コピーのプラスミドを足した k-mer スペクトルを作る
    /// </summary>
    internal static class プラスミドのあるスペクトル
    {
        #region 定数

        /// <summary>
        /// ゲノムサイズ (bp)
        /// </summary>
        public const long C_ゲノムサイズ = 5_000_000L;

        /// <summary>
        /// プラスミドの長さ (bp)
        /// </summary>
        private const long C_プラスミド長 = 5_000L;

        /// <summary>
        /// プラスミドの k-mer の平均の出現回数
        /// </summary>
        private const double C_プラスミドの平均 = 100D;

        /// <summary>
        /// 誤りの k-mer の種類数が、出現回数の何乗に反比例するか
        /// </summary>
        private const double C_誤りの裾の次数 = 3D;

        /// <summary>
        /// 出現回数の上限
        /// </summary>
        private const int C_出現回数の上限 = 300;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ヒストグラムを作る
        /// </summary>
        /// <param name="p_単一コピー平均">単一コピーの k-mer の平均の出現回数</param>
        /// <param name="p_誤りの種類数">1 回だけ出る誤りの k-mer の種類数</param>
        /// <returns>出現回数ごとの k-mer 種類数</returns>
        public static Dictionary<ulong, long> Get_ヒストグラム(double p_単一コピー平均, long p_誤りの種類数)
        {
            var l_ヒストグラム = new Dictionary<ulong, long>();
            for (var l_出現回数 = 1; l_出現回数 <= C_出現回数の上限; l_出現回数++)
            {
                var l_誤り = p_誤りの種類数 / Math.Pow(l_出現回数, C_誤りの裾の次数);
                var l_種類数 = (long)(l_誤り + (C_ゲノムサイズ * Get_ポアソン確率(l_出現回数, p_単一コピー平均)) + (C_プラスミド長 * Get_ポアソン確率(l_出現回数, C_プラスミドの平均)));
                if (l_種類数 > 0L)
                {
                    l_ヒストグラム[(ulong)l_出現回数] = l_種類数;
                }
            }

            return l_ヒストグラム;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ポアソン分布の確率
        /// </summary>
        /// <param name="p_回数">出現回数</param>
        /// <param name="p_平均">分布の平均</param>
        /// <returns>この回数になる確率</returns>
        private static double Get_ポアソン確率(int p_回数, double p_平均)
        {
            var l_対数確率 = (p_回数 * Math.Log(p_平均)) - p_平均;
            for (var l_因子 = 2; l_因子 <= p_回数; l_因子++)
            {
                l_対数確率 -= Math.Log(l_因子);
            }

            return Math.Exp(l_対数確率);
        }

        #endregion
    }
}
