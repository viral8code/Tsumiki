namespace Tsumiki.Commons
{
    /// <summary>
    /// 中央値・分位点・N50・長さ加重中央値など、複数箇所で必要になる分布の要約統計をまとめる
    /// </summary>
    internal static class StatsUtil
    {
        #region 定数

        /// <summary>
        /// 割合を閾値と比べるときに残す小数の桁数 (double の計算の誤差が出ない桁)
        /// </summary>
        private const int C_割合の桁数 = 15;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 閾値と比べる割合を、double の計算の誤差を丸めて返す
        /// </summary>
        /// <param name="p_値">分子</param>
        /// <param name="p_合計">分母 (0 より大きい)</param>
        /// <returns>割合</returns>
        public static decimal Get_割合(double p_値, double p_合計)
        {
            return decimal.Round((decimal)(p_値 / p_合計), C_割合の桁数);
        }

        /// <summary>
        /// 中央値を返す
        /// </summary>
        /// <param name="p_値一覧">元の値</param>
        /// <returns>中央値、値が無ければ 0</returns>
        public static int Get_中央値(IReadOnlyCollection<int> p_値一覧)
        {
            var l_整列済み = p_値一覧.Order().ToList();
            var l_中央 = l_整列済み.Count >> 1;
            return l_整列済み.Count == 0 ? 0 : l_整列済み.Count % 2 == 0 ? (l_整列済み[l_中央 - 1] + l_整列済み[l_中央]) >> 1 : l_整列済み[l_中央];
        }

        /// <summary>
        /// 中央値を返す
        /// </summary>
        /// <param name="p_値一覧">元の値</param>
        /// <returns>中央値、値が無ければ 0</returns>
        public static double Get_中央値(IReadOnlyCollection<double> p_値一覧)
        {
            var l_整列済み = p_値一覧.Order().ToList();
            var l_中央 = l_整列済み.Count >> 1;
            return l_整列済み.Count == 0 ? 0D : l_整列済み.Count % 2 == 0 ? (l_整列済み[l_中央 - 1] + l_整列済み[l_中央]) / 2D : l_整列済み[l_中央];
        }

        /// <summary>
        /// 整列済みの一覧から分位点の値を取り出す
        /// </summary>
        /// <param name="p_整列済み"></param>
        /// <param name="p_分位"></param>
        /// <returns></returns>
        public static int Get_分位点(IReadOnlyList<int> p_整列済み, double p_分位)
        {
            return p_整列済み[Math.Clamp((int)(p_分位 * (p_整列済み.Count - 1)), 0, p_整列済み.Count - 1)];
        }

        /// <summary>
        /// 長さで重み付けした値の中央値
        /// </summary>
        /// <param name="p_組"></param>
        /// <returns></returns>
        public static double Get_長さ加重中央値(IEnumerable<(long A_長さ, double A_値)> p_組)
        {
            var l_整列済み = p_組.OrderBy(x => x.A_値).ToList();
            var l_総延長 = l_整列済み.Sum(x => x.A_長さ);
            if (l_整列済み.Count == 0 || l_総延長 == 0L)
            {
                return 0D;
            }

            var l_半分 = l_総延長 / 2D;
            var l_累積 = 0L;
            foreach (var (l_長さ, l_値) in l_整列済み)
            {
                l_累積 += l_長さ;
                if (l_累積 >= l_半分)
                {
                    return l_値;
                }
            }

            return l_整列済み[^1].A_値;
        }

        /// <summary>
        /// 長さ一覧から N50/L50 を求める
        /// </summary>
        /// <param name="p_長さ一覧"></param>
        /// <returns></returns>
        public static (long A_N50, int A_L50) Get_N50(IReadOnlyCollection<long> p_長さ一覧)
        {
            if (p_長さ一覧.Count == 0)
            {
                return (0L, 0);
            }

            var l_降順 = p_長さ一覧.OrderByDescending(x => x).ToList();
            var l_半分 = l_降順.Sum() / 2D;
            var l_累積 = 0L;
            for (var l_降順の番号 = 0; l_降順の番号 < l_降順.Count; l_降順の番号++)
            {
                l_累積 += l_降順[l_降順の番号];
                if (l_累積 >= l_半分)
                {
                    return (l_降順[l_降順の番号], l_降順の番号 + 1);
                }
            }

            return (l_降順[^1], l_降順.Count);
        }

        #endregion
    }
}
