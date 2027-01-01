using Tsumiki.Cores.Mapping;

namespace Tsumiki.Cores.Polishing
{
    /// <summary>
    /// 配列の位置ごとに、載ったリードの塩基を数える<br/>
    /// 配列と同じ塩基の続く区間は、両端に足し引きだけを書き、最後に前から足し合わせる
    /// </summary>
    internal sealed class 塩基の得票
    {
        #region 定数

        /// <summary>
        /// 1 つの位置で数える塩基の種類
        /// </summary>
        public const int C_塩基の種類 = 4;

        #endregion

        #region 内部変数

        /// <summary>
        /// 載せる先の配列
        /// </summary>
        private readonly IReadOnlyList<char[]> _配列群;

        /// <summary>
        /// 配列ごとの、位置 × 塩基の票 (まとめる前は、配列と同じ塩基の所に区間の足し引きが入る)
        /// </summary>
        private readonly int[][] _票;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 票を 0 にして作る
        /// </summary>
        /// <param name="p_配列群">載せる先の配列 (まとめるまで書き換えない)</param>
        public 塩基の得票(IReadOnlyList<char[]> p_配列群)
        {
            this._配列群 = p_配列群;
            this._票 = [.. p_配列群.Select(static x => new int[x.Length * C_塩基の種類])];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列と同じ塩基の続く区間に 1 票ずつ足す (同時に呼んでよい)
        /// </summary>
        /// <param name="p_配列番号"></param>
        /// <param name="p_開始">区間の始まり、区間は A・C・G・T だけ</param>
        /// <param name="p_終了">区間の終わり (含まない)</param>
        public void V_足す_区間(int p_配列番号, int p_開始, int p_終了)
        {
            var l_配列 = this._配列群[p_配列番号];
            var l_票 = this._票[p_配列番号];
            _ = Interlocked.Increment(ref l_票[(p_開始 * C_塩基の種類) + 塩基の詰め替え.Get_値(l_配列[p_開始])]);
            if (p_終了 < l_配列.Length && 塩基の詰め替え.Get_値(l_配列[p_終了]) is not 塩基の詰め替え.C_無効な値 and var l_次の塩基)
            {
                _ = Interlocked.Decrement(ref l_票[(p_終了 * C_塩基の種類) + l_次の塩基]);
            }
        }

        /// <summary>
        /// 配列と違う塩基に 1 票足す (同時に呼んでよい)
        /// </summary>
        /// <param name="p_配列番号"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_塩基">種に詰める値</param>
        public void V_足す_塩基(int p_配列番号, int p_位置, byte p_塩基)
        {
            _ = Interlocked.Increment(ref this._票[p_配列番号][(p_位置 * C_塩基の種類) + p_塩基]);
        }

        /// <summary>
        /// 区間の足し引きを足し合わせて、位置ごとの票にする (足し終えてから 1 回だけ呼ぶ)
        /// </summary>
        /// <returns>配列ごとの、位置 × 塩基の票</returns>
        public int[][] Get_まとめた票()
        {
            for (var l_配列番号 = 0; l_配列番号 < this._配列群.Count; l_配列番号++)
            {
                var l_配列 = this._配列群[l_配列番号];
                var l_票 = this._票[l_配列番号];
                var l_累積 = 0;
                for (var l_位置 = 0; l_位置 < l_配列.Length; l_位置++)
                {
                    var l_塩基 = 塩基の詰め替え.Get_値(l_配列[l_位置]);
                    if (l_塩基 == 塩基の詰め替え.C_無効な値)
                    {
                        l_累積 = 0;
                        continue;
                    }

                    l_累積 += l_票[(l_位置 * C_塩基の種類) + l_塩基];
                    l_票[(l_位置 * C_塩基の種類) + l_塩基] = l_累積;
                }
            }

            return this._票;
        }

        #endregion
    }
}
