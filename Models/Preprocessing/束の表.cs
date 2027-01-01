namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 1 つの束の k-mer を数える、開番地法の表 (束ごとに空にして使い回す)
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    internal sealed class 束の表<T>
        where T : unmanaged, I束の鍵<T>
    {
        #region 定数

        /// <summary>
        /// 初めの大きさ (2 の冪)
        /// </summary>
        private const int C_初めの大きさ = 1 << 12;

        /// <summary>
        /// これだけ埋まったら広げる割合の分子 (分母は 8)
        /// </summary>
        private const int C_広げる割合 = 5;

        #endregion

        #region 内部変数

        /// <summary>
        /// 鍵と出現回数 (出現回数が 0 の場所は空き)
        /// </summary>
        private (T A_鍵, uint A_回数)[] _項目群 = new (T A_鍵, uint A_回数)[C_初めの大きさ];

        /// <summary>
        /// 入れた鍵の数
        /// </summary>
        private int _件数;

        #endregion

        #region プロパティ

        /// <summary>
        /// 場所ごとの鍵と出現回数 (出現回数が 0 の場所は空き)
        /// </summary>
        public ReadOnlySpan<(T A_鍵, uint A_回数)> A_項目群 => this._項目群;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵を数える
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <param name="p_ハッシュ"></param>
        /// <param name="p_回数">足す回数 (1 以上)</param>
        public void V_数える(in T p_鍵, ulong p_ハッシュ, uint p_回数 = 1U)
        {
            var l_項目群 = this._項目群;
            var l_場所 = (int)p_ハッシュ & (l_項目群.Length - 1);
            while (l_項目群[l_場所].A_回数 != 0U)
            {
                if (l_項目群[l_場所].A_鍵.Equals(p_鍵))
                {
                    l_項目群[l_場所].A_回数 += p_回数;
                    return;
                }

                l_場所 = (l_場所 + 1) & (l_項目群.Length - 1);
            }

            l_項目群[l_場所] = (p_鍵, p_回数);
            if (++this._件数 * 8L > l_項目群.Length * (long)C_広げる割合)
            {
                this.V_広げる();
            }
        }

        /// <summary>
        /// 空にする
        /// </summary>
        public void V_空にする()
        {
            Array.Clear(this._項目群);
            this._件数 = 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表を 2 倍に広げる
        /// </summary>
        private void V_広げる()
        {
            var l_元の項目群 = this._項目群;
            var l_項目群 = new (T A_鍵, uint A_回数)[checked(l_元の項目群.Length * 2)];
            foreach (ref readonly var l_項目 in l_元の項目群.AsSpan())
            {
                if (l_項目.A_回数 == 0U)
                {
                    continue;
                }

                var l_場所 = (int)l_項目.A_鍵.Get_ハッシュ() & (l_項目群.Length - 1);
                while (l_項目群[l_場所].A_回数 != 0U)
                {
                    l_場所 = (l_場所 + 1) & (l_項目群.Length - 1);
                }

                l_項目群[l_場所] = l_項目;
            }

            this._項目群 = l_項目群;
        }

        #endregion
    }
}
