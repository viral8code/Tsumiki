namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 1 つの束の k-mer を数える、開番地法の表 (束ごとに空にして使い回す)
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    internal sealed class 束の表<T>
        where T : unmanaged, IEquatable<T>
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
        /// 鍵
        /// </summary>
        private T[] _鍵群 = new T[C_初めの大きさ];

        /// <summary>
        /// 鍵のハッシュ (広げるときに計算し直さない)
        /// </summary>
        private ulong[] _ハッシュ群 = new ulong[C_初めの大きさ];

        /// <summary>
        /// 出現回数、0 は空き
        /// </summary>
        private uint[] _回数群 = new uint[C_初めの大きさ];

        /// <summary>
        /// 入れた鍵の数
        /// </summary>
        private int _件数;

        #endregion

        #region プロパティ

        /// <summary>
        /// 表の大きさ
        /// </summary>
        public int A_大きさ => this._回数群.Length;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵を数える
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <param name="p_ハッシュ"></param>
        /// <param name="p_回数">足す回数 (1 以上)</param>
        public void V_数える(T p_鍵, ulong p_ハッシュ, uint p_回数 = 1U)
        {
            var l_マスク = this._回数群.Length - 1;
            var l_場所 = (int)p_ハッシュ & l_マスク;
            while (this._回数群[l_場所] != 0U)
            {
                if (this._鍵群[l_場所].Equals(p_鍵))
                {
                    this._回数群[l_場所] += p_回数;
                    return;
                }

                l_場所 = (l_場所 + 1) & l_マスク;
            }

            this._鍵群[l_場所] = p_鍵;
            this._ハッシュ群[l_場所] = p_ハッシュ;
            this._回数群[l_場所] = p_回数;
            if (++this._件数 * 8L > this._回数群.Length * (long)C_広げる割合)
            {
                this.V_広げる();
            }
        }

        /// <summary>
        /// 場所の鍵と出現回数
        /// </summary>
        /// <param name="p_場所"></param>
        /// <returns>空きなら出現回数は 0</returns>
        public (T A_鍵, uint A_回数) Get_項目(int p_場所)
        {
            return (this._鍵群[p_場所], this._回数群[p_場所]);
        }

        /// <summary>
        /// 空にする
        /// </summary>
        public void V_空にする()
        {
            Array.Clear(this._回数群);
            this._件数 = 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表を 2 倍に広げる
        /// </summary>
        private void V_広げる()
        {
            var (l_鍵群, l_ハッシュ群, l_回数群) = (this._鍵群, this._ハッシュ群, this._回数群);
            var l_大きさ = checked(l_回数群.Length * 2);
            (this._鍵群, this._ハッシュ群, this._回数群) = (new T[l_大きさ], new ulong[l_大きさ], new uint[l_大きさ]);
            for (var l_元の場所 = 0; l_元の場所 < l_回数群.Length; l_元の場所++)
            {
                if (l_回数群[l_元の場所] == 0U)
                {
                    continue;
                }

                var l_場所 = (int)l_ハッシュ群[l_元の場所] & (l_大きさ - 1);
                while (this._回数群[l_場所] != 0U)
                {
                    l_場所 = (l_場所 + 1) & (l_大きさ - 1);
                }

                (this._鍵群[l_場所], this._ハッシュ群[l_場所], this._回数群[l_場所]) = (l_鍵群[l_元の場所], l_ハッシュ群[l_元の場所], l_回数群[l_元の場所]);
            }
        }

        #endregion
    }
}
