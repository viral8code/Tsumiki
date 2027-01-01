namespace Tsumiki.Utilities
{
    /// <summary>
    /// よく散った 64 bit の値だけを入れる集合 (値の桁をそのまま番地に使い、値だけを 1 本の表に並べる)
    /// </summary>
    internal sealed class 散らした値の集合
    {
        #region 定数

        /// <summary>
        /// 初めの表の大きさ (2 の冪)
        /// </summary>
        private const int C_初めの大きさ = 1 << 12;

        /// <summary>
        /// 表を広げる込み具合の分子 (分母は 4)
        /// </summary>
        private const long C_込み具合の四分数 = 3L;

        #endregion

        #region 内部変数

        /// <summary>
        /// 値の表、空きは 0
        /// </summary>
        private ulong[] _表 = new ulong[C_初めの大きさ];

        /// <summary>
        /// 表に入っている値の数
        /// </summary>
        private long _表の件数;

        /// <summary>
        /// 空きと見分けの付かない 0 が入っているか
        /// </summary>
        private bool _Has零;

        #endregion

        #region プロパティ

        /// <summary>
        /// 入っている値の数
        /// </summary>
        public long A_件数 => this._表の件数 + (this._Has零 ? 1L : 0L);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 値が入っているか
        /// </summary>
        /// <param name="p_値">調べる値</param>
        /// <returns>入っていれば true</returns>
        public bool Has値(ulong p_値)
        {
            return p_値 == 0UL ? this._Has零 : this._表[Get_番地(this._表, p_値)] != 0UL;
        }

        /// <summary>
        /// 値を入れる
        /// </summary>
        /// <param name="p_値">入れる値</param>
        /// <returns>新しく入れたら true、既に入っていれば false</returns>
        public bool Is成功_追加(ulong p_値)
        {
            if (p_値 == 0UL)
            {
                var l_Is初めて = !this._Has零;
                this._Has零 = true;
                return l_Is初めて;
            }

            ref var l_r_置き場 = ref this._表[Get_番地(this._表, p_値)];
            if (l_r_置き場 != 0UL)
            {
                return false;
            }

            l_r_置き場 = p_値;
            if (++this._表の件数 * 4L > this._表.LongLength * C_込み具合の四分数)
            {
                this.V_広げる();
            }

            return true;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 値のある番地か、値を入れる空きの番地を返す
        /// </summary>
        /// <param name="p_表">値の表</param>
        /// <param name="p_値">0 でない値</param>
        /// <returns>番地</returns>
        private static int Get_番地(ulong[] p_表, ulong p_値)
        {
            var l_番地 = (int)p_値 & (p_表.Length - 1);
            while (p_表[l_番地] != 0UL && p_表[l_番地] != p_値)
            {
                l_番地 = (l_番地 + 1) & (p_表.Length - 1);
            }

            return l_番地;
        }

        /// <summary>
        /// 表を倍に広げて入れ直す
        /// </summary>
        private void V_広げる()
        {
            var l_広い表 = new ulong[checked(this._表.Length * 2)];
            foreach (var l_値 in this._表)
            {
                if (l_値 != 0UL)
                {
                    l_広い表[Get_番地(l_広い表, l_値)] = l_値;
                }
            }

            this._表 = l_広い表;
        }

        #endregion
    }
}
