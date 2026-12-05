namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 配列の端か端の近くに、複数の所にある反復の出口があるとき、どこを読めば写しを見分けられるか<br/>
    /// 距離は、端の塩基を 1 とする
    /// </summary>
    /// <param name="A_違う塩基">出口より手前の反復の中で、写しによって違う塩基の距離</param>
    /// <param name="A_入口">反復の手前の、最も近い塩基の距離。見つからなければ int.MaxValue</param>
    internal sealed record 反復の出口(IReadOnlyList<int> A_違う塩基, int A_入口)
    {
        #region 公開メソッド

        /// <summary>
        /// 端へ向かって読んだ範囲が、写しを見分けるか
        /// </summary>
        /// <param name="p_始め">読み始めの塩基の距離</param>
        /// <param name="p_長さ">配列と一致した長さ</param>
        /// <returns></returns>
        public bool Is見分ける(int p_始め, int p_長さ)
        {
            return p_始め >= this.A_入口 || this.A_違う塩基.Any(x => x <= p_始め && x > p_始め - p_長さ);
        }

        #endregion
    }
}
