namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 渡った形の 1 塩基を、置いたリードがどう支えるか (ConfidentBaseFiller)
    /// </summary>
    /// <param name="A_同じ数">同じ塩基のリードの数</param>
    /// <param name="A_確かに同じ数">そのうち品質の高い塩基のリードの数</param>
    /// <param name="A_確かに違う数">違う塩基で、品質の高いリードの数</param>
    internal readonly record struct 塩基の支え(int A_同じ数, int A_確かに同じ数, int A_確かに違う数)
    {
        #region 公開メソッド

        /// <summary>
        /// リード 1 本を足した支え
        /// </summary>
        /// <param name="p_Is同じ">形と同じ塩基か</param>
        /// <param name="p_Is確か">品質が高いか</param>
        /// <returns></returns>
        public 塩基の支え Get_足した(bool p_Is同じ, bool p_Is確か)
        {
            return p_Is同じ ? new 塩基の支え(this.A_同じ数 + 1, this.A_確かに同じ数 + (p_Is確か ? 1 : 0), this.A_確かに違う数) : p_Is確か ? this with
            {
                A_確かに違う数 = this.A_確かに違う数 + 1
            } : this;
        }

        /// <summary>
        /// 塩基を書いてよいか
        /// </summary>
        /// <param name="p_品質を見ない本数">品質が低くても確かとみなす、同じ塩基のリードの数</param>
        /// <returns>同じ塩基のリードが十分にあり、確かに違うリードが無いか、確かに同じリードより少なければ true</returns>
        public bool Is書ける(int p_品質を見ない本数)
        {
            return (this.A_同じ数 >= p_品質を見ない本数 || this.A_確かに同じ数 >= 1) && (this.A_確かに違う数 == 0 || this.A_確かに同じ数 > this.A_確かに違う数);
        }

        #endregion
    }
}
