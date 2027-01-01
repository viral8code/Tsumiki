namespace Tsumiki.Utilities
{
    /// <summary>
    /// 使い終えた作業領域を、段の切れ目で OS へ返す
    /// </summary>
    internal static class メモリの返却
    {
        #region 公開メソッド

        /// <summary>
        /// 使われていない領域をすべて回収し、確保したままの分も OS へ返す<br/>
        /// 生きている物が少ない所で呼ぶ (多い所では、詰め直す手間がかかる)
        /// </summary>
        public static void V_返す()
        {
            GC.Collect(GC.MaxGeneration, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        }

        #endregion
    }
}
