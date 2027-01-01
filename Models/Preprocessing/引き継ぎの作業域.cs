namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 引き継ぎ配列から未登録の k-mer を集めるときに、スレッドごとに使い回す領域
    /// </summary>
    internal sealed class 引き継ぎの作業域
    {
        #region プロパティ

        /// <summary>
        /// 窓ごとの最小カバレッジ
        /// </summary>
        public int[] A_最小値列 { get; set; } = [];

        /// <summary>
        /// 最小値を求める待ち行列
        /// </summary>
        public int[] A_待ち行列 { get; set; } = [];

        /// <summary>
        /// 2 bit に詰めた配列
        /// </summary>
        public ulong[] A_詰めた配列 { get; set; } = [];

        #endregion
    }
}
