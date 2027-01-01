namespace Tsumiki.Models.UnitigBuilding
{
    /// <summary>
    /// 開始点から walk した unitig と、その両端の開始点
    /// </summary>
    /// <param name="p_塩基列">塩基 ID 列</param>
    /// <param name="p_平均カバレッジ">k-mer の出現回数の平均</param>
    /// <param name="p_開始点">この向きの開始点 (件の番号の 2 倍、逆相補の向きなら + 1)</param>
    /// <param name="p_反対の開始点">逆相補の向きで同じ unitig になる開始点、無ければ C_無し</param>
    internal sealed class 走査済みUnitig(byte[] p_塩基列, double p_平均カバレッジ, int p_開始点, int p_反対の開始点)
    {
        #region 定数

        /// <summary>
        /// 反対の開始点が無いことを表す値
        /// </summary>
        public const int C_無し = -1;

        #endregion

        #region プロパティ

        /// <summary>
        /// 塩基 ID 列
        /// </summary>
        public byte[] A_塩基列 => p_塩基列;

        /// <summary>
        /// k-mer の出現回数の平均
        /// </summary>
        public double A_平均カバレッジ => p_平均カバレッジ;

        /// <summary>
        /// この向きの開始点
        /// </summary>
        public int A_開始点 => p_開始点;

        /// <summary>
        /// 逆相補の向きで同じ unitig になる開始点、無ければ C_無し
        /// </summary>
        public int A_反対の開始点 => p_反対の開始点;

        /// <summary>
        /// walk したあとに、この unitig の k-mer を外したか
        /// </summary>
        public bool A_Is外した { get; set; }

        #endregion
    }
}
