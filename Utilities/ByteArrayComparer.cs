namespace Tsumiki.Utilities
{
    /// <summary>
    /// バイト列を辞書式順序で比べる比較子
    /// </summary>
    internal class ByteArrayComparer : IComparer<byte[]>
    {
        #region 公開メソッド

        /// <summary>
        /// バイト列を辞書式順序で比べる
        /// </summary>
        /// <param name="p_x">比べるバイト列</param>
        /// <param name="p_y">比べるバイト列</param>
        /// <returns>p_x が小さければ負、大きければ正、等しければ 0</returns>
        public int Compare(byte[]? p_x, byte[]? p_y)
        {
            if (p_x == p_y)
            {
                return 0;
            }

            if (p_x is null)
            {
                return -1;
            }

            if (p_y is null)
            {
                return 1;
            }

            var l_比較長 = Math.Min(p_x.Length, p_y.Length);
            for (var l_位置 = 0; l_位置 < l_比較長; l_位置++)
            {
                if (p_x[l_位置] != p_y[l_位置])
                {
                    return p_x[l_位置].CompareTo(p_y[l_位置]);
                }
            }

            return p_x.Length.CompareTo(p_y.Length);
        }

        #endregion
    }
}
