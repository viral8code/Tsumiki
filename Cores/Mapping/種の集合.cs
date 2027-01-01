namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// リードがどれか 1 つでも含むかを調べる、種の集合
    /// </summary>
    internal sealed class 種の集合
    {
        #region 定数

        /// <summary>
        /// 種を混ぜる奇数の乗数
        /// </summary>
        private const ulong C_混ぜる乗数 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// ふるいの、種 1 つあたりの桁の数の目安
        /// </summary>
        private const int C_種あたりの桁 = 16;

        /// <summary>
        /// ふるいの桁の数の下限
        /// </summary>
        private const int C_ふるいの下限 = 1_024;

        /// <summary>
        /// ふるいの桁の数の上限
        /// </summary>
        private const int C_ふるいの上限 = 1 << 26;

        #endregion

        #region 内部変数

        /// <summary>
        /// 詰めた種
        /// </summary>
        private readonly HashSet<ulong> _種群;

        /// <summary>
        /// 混ぜた種の上の桁ごとの、種があれば 1 の桁
        /// </summary>
        private readonly ulong[] _ふるい;

        /// <summary>
        /// 混ぜた種からふるいの番号を取るために捨てる桁の数
        /// </summary>
        private readonly int _捨てる桁;

        /// <summary>
        /// 種の長さ
        /// </summary>
        private readonly int _種長;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 集めた種で作る
        /// </summary>
        /// <param name="p_種群">詰めた種 (重なってよい)</param>
        /// <param name="p_種長">種の長さ (32 未満)</param>
        public 種の集合(IReadOnlyCollection<ulong> p_種群, int p_種長)
        {
            this._種長 = p_種長;
            this._種群 = [.. p_種群];
            var l_ふるいの桁 = int.Log2(Math.Clamp((int)Math.Min(C_ふるいの上限, (long)this._種群.Count * C_種あたりの桁), C_ふるいの下限, C_ふるいの上限));
            this._捨てる桁 = 64 - l_ふるいの桁;
            this._ふるい = new ulong[1 << (l_ふるいの桁 - 6)];
            foreach (var l_種 in this._種群)
            {
                var l_番号 = (l_種 * C_混ぜる乗数) >> this._捨てる桁;
                this._ふるい[l_番号 >> 6] |= 1UL << (int)(l_番号 & 63UL);
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列の種を、詰めた値で集める
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_種長"></param>
        /// <param name="p_種群">足す先</param>
        public static void V_集める_種(string p_配列, int p_種長, List<ulong> p_種群)
        {
            var l_窓 = 0UL;
            var l_有効数 = 0;
            foreach (var l_文字 in p_配列)
            {
                var l_値 = 塩基の詰め替え.Get_値(l_文字);
                l_有効数 = l_値 == 塩基の詰め替え.C_無効な値 ? 0 : l_有効数 + 1;
                l_窓 = ((l_窓 << 2) | l_値) & 種の索引.Get_マスク(p_種長);
                if (l_有効数 >= p_種長)
                {
                    p_種群.Add(l_窓);
                }
            }
        }

        /// <summary>
        /// リードが種を 1 つでも含むか
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns></returns>
        public bool Has種(string p_リード)
        {
            var l_窓 = 0UL;
            var l_有効数 = 0;
            foreach (var l_文字 in p_リード)
            {
                var l_値 = 塩基の詰め替え.Get_値(l_文字);
                l_有効数 = l_値 == 塩基の詰め替え.C_無効な値 ? 0 : l_有効数 + 1;
                l_窓 = ((l_窓 << 2) | l_値) & 種の索引.Get_マスク(this._種長);
                if (l_有効数 >= this._種長 && this.Has値(l_窓))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// リードを一定の間隔で見て、種を 1 つでも含むか
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_間隔">種を見る位置の間隔</param>
        /// <returns>見た位置のどれかが種なら true</returns>
        public bool Has種(string p_リード, int p_間隔)
        {
            for (var l_位置 = 0; l_位置 <= p_リード.Length - this._種長; l_位置 += p_間隔)
            {
                if (Is成功_詰める(p_リード.AsSpan(l_位置, this._種長), out var l_窓) && this.Has値(l_窓))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 詰めた種が集合にあるか
        /// </summary>
        /// <param name="p_種"></param>
        /// <returns></returns>
        public bool Has値(ulong p_種)
        {
            var l_番号 = (p_種 * C_混ぜる乗数) >> this._捨てる桁;
            return ((this._ふるい[l_番号 >> 6] >> (int)(l_番号 & 63UL)) & 1UL) != 0UL && this._種群.Contains(p_種);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基の並びを 2 bit ずつ詰める
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_窓"></param>
        /// <returns>A・C・G・T でない文字があれば false</returns>
        private static bool Is成功_詰める(ReadOnlySpan<char> p_塩基列, out ulong p_窓)
        {
            p_窓 = 0UL;
            foreach (var l_文字 in p_塩基列)
            {
                var l_値 = 塩基の詰め替え.Get_値(l_文字);
                if (l_値 == 塩基の詰め替え.C_無効な値)
                {
                    return false;
                }

                p_窓 = (p_窓 << 2) | l_値;
            }

            return true;
        }

        #endregion
    }
}
