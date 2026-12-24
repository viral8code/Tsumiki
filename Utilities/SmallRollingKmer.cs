using System.Runtime.CompilerServices;
using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 1 塩基ずつ足して、64 bit に詰めた k-mer の正規形を求める (k &lt;= 32)
    /// </summary>
    internal struct SmallRollingKmer
    {
        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _長さ;

        /// <summary>
        /// 使う桁
        /// </summary>
        private readonly ulong _マスク;

        /// <summary>
        /// 今の並び
        /// </summary>
        private ulong _順;

        /// <summary>
        /// 今の並びの逆相補
        /// </summary>
        private ulong _逆;

        /// <summary>
        /// 曖昧塩基のあとに足した塩基の数
        /// </summary>
        private int _有効数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の窓を作る
        /// </summary>
        /// <param name="p_長さ">k 長 (1〜32)</param>
        public SmallRollingKmer(int p_長さ)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(p_長さ, 1);
            ArgumentOutOfRangeException.ThrowIfGreaterThan(p_長さ, 32);
            this._長さ = p_長さ;
            this._マスク = ulong.MaxValue >> (64 - (2 * p_長さ));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 末尾に 1 塩基を足す
        /// </summary>
        /// <param name="p_塩基">塩基文字</param>
        /// <param name="p_正規形">k-mer と逆相補のうち、塩基の並びで小さい方 (揃っていなければ決まらない)</param>
        /// <returns>曖昧塩基を含まない k 塩基が揃っていれば true</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Is成功_追加(char p_塩基, out ulong p_正規形)
        {
            var l_ID = Util.Get_塩基ID(p_塩基);
            if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
            {
                this._有効数 = 0;
                p_正規形 = 0UL;
                return false;
            }

            var l_値 = l_ID - 1UL;
            this._順 = ((this._順 << 2) | l_値) & this._マスク;
            this._逆 = (this._逆 >> 2) | ((l_値 ^ 3UL) << (2 * (this._長さ - 1)));
            p_正規形 = Math.Min(this._順, this._逆);
            return ++this._有効数 >= this._長さ;
        }

        #endregion
    }
}
