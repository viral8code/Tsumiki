using System.Numerics;
using System.Runtime.CompilerServices;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 種の表を引く前に、表に無い種のほとんどを落とすふるい (ある種を無いと答えることは無い)<br/>
    /// リードの種のほとんどは表に無いので、表を引く前にここで済ませる
    /// </summary>
    internal sealed class SeedSieve
    {
        #region 定数

        /// <summary>
        /// 種 1 つに当てるビット数
        /// </summary>
        private const int C_種あたりのビット数 = 16;

        /// <summary>
        /// 種の値を混ぜる乗数
        /// </summary>
        private const ulong C_乗数 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// 1 つ目の印の位置を取り出すずれ
        /// </summary>
        private const int C_1つ目のずれ = 20;

        /// <summary>
        /// 2 つ目の印の位置を取り出すずれ
        /// </summary>
        private const int C_2つ目のずれ = 26;

        /// <summary>
        /// 1 語の中の位置のマスク
        /// </summary>
        private const int C_語の中のマスク = 63;

        #endregion

        #region 内部変数

        /// <summary>
        /// 印
        /// </summary>
        private readonly ulong[] _印;

        /// <summary>
        /// 語の番号を求めるときに右へずらすビット数
        /// </summary>
        private readonly int _ずらし;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 種をすべて入れる
        /// </summary>
        /// <param name="p_種群">種の値</param>
        public SeedSieve(IReadOnlyCollection<ulong> p_種群)
        {
            var l_語数 = Math.Max(2UL, BitOperations.RoundUpToPowerOf2((ulong)p_種群.Count * C_種あたりのビット数 / (C_語の中のマスク + 1)));
            this._印 = new ulong[l_語数];
            this._ずらし = 64 - BitOperations.Log2(l_語数);
            foreach (var l_種 in p_種群)
            {
                var l_値 = l_種 * C_乗数;
                this._印[l_値 >> this._ずらし] |= Get_語の印(l_値);
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種が表にありうるか
        /// </summary>
        /// <param name="p_種">種の値</param>
        /// <returns>無いと決まれば false</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Isありうる(ulong p_種)
        {
            var l_値 = p_種 * C_乗数;
            var l_語の印 = Get_語の印(l_値);
            return (this._印[l_値 >> this._ずらし] & l_語の印) == l_語の印;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 語の中に立てる 2 つの印
        /// </summary>
        /// <param name="p_値">混ぜた値</param>
        /// <returns>印</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_語の印(ulong p_値)
        {
            return (1UL << ((int)(p_値 >> C_1つ目のずれ) & C_語の中のマスク)) | (1UL << ((int)(p_値 >> C_2つ目のずれ) & C_語の中のマスク));
        }

        #endregion
    }
}
