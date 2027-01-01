using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Models.Mapping;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 参照配列群の種から、参照上の位置を引く索引
    /// </summary>
    internal sealed class 種の索引
    {
        #region 定数

        /// <summary>
        /// 種を混ぜる奇数の乗数
        /// </summary>
        private const ulong C_混ぜる乗数 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// 並べ替えの 1 回で見る桁の数
        /// </summary>
        private const int C_並べ替えの桁 = 11;

        /// <summary>
        /// 引き出しの数を種の数に合わせるときの、桁の下限
        /// </summary>
        private const int C_引き出しの桁の下限 = 8;

        /// <summary>
        /// 引き出しの数を種の数に合わせるときの、桁の上限
        /// </summary>
        private const int C_引き出しの桁の上限 = 24;

        /// <summary>
        /// ふるいの桁が、引き出しの桁より多い数 (種 1 つに 8〜16 桁になる)
        /// </summary>
        private const int C_ふるいに足す桁 = 4;

        #endregion

        #region 内部変数

        /// <summary>
        /// 混ぜた種、小さい順
        /// </summary>
        private readonly ulong[] _種群;

        /// <summary>
        /// 種群と同じ順の当たり、同じ種の中では登録した順
        /// </summary>
        private readonly ulong[] _ヒット群;

        /// <summary>
        /// 混ぜた種の上の桁ごとの、種群の始まりの番号
        /// </summary>
        private readonly int[] _引き出し;

        /// <summary>
        /// 混ぜた種から引き出しの番号を取るために捨てる桁の数
        /// </summary>
        private readonly int _捨てる桁;

        /// <summary>
        /// 混ぜた種の上の桁ごとの、登録した種があれば 1 の桁 (登録の無い種を、引き出しを見ずに返す)
        /// </summary>
        private readonly ulong[] _ふるい;

        /// <summary>
        /// 混ぜた種からふるいの番号を取るために捨てる桁の数
        /// </summary>
        private readonly int _ふるいで捨てる桁;

        /// <summary>
        /// 種に使う桁のマスク
        /// </summary>
        private readonly ulong _マスク;

        /// <summary>
        /// 1 つの種で返す当たりの数の上限
        /// </summary>
        private readonly int _ヒット上限;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 参照配列群から一定の間隔で種を取り、両方の向きで登録する
        /// </summary>
        /// <param name="p_参照配列群"></param>
        /// <param name="p_種長">種の長さ (32 未満)</param>
        /// <param name="p_種間隔">参照で種を取る間隔</param>
        /// <param name="p_ヒット上限">1 つの種で返す当たりの数の上限</param>
        public 種の索引(IReadOnlyList<string> p_参照配列群, int p_種長, int p_種間隔, int p_ヒット上限)
        {
            this._マスク = Get_マスク(p_種長);
            this._ヒット上限 = p_ヒット上限;
            var l_最大数 = checked((int)p_参照配列群.Sum(x => x.Length < p_種長 ? 0L : 2L * (((x.Length - p_種長) / p_種間隔) + 1)));
            this._種群 = new ulong[l_最大数];
            this._ヒット群 = new ulong[l_最大数];
            var l_件数 = this.V_集める_種(p_参照配列群, p_種長, p_種間隔);
            Array.Resize(ref this._種群, l_件数);
            Array.Resize(ref this._ヒット群, l_件数);
            var l_桁 = 2 * p_種長;
            (this._種群, this._ヒット群) = Get_並べ替えた組(this._種群, this._ヒット群, l_桁);
            var l_引き出しの桁 = Math.Min(l_桁, Math.Clamp(BitOperations.Log2((uint)Math.Max(1, l_件数)), C_引き出しの桁の下限, C_引き出しの桁の上限));
            this._捨てる桁 = l_桁 - l_引き出しの桁;
            this._引き出し = new int[(1 << l_引き出しの桁) + 1];
            this._ふるいで捨てる桁 = Math.Max(0, this._捨てる桁 - C_ふるいに足す桁);
            this._ふるい = new ulong[(1 << (l_桁 - this._ふるいで捨てる桁 - 6)) + 1];
            foreach (var l_種 in this._種群)
            {
                this._引き出し[(l_種 >> this._捨てる桁) + 1]++;
                var l_ふるいの番号 = l_種 >> this._ふるいで捨てる桁;
                this._ふるい[l_ふるいの番号 >> 6] |= 1UL << (int)(l_ふるいの番号 & 63UL);
            }

            for (var l_番号 = 1; l_番号 < this._引き出し.Length; l_番号++)
            {
                this._引き出し[l_番号] += this._引き出し[l_番号 - 1];
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種の長さの塩基を詰めた値に使う桁のマスク
        /// </summary>
        /// <param name="p_種長">種の長さ (32 未満)</param>
        /// <returns></returns>
        public static ulong Get_マスク(int p_種長)
        {
            return (1UL << (2 * p_種長)) - 1UL;
        }

        /// <summary>
        /// 種の当たりを、登録した順に上限の数まで返す
        /// </summary>
        /// <param name="p_種">塩基を 2 bit ずつ詰めた種</param>
        /// <returns>詰めた当たり、Get_ヒット で戻す</returns>
        public ReadOnlySpan<ulong> Get_ヒット群(ulong p_種)
        {
            var l_種 = (p_種 * C_混ぜる乗数) & this._マスク;
            var l_ふるいの番号 = l_種 >> this._ふるいで捨てる桁;
            if (((this._ふるい[l_ふるいの番号 >> 6] >> (int)(l_ふるいの番号 & 63UL)) & 1UL) == 0UL)
            {
                return [];
            }

            var l_引き出し = l_種 >> this._捨てる桁;
            var l_開始 = this._引き出し[l_引き出し];
            var l_終了 = this._引き出し[l_引き出し + 1];
            while (l_開始 < l_終了 && this._種群[l_開始] < l_種)
            {
                l_開始++;
            }

            var l_末尾 = l_開始;
            l_終了 = Math.Min(l_終了, l_開始 + this._ヒット上限);
            while (l_末尾 < l_終了 && this._種群[l_末尾] == l_種)
            {
                l_末尾++;
            }

            return this._ヒット群.AsSpan(l_開始, l_末尾 - l_開始);
        }

        /// <summary>
        /// 詰めた当たりを戻す
        /// </summary>
        /// <param name="p_値"></param>
        /// <returns></returns>
        public static 種ヒット Get_ヒット(ulong p_値)
        {
            return new 種ヒット((int)(p_値 >> 32), (int)((uint)p_値 >> 1), (p_値 & 1UL) != 0UL);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種と当たりを、配列、位置、向き (順、逆) の順に集める
        /// </summary>
        /// <param name="p_参照配列群"></param>
        /// <param name="p_種長"></param>
        /// <param name="p_種間隔"></param>
        /// <returns>集めた数</returns>
        private int V_集める_種(IReadOnlyList<string> p_参照配列群, int p_種長, int p_種間隔)
        {
            var l_件数 = 0;
            var l_逆の桁 = 2 * (p_種長 - 1);
            for (var l_配列番号 = 0; l_配列番号 < p_参照配列群.Count; l_配列番号++)
            {
                var l_順 = 0UL;
                var l_逆 = 0UL;
                var l_有効数 = 0;
                var l_配列 = p_参照配列群[l_配列番号];
                for (var l_末尾 = 0; l_末尾 < l_配列.Length; l_末尾++)
                {
                    var l_塩基ID = Util.Get_塩基ID(l_配列[l_末尾]);
                    if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_有効数 = 0;
                        continue;
                    }

                    l_順 = ((l_順 << 2) | (l_塩基ID - 1UL)) & this._マスク;
                    l_逆 = (l_逆 >> 2) | ((4UL - l_塩基ID) << l_逆の桁);
                    var l_位置 = l_末尾 - p_種長 + 1;
                    if (++l_有効数 < p_種長 || l_位置 % p_種間隔 != 0)
                    {
                        continue;
                    }

                    var l_当たり = ((ulong)l_配列番号 << 32) | ((ulong)l_位置 << 1);
                    this._種群[l_件数] = (l_順 * C_混ぜる乗数) & this._マスク;
                    this._ヒット群[l_件数++] = l_当たり;
                    this._種群[l_件数] = (l_逆 * C_混ぜる乗数) & this._マスク;
                    this._ヒット群[l_件数++] = l_当たり | 1UL;
                }
            }

            return l_件数;
        }

        /// <summary>
        /// 種の小さい順に、同じ種の中の順を保って並べ替える
        /// </summary>
        /// <param name="p_種群"></param>
        /// <param name="p_ヒット群"></param>
        /// <param name="p_桁">種に使う桁の数</param>
        /// <returns>並べ替えた種と当たり</returns>
        private static (ulong[] A_種群, ulong[] A_ヒット群) Get_並べ替えた組(ulong[] p_種群, ulong[] p_ヒット群, int p_桁)
        {
            var (l_種群, l_ヒット群) = (p_種群, p_ヒット群);
            var l_次の種群 = new ulong[l_種群.Length];
            var l_次のヒット群 = new ulong[l_ヒット群.Length];
            for (var l_シフト = 0; l_シフト < p_桁; l_シフト += C_並べ替えの桁)
            {
                var l_始まり = new int[(1 << C_並べ替えの桁) + 1];
                foreach (var l_種 in l_種群)
                {
                    l_始まり[(int)((l_種 >> l_シフト) & ((1UL << C_並べ替えの桁) - 1UL)) + 1]++;
                }

                for (var l_値 = 1; l_値 < l_始まり.Length; l_値++)
                {
                    l_始まり[l_値] += l_始まり[l_値 - 1];
                }

                for (var l_番号 = 0; l_番号 < l_種群.Length; l_番号++)
                {
                    var l_先 = l_始まり[(int)((l_種群[l_番号] >> l_シフト) & ((1UL << C_並べ替えの桁) - 1UL))]++;
                    l_次の種群[l_先] = l_種群[l_番号];
                    l_次のヒット群[l_先] = l_ヒット群[l_番号];
                }

                (l_種群, l_次の種群) = (l_次の種群, l_種群);
                (l_ヒット群, l_次のヒット群) = (l_次のヒット群, l_ヒット群);
            }

            return (l_種群, l_ヒット群);
        }

        #endregion
    }
}
