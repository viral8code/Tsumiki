using Tsumiki.Commons;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 参照配列の各位置から始まる種が、索引の中でほかの場所に当たらないかの印
    /// </summary>
    internal sealed class 一意な種の印
    {
        #region 定数

        /// <summary>
        /// 1 語に入る印の数
        /// </summary>
        private const int C_語の桁 = 64;

        /// <summary>
        /// 並列の 1 回で受け持つ語の数
        /// </summary>
        private const int C_1_回の語数 = 1_024;

        #endregion

        #region 内部変数

        /// <summary>
        /// 配列ごとの、位置の順に詰めた印 (後ろに 0 の語を 1 つ足してある)
        /// </summary>
        private readonly ulong[][] _印群;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 参照配列群のすべての位置の種を索引から引き、印を作る
        /// </summary>
        /// <param name="p_参照配列群"></param>
        /// <param name="p_種索引">同じ参照配列群の索引</param>
        /// <param name="p_種長">索引の種の長さ</param>
        /// <param name="p_種間隔">索引が参照で種を取る間隔</param>
        /// <param name="p_スレッド数">使うスレッドの数</param>
        public 一意な種の印(IReadOnlyList<string> p_参照配列群, 種の索引 p_種索引, int p_種長, int p_種間隔, int p_スレッド数)
        {
            this._印群 = [.. p_参照配列群.Select(x => new ulong[Get_語数(x.Length - p_種長 + 1) + 1])];
            var l_区間群 = this._印群.SelectMany(static (x, l_配列番号) => Enumerable.Range(0, Get_区間数(x.Length - 1)).Select(y => (A_配列番号: l_配列番号, A_開始: y * C_1_回の語数, A_終了: Math.Min(x.Length - 1, (y + 1) * C_1_回の語数)))).ToArray();
            _ = Parallel.ForEach(l_区間群, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, l_区間 => V_付ける_印(p_参照配列群[l_区間.A_配列番号], this._印群[l_区間.A_配列番号], l_区間.A_開始, l_区間.A_終了, p_種索引, p_種長, p_種間隔));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 続く 64 か所の印を、最初の位置を最下位の桁にして返す
        /// </summary>
        /// <param name="p_配列番号"></param>
        /// <param name="p_位置">最初の位置、配列の外なら印は 0 になる</param>
        /// <returns></returns>
        public ulong Get_続く印(int p_配列番号, int p_位置)
        {
            var l_印 = this._印群[p_配列番号];
            if (p_位置 < 0)
            {
                return p_位置 <= -C_語の桁 ? 0UL : l_印[0] << -p_位置;
            }

            var l_語 = p_位置 / C_語の桁;
            if (l_語 >= l_印.Length - 1)
            {
                return 0UL;
            }

            var l_ずれ = p_位置 % C_語の桁;
            return l_ずれ == 0 ? l_印[l_語] : (l_印[l_語] >> l_ずれ) | (l_印[l_語 + 1] << (C_語の桁 - l_ずれ));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 印を入れるのに要る語の数
        /// </summary>
        /// <param name="p_位置数"></param>
        /// <returns></returns>
        private static int Get_語数(int p_位置数)
        {
            return (Math.Max(0, p_位置数) + C_語の桁 - 1) / C_語の桁;
        }

        /// <summary>
        /// 並列に分ける区間の数
        /// </summary>
        /// <param name="p_語数"></param>
        /// <returns></returns>
        private static int Get_区間数(int p_語数)
        {
            return (p_語数 + C_1_回の語数 - 1) / C_1_回の語数;
        }

        /// <summary>
        /// 語の区間の位置の種を引き、当たりが自分の位置のほかに無ければ印を付ける
        /// </summary>
        /// <param name="p_参照"></param>
        /// <param name="p_印">書く先</param>
        /// <param name="p_開始の語"></param>
        /// <param name="p_終了の語">含まない</param>
        /// <param name="p_種索引"></param>
        /// <param name="p_種長"></param>
        /// <param name="p_種間隔"></param>
        private static void V_付ける_印(string p_参照, ulong[] p_印, int p_開始の語, int p_終了の語, 種の索引 p_種索引, int p_種長, int p_種間隔)
        {
            var l_窓 = 0UL;
            var l_有効数 = 0;
            var l_終わり = (int)Math.Min(p_参照.Length, ((long)p_終了の語 * C_語の桁) + p_種長 - 1);
            for (var l_末尾 = p_開始の語 * C_語の桁; l_末尾 < l_終わり; l_末尾++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_参照[l_末尾]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_有効数 = 0;
                    continue;
                }

                l_窓 = ((l_窓 << 2) | (l_塩基ID - 1UL)) & 種の索引.Get_マスク(p_種長);
                if (++l_有効数 < p_種長)
                {
                    continue;
                }

                var l_位置 = l_末尾 - p_種長 + 1;
                if (p_種索引.Get_ヒット群(l_窓).Length == (l_位置 % p_種間隔 == 0 ? 1 : 0))
                {
                    p_印[l_位置 / C_語の桁] |= 1UL << (l_位置 % C_語の桁);
                }
            }
        }

        #endregion
    }
}
