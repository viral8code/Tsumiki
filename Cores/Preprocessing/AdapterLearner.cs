using System.Numerics;
using Tsumiki.Commons;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 読み抜けで切り落とした尾からアダプタの頭を学び、重なりでは見つからなかったリードのアダプタを切る
    /// </summary>
    internal static class AdapterLearner
    {
        #region 定数

        /// <summary>
        /// アダプタの頭として見る長さ (細菌のゲノムに偶然出ない長さ、32 bit に載る)
        /// </summary>
        public const int C_頭の長さ = 16;

        /// <summary>
        /// 学ぶのに要る、同じ頭を持つ尾の数
        /// </summary>
        public const int C_学ぶ尾の数 = 10;

        /// <summary>
        /// アダプタとみなすときに許す違いの数
        /// </summary>
        private const int C_許す違いの数 = 1;

        /// <summary>
        /// 塩基 1 つごとに 1 ビットを残すマスク
        /// </summary>
        private const uint C_塩基ごとのマスク = 0x5555_5555U;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 尾の頭のうち最も多いものを、アダプタの頭とみなす
        /// </summary>
        /// <param name="p_尾群">読み抜けで切り落とした尾</param>
        /// <returns>アダプタの頭、同じ頭が C_学ぶ尾の数 に届かないか、頭まで読めた尾の半分に満たなければ null</returns>
        public static string? Get_アダプタの頭(IEnumerable<string> p_尾群)
        {
            var l_頭群 = p_尾群.Where(static x => x.Length >= C_頭の長さ).Select(static x => x[..C_頭の長さ]).Where(static x => !x.Any(static y => Util.Get_塩基ID(y) is < Consts.塩基ID.A or > Consts.塩基ID.T)).ToList();
            var l_最多 = l_頭群.CountBy(static x => x).OrderByDescending(static x => x.Value).ThenBy(static x => x.Key, StringComparer.Ordinal).FirstOrDefault();
            return l_最多.Value >= C_学ぶ尾の数 && l_最多.Value * 2 >= l_頭群.Count ? l_最多.Key : null;
        }

        /// <summary>
        /// アダプタの頭が最初に出る所の手前までの長さを求める (頭の途中で終わるリードは切らない、曖昧塩基は A とみなす)
        /// </summary>
        /// <param name="p_配列">リードの配列</param>
        /// <param name="p_アダプタの頭">C_頭の長さ の配列、null なら切らない</param>
        /// <returns>残す長さ (元の配列が空でなければ 1 以上)</returns>
        public static int Get_アダプタを切った長さ(string p_配列, string? p_アダプタの頭)
        {
            if (p_アダプタの頭 is null)
            {
                return p_配列.Length;
            }

            var l_頭 = p_アダプタの頭.Aggregate(0U, static (x, y) => (x << 2) | Get_値(y));
            var l_窓 = 0U;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                l_窓 = (l_窓 << 2) | Get_値(p_配列[l_位置]);
                var l_違い = l_窓 ^ l_頭;
                if (l_位置 >= C_頭の長さ - 1 && BitOperations.PopCount((l_違い | (l_違い >> 1)) & C_塩基ごとのマスク) <= C_許す違いの数)
                {
                    return Math.Max(1, l_位置 - C_頭の長さ + 1);
                }
            }

            return p_配列.Length;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基の 2 bit 値
        /// </summary>
        /// <param name="p_塩基"></param>
        /// <returns>曖昧塩基は A と同じ 0</returns>
        private static uint Get_値(char p_塩基)
        {
            var l_塩基ID = Util.Get_塩基ID(p_塩基);
            return l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T ? 0U : l_塩基ID - 1U;
        }

        #endregion
    }
}
