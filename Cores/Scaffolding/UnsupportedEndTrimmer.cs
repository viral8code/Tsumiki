using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 最終配列の端から 500 bp の中に、リードにそのまま無い形 (リードに無い窓の続き) があれば、端からそこまでを削る
    /// </summary>
    internal static class UnsupportedEndTrimmer
    {
        #region 定数

        /// <summary>
        /// リードに出てくるかを確かめる窓の長さ
        /// </summary>
        internal const int C_窓長 = 61;

        /// <summary>
        /// 端から見る窓の数 (窓の始まりが端から 500 bp の中)
        /// </summary>
        internal const int C_端の窓の数 = 500;

        /// <summary>
        /// 削る印にする、リードに無い窓の続きの数の下限
        /// </summary>
        internal const int C_続きの下限 = 10;

        /// <summary>
        /// 削る印にする、続きの隣の窓がリードに出てくる数の下限
        /// </summary>
        internal const int C_隣の本数の下限 = 10;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の両端を調べ、リードに無い形がある端を削る。残りがリード長未満になる配列は除く
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_統計">調べた端と削った端の数</param>
        /// <returns>端を削った配列群</returns>
        public static List<(string A_ID, string A_配列)> Get_削った配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_リード索引, int p_リード長, out 端を削った統計 p_統計)
        {
            List<(string A_ID, string A_配列)> l_結果 = [];
            var l_調べた端の数 = 0;
            var l_削った端の数 = 0;
            var l_削った長さ = 0;
            var l_除いた数 = 0;
            var l_Nで削らなかった数 = 0;
            foreach (var (l_ID, l_配列) in p_配列群)
            {
                if (l_ID.Contains(Consts.環状の目印, StringComparison.Ordinal) || l_配列.Length < C_窓長)
                {
                    l_結果.Add((l_ID, l_配列));
                    continue;
                }

                l_調べた端の数 += 2;
                var l_左 = Get_削り方(Get_端からの窓の本数(l_配列, true, p_リード索引));
                var l_右 = Get_削り方(Get_端からの窓の本数(l_配列, false, p_リード索引));
                if (l_左.A_削る長さ > 0 && Is塩基のほかを含む(l_配列.AsSpan(0, l_左.A_削る長さ)))
                {
                    l_左 = default;
                    l_Nで削らなかった数++;
                }

                if (l_右.A_削る長さ > 0 && Is塩基のほかを含む(l_配列.AsSpan(l_配列.Length - l_右.A_削る長さ)))
                {
                    l_右 = default;
                    l_Nで削らなかった数++;
                }

                var l_端の数 = (l_左.A_削る長さ > 0 ? 1 : 0) + (l_右.A_削る長さ > 0 ? 1 : 0);
                if (l_端の数 == 0)
                {
                    l_結果.Add((l_ID, l_配列));
                    continue;
                }

                if (l_左.A_削る長さ + l_右.A_削る長さ > l_配列.Length - p_リード長)
                {
                    if (Is塩基のほかを含む(l_配列))
                    {
                        l_Nで削らなかった数 += l_端の数;
                        l_結果.Add((l_ID, l_配列));
                        continue;
                    }

                    l_削った端の数 += l_端の数;
                    l_削った長さ += l_配列.Length;
                    l_除いた数++;
                    Logger.V_出力(メッセージID.端のリードに無い形を削って配列ごと除いた, l_ID, l_配列.Length, l_左.A_削る長さ, l_右.A_削る長さ);
                    continue;
                }

                if (l_左.A_削る長さ > 0)
                {
                    Logger.V_出力(メッセージID.端のリードに無い形を削った所, l_ID, 0, l_左.A_削る長さ, l_左.A_削る長さ, l_左.A_続きの数, l_左.A_続きの長さ, l_左.A_隣の本数);
                }

                if (l_右.A_削る長さ > 0)
                {
                    Logger.V_出力(メッセージID.端のリードに無い形を削った所, l_ID, l_配列.Length - l_右.A_削る長さ, l_配列.Length, l_右.A_削る長さ, l_右.A_続きの数, l_右.A_続きの長さ, l_右.A_隣の本数);
                }

                l_削った端の数 += l_端の数;
                l_削った長さ += l_左.A_削る長さ + l_右.A_削る長さ;
                l_結果.Add((l_ID, l_配列[l_左.A_削る長さ..(l_配列.Length - l_右.A_削る長さ)]));
            }

            p_統計 = new 端を削った統計(l_調べた端の数, l_削った端の数, l_削った長さ, l_除いた数, l_Nで削らなかった数);
            return l_結果;
        }

        /// <summary>
        /// 端に近い順に並べた窓の本数から、削る長さと、決め手になったリードに無い窓の続きを求める
        /// </summary>
        /// <param name="p_端からの窓の本数">端に近い窓から順の、リードに出てくる数 (A・C・G・T のほかを含む窓は null)</param>
        /// <returns>削る長さ (削らなければ 0)、印の続きの数、いちばん遠い印の続きの長さ、その隣の窓の数の多いほう</returns>
        internal static (int A_削る長さ, int A_続きの数, int A_続きの長さ, int A_隣の本数) Get_削り方(IReadOnlyList<int?> p_端からの窓の本数)
        {
            (int A_削る長さ, int A_続きの数, int A_続きの長さ, int A_隣の本数) l_結果 = default;
            var l_数 = p_端からの窓の本数.Count;
            var l_始め = 0;
            while (l_始め < l_数)
            {
                if (p_端からの窓の本数[l_始め] != 0)
                {
                    l_始め++;
                    continue;
                }

                var l_終わり = l_始め;
                while (l_終わり + 1 < l_数 && p_端からの窓の本数[l_終わり + 1] == 0)
                {
                    l_終わり++;
                }

                var l_前 = l_始め > 0 ? p_端からの窓の本数[l_始め - 1] ?? -1 : -1;
                var l_後 = l_終わり + 1 < l_数 ? p_端からの窓の本数[l_終わり + 1] ?? -1 : -1;
                var l_多い隣 = Math.Max(l_前, l_後);
                if (l_終わり - l_始め + 1 >= C_続きの下限 && l_多い隣 >= C_隣の本数の下限)
                {
                    l_結果 = (l_終わり + C_窓長, l_結果.A_続きの数 + 1, l_終わり - l_始め + 1, l_多い隣);
                }

                l_始め = l_終わり + 1;
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の片方の端から 500 bp の中で始まる窓ごとに、リードに出てくる数を端に近い順に返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is左">左の端なら真、右の端なら偽</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <returns>端に近い窓から順の数 (A・C・G・T のほかを含む窓は null)</returns>
        private static List<int?> Get_端からの窓の本数(string p_配列, bool p_Is左, ReadMinimizerIndex p_リード索引)
        {
            var l_数 = Math.Min(C_端の窓の数, p_配列.Length - C_窓長 + 1);
            var l_本数 = new List<int?>(l_数);
            for (var l_インデックス = 0; l_インデックス < l_数; l_インデックス++)
            {
                var l_窓 = p_配列.AsSpan(p_Is左 ? l_インデックス : p_配列.Length - C_窓長 - l_インデックス, C_窓長);
                l_本数.Add(Is塩基のほかを含む(l_窓) ? null : p_リード索引.Get_出現数(l_窓, C_隣の本数の下限));
            }

            return l_本数;
        }

        /// <summary>
        /// 配列が A・C・G・T のほかの文字を含むか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>含めば真</returns>
        private static bool Is塩基のほかを含む(ReadOnlySpan<char> p_配列)
        {
            return p_配列.IndexOfAnyExcept(Consts.塩基文字) >= 0;
        }

        #endregion
    }
}
