using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列の右端か右端の近くに、複数の所にある反復の出口があるかを調べ、あれば写しを見分けられる塩基を求める
    /// </summary>
    internal static class RepeatEntranceFinder
    {
        #region 定数

        /// <summary>
        /// 入口を探す錨の長さ
        /// </summary>
        private const int C_錨長 = ReadMinimizerIndex.C_最短の問い合わせ長;

        /// <summary>
        /// 出口を探す錨の長さの、リード長に対する割合<br/>
        /// 手前の違いをリード 1 本で読み通せる所は、錨にその違いが入るので、出口とみなさない
        /// </summary>
        private const double C_出口の錨の割合 = 0.6D;

        /// <summary>
        /// 錨の先の、リードの続きを比べる長さ
        /// </summary>
        private const int C_続きを比べる長さ = 15;

        /// <summary>
        /// 錨の手前の、リードを比べる長さ
        /// </summary>
        private const int C_手前を比べる長さ = 20;

        /// <summary>
        /// 別の場所へ分かれたとみなすのに要る、分かれた先の長さ
        /// </summary>
        private const int C_分かれた先の長さ = 6;

        /// <summary>
        /// 別の場所へ分かれたとみなすのに要る、分かれた先の塩基のうち違うものの割合
        /// </summary>
        private const double C_分かれた先の違いの割合 = 0.4D;

        /// <summary>
        /// 右端から反復の入口を探す長さの上限
        /// </summary>
        private const int C_入口を探す長さ = 8_000;

        /// <summary>
        /// 錨を左へずらす幅
        /// </summary>
        private const int C_ずらす幅 = 10;

        /// <summary>
        /// 1 つの錨で調べるリードの数の上限
        /// </summary>
        private const int C_調べるリード数の上限 = 512;

        /// <summary>
        /// 別の形を本物とみなすのに要るリードの数
        /// </summary>
        private const int C_別の形に要るリード数 = 3;

        /// <summary>
        /// 別の形を本物とみなすのに要る、配列と同じ形に対する比
        /// </summary>
        private const double C_別の形に要る比 = 0.25D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードの続きが分かれる所 (反復の出口) が右端か、右端からリード長の範囲にあるとき、そこから戻りながら、写しによって違う塩基と、反復の入口を探す
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_配列">向き付きの配列</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>
        /// 出口が無いか、長く戻っても入口が無い (読み誤りの多い所など) なら null<br/>
        /// 右端が出口で、入口より先に配列の左端か塩基でない文字に着けば、入口なし
        /// </returns>
        public static 反復の出口? Get_反復の出口(ReadMinimizerIndex p_索引, string p_配列, int p_リード長)
        {
            var l_出口の錨長 = Math.Max(C_錨長, (int)(C_出口の錨の割合 * p_リード長));
            if (!Is錨にできる(p_配列, 0, l_出口の錨長))
            {
                return null;
            }

            var l_右端の形群 = p_索引.Get_前後群(p_配列.AsSpan(p_配列.Length - l_出口の錨長), C_続きを比べる長さ, C_調べるリード数の上限).Select(x => x.A_続き).ToList();
            var l_右端の形 = l_右端の形群.Where(x => x.Length == C_続きを比べる長さ).GroupBy(x => x).OrderByDescending(x => x.Count()).ThenBy(x => x.Key, StringComparer.Ordinal).FirstOrDefault()?.Key;
            var l_Is右端で分かれる = l_右端の形 is not null && Get_別の形(l_右端の形群, l_右端の形) is { } l_別の続き && Is別の場所(l_右端の形, l_別の続き);
            var l_距離 = 0;
            if (!l_Is右端で分かれる)
            {
                l_距離 = C_続きを比べる長さ;
                while (l_距離 <= p_リード長 && Is錨にできる(p_配列, l_距離, l_出口の錨長) && Get_続きの別の形(p_索引, p_配列, l_距離, l_出口の錨長) is null)
                {
                    l_距離 += C_ずらす幅;
                }

                if (l_距離 > p_リード長)
                {
                    return null;
                }
            }

            List<int> l_違う塩基 = [];
            for (; l_距離 <= C_入口を探す長さ && Is錨にできる(p_配列, l_距離 + C_手前を比べる長さ, C_錨長); l_距離 += C_ずらす幅)
            {
                var l_手前 = p_配列.Substring(p_配列.Length - l_距離 - C_錨長 - C_手前を比べる長さ, C_手前を比べる長さ);
                if (Get_別の形(p_索引.Get_前後群(p_配列.AsSpan(p_配列.Length - l_距離 - C_錨長, C_錨長), C_手前を比べる長さ, C_調べるリード数の上限).Select(x => x.A_前), l_手前) is not { } l_別の形 || Get_同じ末尾の長さ(l_手前, l_別の形) > C_手前を比べる長さ - C_分かれた先の長さ)
                {
                    continue;
                }

                var l_塩基 = l_距離 + C_錨長 + Get_同じ末尾の長さ(l_手前, l_別の形) + 1;
                if (Is別の場所(string.Concat(l_手前.Reverse()), string.Concat(l_別の形.Reverse())) && (!Is錨にできる(p_配列, l_塩基, C_錨長) || Get_続きの別の形(p_索引, p_配列, l_塩基, C_錨長) is null))
                {
                    return new 反復の出口(l_違う塩基, l_塩基);
                }

                if (!l_違う塩基.Contains(l_塩基))
                {
                    l_違う塩基.Add(l_塩基);
                }
            }

            return l_Is右端で分かれる && l_距離 <= C_入口を探す長さ ? new 反復の出口(l_違う塩基, int.MaxValue) : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 右端から距離だけ離れた所に、塩基だけの錨を置けるか
        /// </summary>
        /// <param name="p_配列">向き付きの配列</param>
        /// <param name="p_距離">右端から錨の右端までの距離</param>
        /// <param name="p_錨長">錨の長さ</param>
        /// <returns></returns>
        private static bool Is錨にできる(string p_配列, int p_距離, int p_錨長)
        {
            return p_配列.Length >= p_距離 + p_錨長 && p_配列.AsSpan(p_配列.Length - p_距離 - p_錨長, p_錨長).IndexOfAnyExcept(Consts.塩基文字) < 0;
        }

        /// <summary>
        /// 錨を含むリードの続きに、配列と別の形があれば返す
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_配列">向き付きの配列</param>
        /// <param name="p_距離">右端から錨の右端までの距離 (比べる長さ以上)</param>
        /// <param name="p_錨長">錨の長さ</param>
        /// <returns>別の形が無ければ null</returns>
        private static string? Get_続きの別の形(ReadMinimizerIndex p_索引, string p_配列, int p_距離, int p_錨長)
        {
            return Get_別の形(p_索引.Get_前後群(p_配列.AsSpan(p_配列.Length - p_距離 - p_錨長, p_錨長), C_続きを比べる長さ, C_調べるリード数の上限).Select(x => x.A_続き), p_配列.Substring(p_配列.Length - p_距離, C_続きを比べる長さ));
        }

        /// <summary>
        /// 2 つの形が、途中から別の場所の配列に分かれているか (1 塩基だけ違って戻るものではないか)
        /// </summary>
        /// <param name="p_左">形</param>
        /// <param name="p_右">同じ長さの形</param>
        /// <returns></returns>
        private static bool Is別の場所(string p_左, string p_右)
        {
            var l_同じ長さ = p_左.AsSpan().CommonPrefixLength(p_右);
            var l_先の長さ = p_左.Length - l_同じ長さ;
            return l_先の長さ >= C_分かれた先の長さ && Enumerable.Range(l_同じ長さ, l_先の長さ).Count(x => p_左[x] != p_右[x]) >= C_分かれた先の違いの割合 * l_先の長さ;
        }

        /// <summary>
        /// 配列と別の形のうち、最も多いものを返す
        /// </summary>
        /// <param name="p_形群">リードの続きか手前</param>
        /// <param name="p_配列の形">配列の形 (長さの違うリードは数えない)</param>
        /// <returns>別の形が少なければ null</returns>
        private static string? Get_別の形(IEnumerable<string> p_形群, string p_配列の形)
        {
            var l_数 = p_形群.Where(x => x.Length == p_配列の形.Length).GroupBy(x => x).ToDictionary(x => x.Key, x => x.Count());
            var l_別の形 = l_数.Where(x => x.Key != p_配列の形).OrderByDescending(x => x.Value).ThenBy(x => x.Key, StringComparer.Ordinal).FirstOrDefault();
            return l_別の形.Value >= Math.Max(C_別の形に要るリード数, C_別の形に要る比 * l_数.GetValueOrDefault(p_配列の形)) ? l_別の形.Key : null;
        }

        /// <summary>
        /// 2 つの配列の末尾から続けて一致する長さを返す
        /// </summary>
        /// <param name="p_左">配列</param>
        /// <param name="p_右">同じ長さの配列</param>
        /// <returns></returns>
        private static int Get_同じ末尾の長さ(string p_左, string p_右)
        {
            var l_長さ = 0;
            while (l_長さ < p_左.Length && p_左[^(l_長さ + 1)] == p_右[^(l_長さ + 1)])
            {
                l_長さ++;
            }

            return l_長さ;
        }

        #endregion
    }
}
