using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer スペクトルから k-mer カットオフ (-kc) を自動選択する
    /// </summary>
    internal static class KmerCutoffSelector
    {
        #region 定数

        /// <summary>
        /// 項目 unknown  non monotonic posterior
        /// </summary>
        private const string C_項目_unknown__non_monotonic_posterior = "unknown (non-monotonic posterior)";

        /// <summary>
        /// 混合モデルのカットオフに対して、スペクトルの谷がこの倍率を超えたら谷を採る
        /// </summary>
        private const ulong C_谷を採る倍率 = 2UL;

        /// <summary>
        /// 谷の手前の底から増えた所を、別の配列の山とみなすのに要る頻度の比
        /// </summary>
        private const double C_手前の山とみなす頻度比 = 1.5D;

        /// <summary>
        /// 谷の手前で増えた分を、数の揺れでないとみなすのに要る標準偏差の倍数
        /// </summary>
        private const double C_揺れとみなす標準偏差の倍数 = 3D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 混合モデルのカットオフを、スペクトルの谷と明確に食い違うときだけ谷へ引き上げる<br/>
        /// 谷の手前に別の山があれば、染色体より浅い本物の配列とみなし、その山の手前の底までしか引き上げない
        /// </summary>
        /// <param name="p_モデルのカットオフ"></param>
        /// <param name="p_谷">スペクトルの谷、求められなければ null</param>
        /// <param name="p_ヒストグラム">出現回数ごとの k-mer 種類数</param>
        /// <returns>採用するカットオフ</returns>
        public static ulong Get_谷で補正したカットオフ(ulong p_モデルのカットオフ, ulong? p_谷, IReadOnlyDictionary<ulong, long> p_ヒストグラム)
        {
            return p_谷 is { } l_谷 && l_谷 > p_モデルのカットオフ * C_谷を採る倍率 ? Get_手前の山の底(p_ヒストグラム, p_モデルのカットオフ, l_谷) ?? l_谷 : p_モデルのカットオフ;
        }

        /// <summary>
        /// -kc の指定が無く、混合モデルでもスペクトルの谷でもカットオフが決まらないか
        /// </summary>
        /// <param name="p_引数">カットオフの指定の有無を持つ設定</param>
        /// <param name="p_kmerインデックス"><see cref="V_解決_kmerカットオフ"/> を済ませ、まだカットオフを掛けていない索引</param>
        /// <returns>決まらず、既定のカットオフを使っているなら true</returns>
        public static bool Is決まらない(Parameters p_引数, TrustedKmerIndex p_kmerインデックス)
        {
            return !p_引数.A_Iskmerカットオフ明示指定 && ConfigurationManager.A_スペクトルモデル is null && KmerHistogram.Get_推奨カットオフ(p_kmerインデックス.Get_出現回数ヒストグラム()) is null;
        }

        /// <summary>
        /// -kc が未指定の場合に限り、スペクトルから求めた値を適用する
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_kmerインデックス"></param>
        public static void V_解決_kmerカットオフ(Parameters p_引数, TrustedKmerIndex p_kmerインデックス)
        {
            ConfigurationManager.A_スペクトルモデル = null;
            if (p_引数.A_Iskmerカットオフ明示指定)
            {
                return;
            }

            var l_ヒストグラム = p_kmerインデックス.Get_出現回数ヒストグラム();
            if (KmerSpectrumMixtureModel.Get_解析結果(l_ヒストグラム) is { } l_混合モデル)
            {
                ConfigurationManager.A_スペクトルモデル = l_混合モデル;
                var l_谷 = KmerHistogram.Get_解析結果(l_ヒストグラム)?.A_谷;
                var l_カットオフ = Get_谷で補正したカットオフ(l_混合モデル.A_カットオフ, l_谷, l_ヒストグラム);
                if (l_カットオフ != p_引数.A_kmerカットオフ)
                {
                    p_引数.Set_推定kmerカットオフ(l_カットオフ);
                }

                var l_信頼下限 = l_混合モデル.A_信頼下限 == ulong.MaxValue ? C_項目_unknown__non_monotonic_posterior : l_混合モデル.A_信頼下限.ToString(System.Globalization.CultureInfo.InvariantCulture);
                Logger.V_出力(メッセージID.kmerカットオフ_混合モデル, l_混合モデル.A_カットオフ, l_混合モデル.A_単一コピー平均, l_信頼下限, l_混合モデル.A_過分散, l_混合モデル.A_反復回数);
                if (l_谷 > l_混合モデル.A_カットオフ * C_谷を採る倍率 && l_カットオフ < l_谷)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k-mer cutoff set to {l_カットオフ}, below the spectrum valley {l_谷}, to keep another peak in front of the valley (the mixture model gave {l_混合モデル.A_カットオフ})"));
                }
                else if (l_カットオフ != l_混合モデル.A_カットオフ)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] k-mer cutoff raised from {l_混合モデル.A_カットオフ} to the spectrum valley {l_カットオフ} (the mixture model cut far below the valley)"));
                }

                return;
            }

            if (KmerHistogram.Get_推奨カットオフ(l_ヒストグラム) is not { } l_推奨値)
            {
                p_引数.Set_推定kmerカットオフ(KmerHistogram.C_推奨カットオフの下限);
                Logger.V_出力(メッセージID.kmerカットオフ_谷が不明, p_引数.A_kmerカットオフ);
                return;
            }

            if (l_推奨値 == p_引数.A_kmerカットオフ)
            {
                return;
            }

            p_引数.Set_推定kmerカットオフ(l_推奨値);
            Logger.V_出力(メッセージID.kmerカットオフ_スペクトル, l_推奨値);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 読み誤りの裾は出現回数とともに減り続けるので、谷の手前で数の揺れを超えて増えた所を別の山とみなし、その手前の底を返す
        /// </summary>
        /// <param name="p_ヒストグラム">出現回数ごとの k-mer 種類数</param>
        /// <param name="p_開始">見始める出現回数</param>
        /// <param name="p_谷">スペクトルの谷</param>
        /// <returns>底の出現回数、手前に山が無ければ null</returns>
        private static ulong? Get_手前の山の底(IReadOnlyDictionary<ulong, long> p_ヒストグラム, ulong p_開始, ulong p_谷)
        {
            var l_底 = p_開始;
            for (var l_出現回数 = p_開始 + 1UL; l_出現回数 <= p_谷; l_出現回数++)
            {
                var l_底の頻度 = p_ヒストグラム.GetValueOrDefault(l_底, 0L);
                var l_頻度 = p_ヒストグラム.GetValueOrDefault(l_出現回数, 0L);
                if (l_頻度 >= l_底の頻度 * C_手前の山とみなす頻度比 && l_頻度 - l_底の頻度 > C_揺れとみなす標準偏差の倍数 * Math.Sqrt(l_底の頻度 + l_頻度))
                {
                    return l_底;
                }

                if (l_頻度 < l_底の頻度)
                {
                    l_底 = l_出現回数;
                }
            }

            return null;
        }

        #endregion
    }
}
