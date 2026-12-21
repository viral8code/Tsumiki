using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer 出現回数ヒストグラムを「誤り成分 (幾何分布) ＋真の k-mer 成分 (単一コピー平均 λ の整数倍に山を持つ、コピー数上限までの負の二項混合) 」の 2 成分混合モデルとして EM で推定する
    /// </summary>
    internal static class KmerSpectrumMixtureModel
    {
        #region 定数

        /// <summary>
        /// 混合する真の k-mer 成分のコピー数上限
        /// </summary>
        private const int C_コピー数の上限 = 10;

        /// <summary>
        /// 最大反復数
        /// </summary>
        private const int C_最大反復数 = 500;

        /// <summary>
        /// 対数尤度の変化がこれを下回ったら収束とみなす (相対値)
        /// </summary>
        private const double C_収束判定 = 1e-8D;

        /// <summary>
        /// 事後誤り確率がこれを下回ったら「誤りではない」と判定する有意水準
        /// </summary>
        private const double C_有意水準 = 0.5D;

        /// <summary>
        /// これに満たない走査範囲では、単一コピーの山とその整数倍の山を区別する材料が無いためモデルを当てない
        /// </summary>
        private const int C_最小走査範囲 = C_コピー数の上限 << 1;

        /// <summary>
        /// 単一コピー平均がこれを下回る場合、誤り成分 (平均カバレッジが低い) との分離が実質的にできていないとみなし、その初期値・結果を採用しない
        /// </summary>
        private const double C_単一コピー平均の下限 = 3D;

        /// <summary>
        /// 過分散パラメータの初期値
        /// </summary>
        private const double C_過分散パラメータの初期値 = 50D;

        /// <summary>
        /// 過分散パラメータの下限
        /// </summary>
        private const double C_過分散パラメータの下限 = 0.5D;

        /// <summary>
        /// 過分散パラメータの上限
        /// </summary>
        private const double C_過分散パラメータの上限 = 10_000D;

        /// <summary>
        /// M-step で過分散パラメータを動かすニュートン法の反復数
        /// </summary>
        private const int C_過分散の更新反復数 = 5;

        /// <summary>
        /// 採用する λ の、観測された山に対する下限比
        /// </summary>
        private const double C_山に対するλの下限比 = 0.6D;

        /// <summary>
        /// 採用する λ の、観測された山に対する上限比
        /// </summary>
        private const double C_山に対するλの上限比 = 2.5D;

        /// <summary>
        /// 局所極大から拾う初期値候補の上限数
        /// </summary>
        private const int C_局所極大候補の上限数 = 20;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer スペクトルへ 2 成分の混合モデルを当てはめて返す
        /// </summary>
        /// <param name="p_ヒストグラム">出現回数ごとの k-mer 種類数</param>
        /// <param name="p_走査上限">当てはめに使う出現回数の上限</param>
        /// <returns>当てはめた結果、収束しなければ null</returns>
        public static 混合スペクトル解析結果? Get_解析結果(IReadOnlyDictionary<ulong, long> p_ヒストグラム, ulong p_走査上限 = 10_000UL)
        {
            if (p_ヒストグラム.Count == 0)
            {
                return null;
            }

            var l_最大キー = p_ヒストグラム.Keys.Max();
            var l_走査上限 = (int)Math.Min(l_最大キー, p_走査上限);
            if (l_走査上限 < C_最小走査範囲)
            {
                return null;
            }

            var l_出現回数 = new double[l_走査上限];
            var l_頻度 = new double[l_走査上限];
            for (var l_インデックス = 0; l_インデックス < l_走査上限; l_インデックス++)
            {
                l_出現回数[l_インデックス] = l_インデックス + 1;
                l_頻度[l_インデックス] = p_ヒストグラム.GetValueOrDefault((ulong)(l_インデックス + 1), 0L);
            }

            var l_総数 = l_頻度.Sum();
            if (l_総数 <= 0D)
            {
                return null;
            }

            var l_log階乗 = Get_log階乗テーブル(l_走査上限);
            var l_初期λ候補 = Get_初期λ候補(l_出現回数, l_頻度, l_走査上限);
            var l_試行群 = new ヒストグラム試行結果?[l_初期λ候補.Count];
            _ = Parallel.For(0, l_初期λ候補.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i =>
            {
                l_試行群[i] = Get_単一試行(l_出現回数, l_頻度, l_log階乗, l_総数, l_初期λ候補[i]);
            });
            var l_使える試行群 = l_試行群.Where(x => x is { } l_試行 && Get_カットオフ(l_出現回数, l_log階乗, l_試行) is { } l_試行のカットオフ && Is過半数を残す(l_出現回数, l_頻度, l_試行のカットオフ)).ToArray();
            if (Get_採用する試行(l_使える試行群, KmerHistogram.Get_解析結果(p_ヒストグラム, p_走査上限)?.A_ピーク出現回数) is not { } l_採用)
            {
                return null;
            }

            if (Get_カットオフ(l_出現回数, l_log階乗, l_採用) is not { } l_確定カットオフ)
            {
                return null;
            }

            var l_信頼下限 = Get_単調な信頼下限(Get_事後誤り確率(l_出現回数, l_log階乗, l_採用), l_頻度, l_確定カットオフ);
            return new 混合スペクトル解析結果(A_単一コピー平均: l_採用.A_λ, A_カットオフ: l_確定カットオフ, A_信頼下限: l_信頼下限, A_誤り成分の混合比: l_採用.A_誤り混合比, A_誤り成分の平均: l_採用.A_誤り平均, A_過分散: l_採用.A_過分散, A_反復回数: l_採用.A_反復回数);
        }

        /// <summary>
        /// 「この深度以上はすべて信頼できる」と言える一方向境界だけを返す
        /// </summary>
        /// <param name="p_事後誤り確率"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_カットオフ"></param>
        /// <returns></returns>
        public static ulong Get_単調な信頼下限(IReadOnlyList<double> p_事後誤り確率, IReadOnlyList<double> p_頻度, ulong p_カットオフ)
        {
            var l_開始 = checked((int)Math.Max(0UL, p_カットオフ - 1UL));
            for (var l_事後誤り確率の番号 = l_開始; l_事後誤り確率の番号 < p_事後誤り確率.Count && l_事後誤り確率の番号 < p_頻度.Count; l_事後誤り確率の番号++)
            {
                if (p_頻度[l_事後誤り確率の番号] > 0D && p_事後誤り確率[l_事後誤り確率の番号] >= C_有意水準)
                {
                    return ulong.MaxValue;
                }
            }

            return p_カットオフ;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// カットオフ以上の k-mer が、出現回数 2 以上の k-mer の延べ数の過半数を占めるかを返す (占めなければ、多コピーの配列だけを本物とみなした当てはめ)
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_カットオフ"></param>
        /// <returns></returns>
        internal static bool Is過半数を残す(IReadOnlyList<double> p_出現回数, IReadOnlyList<double> p_頻度, ulong p_カットオフ)
        {
            var l_繰り返し出現の延べ数 = 0D;
            var l_残る延べ数 = 0D;
            for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Count; l_出現回数の番号++)
            {
                var l_延べ数 = p_出現回数[l_出現回数の番号] * p_頻度[l_出現回数の番号];
                l_繰り返し出現の延べ数 += p_出現回数[l_出現回数の番号] >= KmerHistogram.C_繰り返し出現の下限 ? l_延べ数 : 0D;
                l_残る延べ数 += p_出現回数[l_出現回数の番号] >= p_カットオフ ? l_延べ数 : 0D;
            }

            return l_残る延べ数 >= l_繰り返し出現の延べ数 * KmerHistogram.C_ゲノム由来が占める割合の下限;
        }

        /// <summary>
        /// 試行の当てはめで、誤りとは言えなくなる最小の出現回数
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_試行"></param>
        /// <returns>カットオフ、どの出現回数も誤りとみなされるなら null</returns>
        private static ulong? Get_カットオフ(double[] p_出現回数, double[] p_log階乗, ヒストグラム試行結果 p_試行)
        {
            var l_位置 = Array.FindIndex(Get_事後誤り確率(p_出現回数, p_log階乗, p_試行), x => x < C_有意水準);
            return l_位置 < 0 ? null : (ulong)p_出現回数[l_位置];
        }

        /// <summary>
        /// 試行の当てはめでの、出現回数ごとの事後誤り確率
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_試行"></param>
        /// <returns></returns>
        private static double[] Get_事後誤り確率(double[] p_出現回数, double[] p_log階乗, ヒストグラム試行結果 p_試行)
        {
            return Get_事後誤り確率(p_出現回数, p_log階乗, p_試行.A_誤り平均, p_試行.A_誤り混合比, p_試行.A_λ, Get_コピー数別混合比(p_試行.A_コピー数減衰率), p_試行.A_過分散);
        }

        /// <summary>
        /// 試行の中から採用する 1 つを選ぶ (山が分かり、山の帯に入る試行が無く、最良の平均が帯より上なら採らない)
        /// </summary>
        /// <param name="p_試行群"></param>
        /// <param name="p_山">観測された山の出現回数、求められなければ null</param>
        /// <returns>採用する試行、1 つも収束していないか、反復の成分を単一コピーと取り違えた試行しか無ければ null</returns>
        internal static ヒストグラム試行結果? Get_採用する試行(ヒストグラム試行結果?[] p_試行群, ulong? p_山)
        {
            ヒストグラム試行結果? l_最良 = null;
            ヒストグラム試行結果? l_帯内の最良 = null;
            var l_下限 = 0D;
            var l_上限 = 0D;
            if (p_山 is { } l_山)
            {
                l_下限 = C_山に対するλの下限比 * l_山;
                l_上限 = C_山に対するλの上限比 * l_山;
            }

            foreach (var l_試行 in p_試行群)
            {
                if (l_試行 is not { } l_結果)
                {
                    continue;
                }

                if (l_最良 is null || l_結果.A_対数尤度 > l_最良.Value.A_対数尤度)
                {
                    l_最良 = l_結果;
                }

                if (p_山 is not null && l_結果.A_λ >= l_下限 && l_結果.A_λ <= l_上限 && (l_帯内の最良 is null || l_結果.A_対数尤度 > l_帯内の最良.Value.A_対数尤度))
                {
                    l_帯内の最良 = l_結果;
                }
            }

            return l_帯内の最良 ?? (p_山 is not null && l_最良 is { } l_帯外の最良 && l_帯外の最良.A_λ > l_上限 ? null : l_最良);
        }

        /// <summary>
        /// コピー数別の混合比 π_k は自由な 10 パラメータにせず、π_k ∝ r^ (k-1) という単一の減衰率 r で表す (k=1 が最大、以降単調減少)
        /// </summary>
        /// <param name="p_コピー数減衰率">コピー数別混合比の減衰率</param>
        /// <returns></returns>
        private static double[] Get_コピー数別混合比(double p_コピー数減衰率)
        {
            var l_重み = new double[C_コピー数の上限];
            var l_合計 = 0D;
            for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
            {
                l_重み[l_インデックス] = Math.Pow(p_コピー数減衰率, l_インデックス);
                l_合計 += l_重み[l_インデックス];
            }

            for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
            {
                l_重み[l_インデックス] /= l_合計;
            }

            return l_重み;
        }

        /// <summary>
        /// 1 つの初期値から EM を収束 (または反復上限) まで回す
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_総数"></param>
        /// <param name="p_初期λ"></param>
        /// <returns></returns>
        private static ヒストグラム試行結果? Get_単一試行(double[] p_出現回数, double[] p_頻度, double[] p_log階乗, double p_総数, double p_初期λ)
        {
            var l_λ = p_初期λ;
            var l_誤り平均 = Get_初期誤り平均(p_出現回数, p_頻度);
            var l_誤り混合比 = 0.5D;
            var l_コピー数減衰率 = 0.3D;
            var l_過分散 = C_過分散パラメータの初期値;
            var l_走査上限 = p_出現回数.Length;
            (p_出現回数, p_頻度) = Get_頻度のある区画(p_出現回数, p_頻度);
            var l_r誤り = new double[p_出現回数.Length];
            var l_rコピー = new double[C_コピー数の上限][];
            for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
            {
                l_rコピー[l_インデックス] = new double[p_出現回数.Length];
            }

            var l_前回対数尤度 = double.NegativeInfinity;
            var l_対数尤度 = double.NegativeInfinity;
            int l_反復数;
            for (l_反復数 = 1; l_反復数 <= C_最大反復数; l_反復数++)
            {
                var l_コピー数別混合比 = Get_コピー数別混合比(l_コピー数減衰率);
                var l_logガンマ = Get_logガンマテーブル(l_走査上限, p_出現回数, l_過分散);
                l_対数尤度 = Get_Estep(p_出現回数, p_頻度, p_log階乗, l_誤り平均, l_誤り混合比, l_λ, l_コピー数別混合比, l_過分散, l_logガンマ, l_r誤り, l_rコピー);
                if (double.IsNaN(l_対数尤度) || double.IsInfinity(l_対数尤度))
                {
                    return null;
                }

                if (!Is成功_更新_Mstep(p_出現回数, p_頻度, l_r誤り, l_rコピー, p_総数, ref l_誤り平均, ref l_誤り混合比, ref l_λ, ref l_コピー数減衰率))
                {
                    return null;
                }

                l_過分散 = Get_更新後の過分散(p_出現回数, p_頻度, l_rコピー, l_λ, l_過分散);
                var l_基準 = Math.Abs(l_前回対数尤度) < 1D ? 1D : Math.Abs(l_前回対数尤度);
                if (Math.Abs(l_対数尤度 - l_前回対数尤度) < C_収束判定 * l_基準)
                {
                    break;
                }

                l_前回対数尤度 = l_対数尤度;
            }

            return double.IsNaN(l_λ) || double.IsInfinity(l_λ) || l_λ < C_単一コピー平均の下限 ? null : new ヒストグラム試行結果(l_λ, l_誤り平均, l_誤り混合比, l_コピー数減衰率, l_過分散, l_対数尤度, l_反復数);
        }

        /// <summary>
        /// 負の二項分布 (平均 μ、過分散パラメータ r) の対数確率
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_μ">分布の平均</param>
        /// <param name="p_過分散">大きいほどポアソン分布に近づき、小さいほど裾が重くなる</param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_logガンマ">log Γ (c + r) の表</param>
        /// <param name="p_logガンマ過分散">log Γ (r)</param>
        /// <returns></returns>
        private static double Get_負の二項対数確率(double p_出現回数, double p_μ, double p_過分散, double[] p_log階乗, double[] p_logガンマ, double p_logガンマ過分散)
        {
            var l_和 = p_過分散 + p_μ;
            return p_logガンマ[(int)p_出現回数] - p_logガンマ過分散 - p_log階乗[(int)p_出現回数] + (p_過分散 * Math.Log(p_過分散 / l_和)) + (p_出現回数 * Math.Log(p_μ / l_和));
        }

        /// <summary>
        /// 出現回数 c に対する log Γ (c + r) の表 (p_出現回数 に現れる c の欄だけを埋める)
        /// </summary>
        /// <param name="p_走査上限"></param>
        /// <param name="p_出現回数">表を引く出現回数</param>
        /// <param name="p_過分散"></param>
        /// <returns></returns>
        private static double[] Get_logガンマテーブル(int p_走査上限, double[] p_出現回数, double p_過分散)
        {
            var l_表 = new double[p_走査上限 + 1];
            foreach (var l_c in p_出現回数)
            {
                l_表[(int)l_c] = SpecialFunctions.Get_対数ガンマ(l_c + p_過分散);
            }

            return l_表;
        }

        /// <summary>
        /// 頻度が 0 でない区画だけを残す (頻度 0 の区画は尤度にもパラメータの更新にも 0 しか足さないので、残しても結果は変わらない)
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <returns>頻度のある区画の出現回数と頻度</returns>
        private static (double[] A_出現回数, double[] A_頻度) Get_頻度のある区画(double[] p_出現回数, double[] p_頻度)
        {
            List<double> l_出現回数 = [];
            List<double> l_頻度 = [];
            for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
            {
                if (p_頻度[l_出現回数の番号] > 0D)
                {
                    l_出現回数.Add(p_出現回数[l_出現回数の番号]);
                    l_頻度.Add(p_頻度[l_出現回数の番号]);
                }
            }

            return ([.. l_出現回数], [.. l_頻度]);
        }

        /// <summary>
        /// 期待完全データ対数尤度を過分散パラメータについて最大化する方向へニュートン法で動かす
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_rコピー"></param>
        /// <param name="p_λ"></param>
        /// <param name="p_過分散">現在の値</param>
        /// <returns>更新後の過分散パラメータ</returns>
        private static double Get_更新後の過分散(double[] p_出現回数, double[] p_頻度, double[][] p_rコピー, double p_λ, double p_過分散)
        {
            var l_過分散 = p_過分散;
            for (var l_反復 = 0; l_反復 < C_過分散の更新反復数; l_反復++)
            {
                var l_ディガンマ過分散 = SpecialFunctions.Get_ディガンマ(l_過分散);
                var l_トリガンマ過分散 = SpecialFunctions.Get_トリガンマ(l_過分散);
                var l_ディガンマ = new double[p_出現回数.Length];
                var l_トリガンマ = new double[p_出現回数.Length];
                for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
                {
                    l_ディガンマ[l_出現回数の番号] = SpecialFunctions.Get_ディガンマ(p_出現回数[l_出現回数の番号] + l_過分散) - l_ディガンマ過分散;
                    l_トリガンマ[l_出現回数の番号] = SpecialFunctions.Get_トリガンマ(p_出現回数[l_出現回数の番号] + l_過分散) - l_トリガンマ過分散;
                }

                var l_勾配 = 0D;
                var l_曲率 = 0D;
                for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
                {
                    var l_μ = (l_インデックス + 1) * p_λ;
                    var l_和 = l_過分散 + l_μ;
                    var l_log比 = Math.Log(l_過分散 / l_和);
                    for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
                    {
                        var l_重み = p_頻度[l_出現回数の番号] * p_rコピー[l_インデックス][l_出現回数の番号];
                        if (l_重み <= 0D)
                        {
                            continue;
                        }

                        var l_c = p_出現回数[l_出現回数の番号];
                        l_勾配 += l_重み * (l_ディガンマ[l_出現回数の番号] + l_log比 + ((l_μ - l_c) / l_和));
                        l_曲率 += l_重み * (l_トリガンマ[l_出現回数の番号] + (1D / l_過分散) - (2D / l_和) + ((l_c - l_μ) / (l_和 * l_和)));
                    }
                }

                if (l_曲率 >= 0D)
                {
                    break;
                }

                var l_次 = l_過分散 - (l_勾配 / l_曲率);
                if (double.IsNaN(l_次) || l_次 < C_過分散パラメータの下限 || l_次 > C_過分散パラメータの上限)
                {
                    break;
                }

                var l_変化 = Math.Abs(l_次 - l_過分散);
                l_過分散 = l_次;
                if (l_変化 < 1e-6D * l_過分散)
                {
                    break;
                }
            }

            return l_過分散;
        }

        /// <summary>
        /// 誤り成分の初期平均
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <returns></returns>
        private static double Get_初期誤り平均(double[] p_出現回数, double[] p_頻度)
        {
            var l_上限 = Math.Min(20, p_出現回数.Length);
            var l_重み合計 = 0D;
            var l_加重和 = 0D;
            for (var l_インデックス = 0; l_インデックス < l_上限; l_インデックス++)
            {
                l_重み合計 += p_頻度[l_インデックス];
                l_加重和 += p_頻度[l_インデックス] * p_出現回数[l_インデックス];
            }

            return l_重み合計 > 0D ? Math.Max(1.5D, l_加重和 / l_重み合計) : 2.0D;
        }

        /// <summary>
        /// EM の初期値候補
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_走査上限"></param>
        /// <returns></returns>
        private static List<double> Get_初期λ候補(double[] p_出現回数, double[] p_頻度, int p_走査上限)
        {
            var l_極大インデックス = new List<int>();
            for (var l_インデックス = 1; l_インデックス < p_走査上限 - 1; l_インデックス++)
            {
                if (p_頻度[l_インデックス] > p_頻度[l_インデックス - 1] && p_頻度[l_インデックス] > p_頻度[l_インデックス + 1] && p_頻度[l_インデックス] > 0D)
                {
                    l_極大インデックス.Add(l_インデックス);
                }
            }

            var l_候補 = l_極大インデックス.OrderByDescending(i => p_頻度[i]).Take(C_局所極大候補の上限数).Select(i => p_出現回数[i]).ToList();
            for (var l_値 = C_単一コピー平均の下限; l_値 <= p_走査上限; l_値 *= 2D)
            {
                l_候補.Add(l_値);
            }

            return [.. l_候補.Where(x => x >= C_単一コピー平均の下限).Distinct()];
        }

        /// <summary>
        /// E-step
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_誤り平均"></param>
        /// <param name="p_誤り混合比"></param>
        /// <param name="p_λ"></param>
        /// <param name="p_コピー数別混合比"></param>
        /// <param name="p_過分散"></param>
        /// <param name="p_logガンマ"></param>
        /// <param name="p_r誤り">出現回数ごとの誤り成分への責任度、この呼び出しで書き込む</param>
        /// <param name="p_rコピー">出現回数・コピー数ごとの責任度、この呼び出しで書き込む</param>
        /// <returns></returns>
        private static double Get_Estep(double[] p_出現回数, double[] p_頻度, double[] p_log階乗, double p_誤り平均, double p_誤り混合比, double p_λ, double[] p_コピー数別混合比, double p_過分散, double[] p_logガンマ, double[] p_r誤り, double[][] p_rコピー)
        {
            var l_p = 1D / p_誤り平均;
            var l_log1マイナスp = Math.Log(Math.Max(1e-300D, 1D - l_p));
            var l_logP = Math.Log(Math.Max(1e-300D, l_p));
            var l_logw誤り = Math.Log(Math.Max(1e-300D, p_誤り混合比));
            var l_logw真 = Math.Log(Math.Max(1e-300D, 1D - p_誤り混合比));
            var l_対数尤度 = 0D;
            var l_項 = new double[1 + C_コピー数の上限];
            var (l_μ群, l_log混合比群) = Get_コピー数別の定数(p_λ, p_コピー数別混合比);
            var l_logガンマ過分散 = SpecialFunctions.Get_対数ガンマ(p_過分散);
            for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
            {
                var l_末尾配列 = p_出現回数[l_出現回数の番号];
                l_項[0] = l_logw誤り + (l_末尾配列 - 1D) * l_log1マイナスp + l_logP;
                for (var l_インデックス = 1; l_インデックス <= C_コピー数の上限; l_インデックス++)
                {
                    l_項[l_インデックス] = l_logw真 + l_log混合比群[l_インデックス - 1] + Get_負の二項対数確率(l_末尾配列, l_μ群[l_インデックス - 1], p_過分散, p_log階乗, p_logガンマ, l_logガンマ過分散);
                }

                var l_logP_c = Get_LogSumExp(l_項);
                if (p_頻度[l_出現回数の番号] > 0D)
                {
                    l_対数尤度 += p_頻度[l_出現回数の番号] * l_logP_c;
                }

                p_r誤り[l_出現回数の番号] = Math.Exp(l_項[0] - l_logP_c);
                for (var l_インデックス = 1; l_インデックス <= C_コピー数の上限; l_インデックス++)
                {
                    p_rコピー[l_インデックス - 1][l_出現回数の番号] = Math.Exp(l_項[l_インデックス] - l_logP_c);
                }
            }

            return l_対数尤度;
        }

        /// <summary>
        /// M-step
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_頻度"></param>
        /// <param name="p_r誤り"></param>
        /// <param name="p_rコピー"></param>
        /// <param name="p_総数"></param>
        /// <param name="p_誤り平均">更新後の誤り成分の平均</param>
        /// <param name="p_誤り混合比">更新後の誤り成分の混合比</param>
        /// <param name="p_λ">更新後の単一コピー平均</param>
        /// <param name="p_コピー数減衰率">更新後のコピー数別混合比の減衰率</param>
        /// <returns></returns>
        private static bool Is成功_更新_Mstep(double[] p_出現回数, double[] p_頻度, double[] p_r誤り, double[][] p_rコピー, double p_総数, ref double p_誤り平均, ref double p_誤り混合比, ref double p_λ, ref double p_コピー数減衰率)
        {
            var l_誤りの重み合計 = 0D;
            var l_誤りの加重カウント合計 = 0D;
            for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
            {
                var l_終点 = p_頻度[l_出現回数の番号] * p_r誤り[l_出現回数の番号];
                l_誤りの重み合計 += l_終点;
                l_誤りの加重カウント合計 += l_終点 * p_出現回数[l_出現回数の番号];
            }

            var l_コピー別重み合計 = new double[C_コピー数の上限];
            var l_コピー別加重カウント合計 = new double[C_コピー数の上限];
            var l_ゲノム成分の重み合計 = 0D;
            for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
            {
                for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
                {
                    var l_終点 = p_頻度[l_出現回数の番号] * p_rコピー[l_インデックス][l_出現回数の番号];
                    l_コピー別重み合計[l_インデックス] += l_終点;
                    l_コピー別加重カウント合計[l_インデックス] += l_終点 * p_出現回数[l_出現回数の番号];
                }

                l_ゲノム成分の重み合計 += l_コピー別重み合計[l_インデックス];
            }

            if (l_誤りの重み合計 <= 0D || l_ゲノム成分の重み合計 <= 0D)
            {
                return false;
            }

            p_誤り混合比 = l_誤りの重み合計 / p_総数;
            p_誤り平均 = Math.Max(1D, l_誤りの加重カウント合計 / l_誤りの重み合計);
            var l_分子 = 0D;
            var l_コピー数の加重合計 = 0D;
            for (var l_インデックス = 0; l_インデックス < C_コピー数の上限; l_インデックス++)
            {
                l_分子 += l_コピー別加重カウント合計[l_インデックス];
                l_コピー数の加重合計 += (l_インデックス + 1) * l_コピー別重み合計[l_インデックス];
            }

            if (l_コピー数の加重合計 <= 0D)
            {
                return false;
            }

            p_λ = l_分子 / l_コピー数の加重合計;
            var l_平均コピー数 = l_コピー数の加重合計 / l_ゲノム成分の重み合計;
            p_コピー数減衰率 = Math.Clamp(1D - 1D / Math.Max(1D, l_平均コピー数), 1e-6D, 1D - 1e-6D);
            return true;
        }

        /// <summary>
        /// 最終パラメータでの、各出現回数における事後誤り確率 P (誤り成分 | c)
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_log階乗"></param>
        /// <param name="p_誤り平均"></param>
        /// <param name="p_誤り混合比"></param>
        /// <param name="p_λ"></param>
        /// <param name="p_コピー数別混合比"></param>
        /// <param name="p_過分散"></param>
        /// <returns></returns>
        private static double[] Get_事後誤り確率(double[] p_出現回数, double[] p_log階乗, double p_誤り平均, double p_誤り混合比, double p_λ, double[] p_コピー数別混合比, double p_過分散)
        {
            var l_p = 1.0D / p_誤り平均;
            var l_log1マイナスp = Math.Log(Math.Max(1e-300D, 1D - l_p));
            var l_logP = Math.Log(Math.Max(1e-300D, l_p));
            var l_logw誤り = Math.Log(Math.Max(1e-300D, p_誤り混合比));
            var l_logw真 = Math.Log(Math.Max(1e-300D, 1D - p_誤り混合比));
            var l_結果 = new double[p_出現回数.Length];
            var l_項 = new double[1 + C_コピー数の上限];
            var (l_μ群, l_log混合比群) = Get_コピー数別の定数(p_λ, p_コピー数別混合比);
            var l_logガンマ = Get_logガンマテーブル(p_出現回数.Length, p_出現回数, p_過分散);
            var l_logガンマ過分散 = SpecialFunctions.Get_対数ガンマ(p_過分散);
            for (var l_出現回数の番号 = 0; l_出現回数の番号 < p_出現回数.Length; l_出現回数の番号++)
            {
                var l_末尾配列 = p_出現回数[l_出現回数の番号];
                l_項[0] = l_logw誤り + (l_末尾配列 - 1D) * l_log1マイナスp + l_logP;
                for (var l_インデックス = 1; l_インデックス <= C_コピー数の上限; l_インデックス++)
                {
                    l_項[l_インデックス] = l_logw真 + l_log混合比群[l_インデックス - 1] + Get_負の二項対数確率(l_末尾配列, l_μ群[l_インデックス - 1], p_過分散, p_log階乗, l_logガンマ, l_logガンマ過分散);
                }

                var l_logP_c = Get_LogSumExp(l_項);
                l_結果[l_出現回数の番号] = Math.Exp(l_項[0] - l_logP_c);
            }

            return l_結果;
        }

        /// <summary>
        /// コピー数ごとの平均、その対数、混合比の対数
        /// </summary>
        /// <param name="p_λ"></param>
        /// <param name="p_コピー数別混合比"></param>
        /// <returns></returns>
        private static (double[] A_μ群, double[] A_log混合比群) Get_コピー数別の定数(double p_λ, double[] p_コピー数別混合比)
        {
            var l_μ群 = new double[C_コピー数の上限];
            var l_log混合比群 = new double[C_コピー数の上限];
            for (var l_インデックス = 1; l_インデックス <= C_コピー数の上限; l_インデックス++)
            {
                l_μ群[l_インデックス - 1] = l_インデックス * p_λ;
                l_log混合比群[l_インデックス - 1] = Math.Log(Math.Max(1e-300D, p_コピー数別混合比[l_インデックス - 1]));
            }

            return (l_μ群, l_log混合比群);
        }

        /// <summary>
        /// 対数のまま和を取る
        /// </summary>
        /// <param name="p_対数値">足し合わせる対数値</param>
        /// <returns>和の対数</returns>
        private static double Get_LogSumExp(double[] p_対数値)
        {
            var l_最大 = p_対数値.Max();
            if (double.IsNegativeInfinity(l_最大))
            {
                return double.NegativeInfinity;
            }

            var l_合計 = 0D;
            foreach (var l_値 in p_対数値)
            {
                l_合計 += Math.Exp(l_値 - l_最大);
            }

            return l_最大 + Math.Log(l_合計);
        }

        /// <summary>
        /// c=0..p_上限 の log (c!) の表
        /// </summary>
        /// <param name="p_上限"></param>
        /// <returns></returns>
        private static double[] Get_log階乗テーブル(int p_上限)
        {
            var l_表 = new double[p_上限 + 1];
            l_表[0] = 0D;
            for (var l_インデックス = 1; l_インデックス <= p_上限; l_インデックス++)
            {
                l_表[l_インデックス] = l_表[l_インデックス - 1] + Math.Log(l_インデックス);
            }

            return l_表;
        }

        #endregion
    }
}
