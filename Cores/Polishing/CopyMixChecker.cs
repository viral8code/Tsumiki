using Tsumiki.Commons;
using Tsumiki.Cores.Mapping;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Mapping;
using Tsumiki.Models.Polishing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Polishing
{
    /// <summary>
    /// ポリッシュの書き換えの候補ごとに、候補の位置に載るリードを置き直し、書き換える塩基と今の塩基のリードが配列とどこで揃って食い違うかを数える
    /// </summary>
    internal static class CopyMixChecker
    {
        #region 定数

        /// <summary>
        /// リードを選ぶ種の長さ
        /// </summary>
        private const int C_種長 = 21;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 候補の位置の両脇の種を含むリードを 1 回目と同じ置き方で置き直し、候補ごとの集計を返す
        /// </summary>
        /// <param name="p_候補群">書き換えの候補</param>
        /// <param name="p_配列群">書き換える前の配列</param>
        /// <param name="p_マッパー">1 回目と同じマッパー</param>
        /// <param name="p_リードのパス群">リードのファイル</param>
        /// <param name="p_窓の片側">候補の位置から片側に見る長さ</param>
        /// <param name="p_スレッド数">使うスレッドの数</param>
        /// <returns>候補と同じ順の集計</returns>
        public static List<写しの見分けの集計> Get_集計群(IReadOnlyList<ポリッシュの書き換え候補> p_候補群, List<char[]> p_配列群, ReadMapper p_マッパー, string[] p_リードのパス群, int p_窓の片側, int p_スレッド数)
        {
            var l_集計群 = p_候補群.Select(x => new 写しの見分けの集計(x, p_窓の片側, p_配列群[x.A_配列番号].Length)).ToList();
            var l_配列ごとの集計群 = l_集計群.GroupBy(static x => x.A_候補.A_配列番号).ToDictionary(static x => x.Key, static x => x.ToArray());
            var l_種集合 = Get_種集合(p_候補群, p_配列群, p_窓の片側);
            ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * 256, FastqReader.Get_生リード列(p_リードのパス群), (l_リード, _) =>
            {
                if (!Is種を含む(l_リード, l_種集合))
                {
                    return;
                }

                var l_配置 = p_マッパー.Get_配置(l_リード);
                if (!Polisher.Is投票に使う配置(l_配置) || !l_配列ごとの集計群.TryGetValue(l_配置.A_配列番号, out var l_候補の集計群))
                {
                    return;
                }

                V_加算_リード(l_リード, l_配置, p_配列群[l_配置.A_配列番号], l_候補の集計群);
            });
            return l_集計群;
        }

        /// <summary>
        /// 候補ごとに、書き換える塩基のリードを別の写しとみて書き換えを止めるかを決める。止める条件を満たしても、連れた候補で今の塩基のリードに連れた違いがあれば止めない。票が割れた候補は、今の塩基のリードを別の写しとみなければ止める
        /// </summary>
        /// <param name="p_集計群">候補ごとの集計</param>
        /// <param name="p_最少本数">今の塩基のリードに要る本数 (票が割れた候補では、書き換える塩基のリードに要る本数と、今の塩基のリードの揃った連れた違いに要る本数)</param>
        /// <param name="p_最少占有率">票が割れた候補で、今の塩基のリードの揃った連れた違いに要る割合</param>
        /// <returns>集計と同じ順の結果</returns>
        public static 写しの見分けの結果[] Get_見分けの結果群(IReadOnlyList<写しの見分けの集計> p_集計群, int p_最少本数, double p_最少占有率)
        {
            var l_位置の集計 = p_集計群.Where(static x => !x.A_候補.A_Is票が割れた).ToDictionary(static x => (x.A_候補.A_配列番号, x.A_候補.A_位置));
            var l_結果群 = new 写しの見分けの結果[p_集計群.Count];
            for (var l_集計群の番号 = 0; l_集計群の番号 < p_集計群.Count; l_集計群の番号++)
            {
                var l_集計 = p_集計群[l_集計群の番号];
                if (l_集計.A_候補.A_Is票が割れた)
                {
                    l_結果群[l_集計群の番号] = new 写しの見分けの結果(!l_集計.Is今の塩基が別の写しのリード(p_最少本数, p_最少占有率), -1);
                    continue;
                }

                if (!l_集計.Is別の写しのリード(p_最少本数))
                {
                    l_結果群[l_集計群の番号] = new 写しの見分けの結果(false, -1);
                    continue;
                }

                var l_揃わない候補の位置 = -1;
                foreach (var (l_位置, l_塩基) in l_集計.Get_連れた違い群(true))
                {
                    if (l_位置の集計.TryGetValue((l_集計.A_候補.A_配列番号, l_位置), out var l_連れた候補) && l_連れた候補.A_候補.A_書き換える塩基 == l_塩基 && l_連れた候補.Get_連れた違いの数(false) > 0)
                    {
                        l_揃わない候補の位置 = l_位置;
                        break;
                    }
                }

                l_結果群[l_集計群の番号] = new 写しの見分けの結果(l_揃わない候補の位置 < 0, l_揃わない候補の位置);
            }

            return l_結果群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 候補の位置の両脇の配列にある種 (両向き)
        /// </summary>
        /// <param name="p_候補群">書き換えの候補</param>
        /// <param name="p_配列群">書き換える前の配列</param>
        /// <param name="p_窓の片側">候補の位置から片側に見る長さ</param>
        /// <returns>種の集合</returns>
        private static HashSet<KmerKey> Get_種集合(IReadOnlyList<ポリッシュの書き換え候補> p_候補群, List<char[]> p_配列群, int p_窓の片側)
        {
            HashSet<KmerKey> l_種集合 = [];
            foreach (var l_候補 in p_候補群)
            {
                var l_配列 = p_配列群[l_候補.A_配列番号];
                var l_開始 = Math.Max(0, l_候補.A_位置 - p_窓の片側);
                var l_終了 = Math.Min(l_配列.Length, l_候補.A_位置 + p_窓の片側 + 1);
                var l_窓 = new string(l_配列, l_開始, l_終了 - l_開始);
                foreach (var l_向きの窓 in new[] { l_窓, Util.V_逆相補_曖昧塩基あり(l_窓) })
                {
                    var l_転がし = new 順鎖Kmer転がし(C_種長);
                    foreach (var l_塩基 in l_向きの窓)
                    {
                        if (l_転がし.Is成功_追加(l_塩基, out var l_種))
                        {
                            _ = l_種集合.Add(l_種);
                        }
                    }
                }
            }

            return l_種集合;
        }

        /// <summary>
        /// リードが種を 1 つでも含むか
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_種集合">候補の窓の種</param>
        /// <returns></returns>
        private static bool Is種を含む(string p_リード, HashSet<KmerKey> p_種集合)
        {
            var l_転がし = new 順鎖Kmer転がし(C_種長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_転がし.Is成功_追加(l_塩基, out var l_種) && p_種集合.Contains(l_種))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 置いたリードを、そのリードが候補の位置に載る候補の集計に加える
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_配置">リードの配置</param>
        /// <param name="p_配列">書き換える前の配列</param>
        /// <param name="p_候補の集計群">リードを置いた配列にある候補の集計</param>
        private static void V_加算_リード(string p_リード, リード配置 p_配置, char[] p_配列, 写しの見分けの集計[] p_候補の集計群)
        {
            var l_位置群 = p_配置.A_整列位置群;
            var l_最初 = l_位置群[0].A_参照位置;
            var l_最後 = l_位置群[^1].A_参照位置;
            foreach (var l_集計 in p_候補の集計群)
            {
                var l_候補 = l_集計.A_候補;
                if (l_候補.A_位置 < l_最初 || l_候補.A_位置 > l_最後)
                {
                    continue;
                }

                var l_番号 = Get_参照位置の番号(l_位置群, l_候補.A_位置);
                var l_塩基ID = l_番号 < 0 ? Consts.無効な塩基 : Get_リードの塩基ID(p_リード, l_位置群[l_番号], p_配置.A_Is逆鎖);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    continue;
                }

                var l_塩基 = Util.Get_塩基文字(l_塩基ID);
                if (l_塩基 != l_候補.A_書き換える塩基 && l_塩基 != l_候補.A_今の塩基)
                {
                    continue;
                }

                var l_Is書き換える塩基 = l_塩基 == l_候補.A_書き換える塩基;
                l_集計.V_加算_本数(l_Is書き換える塩基);
                foreach (var l_整列位置 in l_位置群)
                {
                    if (!l_集計.Is窓の中(l_整列位置.A_参照位置))
                    {
                        continue;
                    }

                    var l_リードの塩基ID = Get_リードの塩基ID(p_リード, l_整列位置, p_配置.A_Is逆鎖);
                    var l_配列の塩基ID = Util.Get_塩基ID(p_配列[l_整列位置.A_参照位置]);
                    if (l_リードの塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T || l_配列の塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        continue;
                    }

                    l_集計.V_加算_位置(l_Is書き換える塩基, l_整列位置.A_参照位置, l_リードの塩基ID, l_リードの塩基ID != l_配列の塩基ID);
                }
            }
        }

        /// <summary>
        /// 整列の位置群から、配列上の位置が p_参照位置 の要素の番号を二分探索で探す
        /// </summary>
        /// <param name="p_位置群">配列上の位置の昇順に並んだ整列</param>
        /// <param name="p_参照位置">探す配列上の位置</param>
        /// <returns>番号、その位置が整列に入っていなければ -1</returns>
        private static int Get_参照位置の番号(IReadOnlyList<整列位置> p_位置群, int p_参照位置)
        {
            var l_下 = 0;
            var l_上 = p_位置群.Count - 1;
            while (l_下 <= l_上)
            {
                var l_中 = (l_下 + l_上) >> 1;
                var l_位置 = p_位置群[l_中].A_参照位置;
                if (l_位置 == p_参照位置)
                {
                    return l_中;
                }

                if (l_位置 < p_参照位置)
                {
                    l_下 = l_中 + 1;
                }
                else
                {
                    l_上 = l_中 - 1;
                }
            }

            return -1;
        }

        /// <summary>
        /// 整列した位置のリードの塩基を、配列の向きに直して返す
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_整列位置">整列した位置</param>
        /// <param name="p_Is逆鎖">リードを逆向きに置いたか</param>
        /// <returns>塩基 ID、A・C・G・T 以外ならそのまま</returns>
        private static byte Get_リードの塩基ID(string p_リード, 整列位置 p_整列位置, bool p_Is逆鎖)
        {
            var l_塩基ID = Util.Get_塩基ID(p_リード[p_整列位置.A_リード位置]);
            return p_Is逆鎖 && l_塩基ID is >= Consts.塩基ID.A and <= Consts.塩基ID.T ? Util.Get_相補塩基ID(l_塩基ID) : l_塩基ID;
        }

        #endregion
    }
}
