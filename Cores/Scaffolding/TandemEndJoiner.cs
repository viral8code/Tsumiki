using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 縦列反復などで切れた両端を、間の長さを決めずに長さ不明のギャップで繋ぐ<br/>
    /// 端からリードの k-mer を辿り、届くほかの配列の端が互いに相手だけで、辿った範囲に輪があるか、両方の配列が反復ほど深くない組を選ぶ<br/>
    /// 配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class TandemEndJoiner
    {
        #region 定数

        /// <summary>
        /// 辿る k-mer の長さ
        /// </summary>
        internal const int C_k長 = 91;

        /// <summary>
        /// 辿ってよい k-mer のリードでの出現数の下限
        /// </summary>
        private const int C_出現数の下限 = 3;

        /// <summary>
        /// 出現数を数える上限 (枝の比べ方が変わらない程度に大きくする)
        /// </summary>
        private const int C_出現数の上限 = 1_000;

        /// <summary>
        /// 枝分かれで、最も多い枝の出現数のこの分の 1 に満たない枝を捨てる
        /// </summary>
        private const int C_捨てる枝の比 = 10;

        /// <summary>
        /// 端から辿る長さの上限
        /// </summary>
        private const int C_辿る長さの上限 = 3_000;

        /// <summary>
        /// 1 つの端から辿る k-mer の数の上限
        /// </summary>
        private const int C_辿る数の上限 = 5_000;

        /// <summary>
        /// 端の近くとして通り抜けてよい k-mer の、端からの距離の上限
        /// </summary>
        private const int C_端の近く = 400;

        /// <summary>
        /// 端の k-mer がリードに足りないとき、内へずらす長さの上限 (この値は含まない)
        /// </summary>
        private const int C_端からずらす上限 = 200;

        /// <summary>
        /// 端を辿る対象の配列の最短の長さ
        /// </summary>
        private const int C_対象の最短長 = 500;

        /// <summary>
        /// 輪の無い組を繋ぐ配列の、全配列の深さに対する比の上限 (1 コピーと 2 コピーの中間)
        /// </summary>
        private const double C_深さの比の上限 = 1.5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 互いに相手の端だけに届く組を長さ不明のギャップで繋ぎ、鎖にして配列を書き出す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_スレッド数">端を辿るスレッド数 (結果は変わらない)</param>
        /// <param name="p_統計">繋いだ結果の統計</param>
        /// <returns>繋いだ後の配列の ID と配列 (鎖に入らなかった配列は元のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_スレッド数, out 縦列反復の端を繋いだ統計 p_統計)
        {
            var l_頂点 = ReadWalkJoiner.Get_頂点群(p_配列群);
            var l_組群 = Get_組群(p_配列群, l_頂点, p_索引, p_スレッド数, out var l_対象の端数, out var l_輪の無い組数, out var l_深い組数);
            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            var l_印 = new string(Consts.塩基コード.N, FinalAssemblyPipeline.C_長さ不明のギャップ長);
            foreach (var (l_u, l_x) in l_組群)
            {
                l_出る[l_u] = (l_x, 0, l_印, 0);
                l_出る[l_x ^ 1] = (l_u ^ 1, 0, l_印, 0);
                l_入る[l_x] = l_u;
                l_入る[l_u ^ 1] = l_x ^ 1;
            }

            var l_書き出した配列群 = ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out var l_繋いだ組数);
            p_統計 = new 縦列反復の端を繋いだ統計(l_対象の端数, l_組群.Count, l_繋いだ組数, l_輪の無い組数, l_深い組数);
            return l_書き出した配列群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 繋ぐ両端の組を、頂点の番号の順に返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_スレッド数">端を辿るスレッド数</param>
        /// <param name="p_対象の端数">辿った端の数</param>
        /// <param name="p_輪の無い組数">返す組のうち、辿った範囲に輪が無い組の数</param>
        /// <param name="p_深い組数">輪が無く、どちらかの配列が深いので返さない組の数</param>
        /// <returns>組 (u の末尾の先に x の先頭が続く。u &lt; x^1 の向きのものだけ)</returns>
        private static List<(int A_u, int A_x)> Get_組群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, string[] p_頂点, ReadMinimizerIndex p_索引, int p_スレッド数, out int p_対象の端数, out int p_輪の無い組数, out int p_深い組数)
        {
            var l_対象 = p_頂点.Select((x, l_番号) => x.Length >= C_対象の最短長 && !Util.Is環状の名前(p_配列群[l_番号 / 2].A_ID)).ToArray();
            var l_先頭の表 = Get_先頭の表(p_頂点);
            var l_範囲群 = new 端から辿った範囲?[p_頂点.Length];
            _ = Parallel.For(0, p_頂点.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, u =>
            {
                l_範囲群[u] = l_対象[u] ? Get_辿った範囲(p_頂点[u], u, l_先頭の表, p_索引) : null;
            });

            List<(int A_u, int A_x)> l_候補群 = [];
            for (var l_u = 0; l_u < p_頂点.Length; l_u++)
            {
                if (l_範囲群[l_u] is { } l_範囲 && l_u < (l_範囲.A_届いた頂点 ^ 1) && l_範囲群[l_範囲.A_届いた頂点 ^ 1]?.A_届いた頂点 == (l_u ^ 1))
                {
                    l_候補群.Add((l_u, l_範囲.A_届いた頂点));
                }
            }

            var l_中ほどへ入った = Get_中ほどへ入った頂点群(p_頂点, l_範囲群, [.. l_候補群.SelectMany(static x => new[] { x.A_u, x.A_x ^ 1, })]);
            _ = l_候補群.RemoveAll(x => l_中ほどへ入った.Contains(x.A_u) || l_中ほどへ入った.Contains(x.A_x ^ 1));
            p_対象の端数 = l_対象.Count(static x => x);
            var l_輪の無い組群 = l_候補群.Where(x => !l_範囲群[x.A_u]!.Has輪 && !l_範囲群[x.A_x ^ 1]!.Has輪).ToHashSet();
            var l_深い配列群 = Get_深い配列群(p_配列群, [.. l_輪の無い組群.SelectMany(static x => new[] { x.A_u / 2, x.A_x / 2, }).Distinct()], p_索引);
            p_深い組数 = l_候補群.RemoveAll(x => l_輪の無い組群.Contains(x) && (l_深い配列群.Contains(x.A_u / 2) || l_深い配列群.Contains(x.A_x / 2)));
            p_輪の無い組数 = l_輪の無い組群.Count - p_深い組数;
            return l_候補群;
        }

        /// <summary>
        /// 全配列の深さに対する比が上限を超える配列を求める (反復がまとまった配列とみなす)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_調べる配列群">調べる配列の番号</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>深い配列の番号</returns>
        private static HashSet<int> Get_深い配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, int[] p_調べる配列群, ReadMinimizerIndex p_索引)
        {
            if (p_調べる配列群.Length == 0)
            {
                return [];
            }

            var l_基準 = ErrorFragmentRemover.Get_中央の本数([.. p_配列群.Where(static x => x.A_配列.Length >= C_対象の最短長 && !Util.Is環状の名前(x.A_ID)).Select(static x => x.A_配列)], p_索引);
            return [.. p_調べる配列群.Where(x => ErrorFragmentRemover.Get_中央の本数([p_配列群[x].A_配列], p_索引) > C_深さの比の上限 * l_基準)];
        }

        /// <summary>
        /// 対象の最短長以上の頂点の、先頭の近くの k-mer から、頂点と先頭からの距離への表を作る
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <returns>向き付きの k-mer から、頂点と先頭からの距離への表</returns>
        private static Dictionary<string, List<(int A_頂点, int A_距離)>> Get_先頭の表(string[] p_頂点)
        {
            Dictionary<string, List<(int A_頂点, int A_距離)>> l_表 = [];
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                var l_配列 = p_頂点[l_頂点の番号];
                if (l_配列.Length < C_対象の最短長)
                {
                    continue;
                }

                for (var l_距離 = 0; l_距離 <= C_端の近く && l_距離 + C_k長 <= l_配列.Length; l_距離++)
                {
                    var l_kmer = l_配列.Substring(l_距離, C_k長);
                    if (!l_表.TryGetValue(l_kmer, out var l_場所群))
                    {
                        l_場所群 = [];
                        l_表[l_kmer] = l_場所群;
                    }

                    l_場所群.Add((l_頂点の番号, l_距離));
                }
            }

            return l_表;
        }

        /// <summary>
        /// 頂点の末尾からリードの k-mer を幅優先で辿り、届く範囲を求める<br/>
        /// ほかの頂点の先頭の近くは通り抜け、その範囲を過ぎたら止める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_番号">頂点の番号</param>
        /// <param name="p_先頭の表">先頭の近くの k-mer の表</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>辿った範囲、端がリードに無いか、上限を超えるか、届く頂点がただ 1 つでなければ null</returns>
        private static 端から辿った範囲? Get_辿った範囲(string p_頂点, int p_番号, Dictionary<string, List<(int A_頂点, int A_距離)>> p_先頭の表, ReadMinimizerIndex p_索引)
        {
            if (Get_始まりのkmer(p_頂点, p_索引) is not { } l_始まり)
            {
                return null;
            }

            Dictionary<string, int> l_歩数 = new() { [l_始まり] = 0 };
            Dictionary<string, List<string>> l_隣 = [];
            Queue<string> l_待ち = new([l_始まり]);
            int? l_届いた頂点 = null;
            while (l_待ち.TryDequeue(out var l_kmer))
            {
                List<string> l_続き群 = [];
                l_隣[l_kmer] = l_続き群;
                foreach (var l_次 in Get_次のkmer群(l_kmer, p_索引))
                {
                    var l_Is止める = false;
                    foreach (var (l_頂点, l_距離) in p_先頭の表.TryGetValue(l_次, out var l_場所群) ? l_場所群 : [])
                    {
                        if (l_頂点 == p_番号)
                        {
                            continue;
                        }

                        if ((l_届いた頂点 ??= l_頂点) != l_頂点)
                        {
                            return null;
                        }

                        l_Is止める |= l_距離 == C_端の近く;
                    }

                    if (l_Is止める)
                    {
                        continue;
                    }

                    l_続き群.Add(l_次);
                    if (l_歩数.ContainsKey(l_次))
                    {
                        continue;
                    }

                    if (l_歩数[l_kmer] >= C_辿る長さの上限 || l_歩数.Count >= C_辿る数の上限)
                    {
                        return null;
                    }

                    l_歩数[l_次] = l_歩数[l_kmer] + 1;
                    l_待ち.Enqueue(l_次);
                }
            }

            return l_届いた頂点 is { } l_先 ? new 端から辿った範囲(l_先, Has輪(l_隣), [.. l_隣.Keys]) : null;
        }

        /// <summary>
        /// 頂点の末尾の k-mer を、リードに足りるまで内へずらして求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>始まりの k-mer、無ければ null</returns>
        private static string? Get_始まりのkmer(string p_頂点, ReadMinimizerIndex p_索引)
        {
            for (var l_ずれ = 0; l_ずれ < C_端からずらす上限 && l_ずれ + C_k長 <= p_頂点.Length; l_ずれ++)
            {
                var l_kmer = p_頂点.AsSpan(p_頂点.Length - l_ずれ - C_k長, C_k長);
                if (l_kmer.IndexOfAnyExcept(Consts.塩基文字) < 0 && p_索引.Get_出現数(l_kmer, C_出現数の下限) >= C_出現数の下限)
                {
                    return l_kmer.ToString();
                }
            }

            return null;
        }

        /// <summary>
        /// リードで続く次の k-mer を求める (出現数が下限に足りないものと、最も多い枝に比べて少ないものは捨てる)
        /// </summary>
        /// <param name="p_kmer">今の k-mer</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>次の k-mer</returns>
        private static List<string> Get_次のkmer群(string p_kmer, ReadMinimizerIndex p_索引)
        {
            var l_候補群 = Consts.塩基文字.ToArray().Select(x => string.Concat(p_kmer.AsSpan(1), [x])).Select(x => (A_kmer: x, A_数: p_索引.Get_出現数(x, C_出現数の上限))).ToArray();
            var l_最多 = l_候補群.Max(static x => x.A_数);
            return [.. l_候補群.Where(x => x.A_数 >= C_出現数の下限 && x.A_数 * C_捨てる枝の比 >= l_最多).Select(static x => x.A_kmer)];
        }

        /// <summary>
        /// 辿った範囲に輪があるか (入る辺の無い k-mer を外していき、外せないものが残るか)
        /// </summary>
        /// <param name="p_隣">k-mer ごとの続く k-mer</param>
        /// <returns>輪があれば true</returns>
        private static bool Has輪(Dictionary<string, List<string>> p_隣)
        {
            var l_入る数 = p_隣.Keys.ToDictionary(static x => x, static _ => 0);
            foreach (var l_続き in p_隣.Values.SelectMany(static x => x))
            {
                l_入る数[l_続き]++;
            }

            Stack<string> l_外せる = new(l_入る数.Where(static x => x.Value == 0).Select(static x => x.Key));
            var l_外した数 = 0;
            while (l_外せる.TryPop(out var l_kmer))
            {
                l_外した数++;
                foreach (var l_続き in p_隣[l_kmer])
                {
                    if (--l_入る数[l_続き] == 0)
                    {
                        l_外せる.Push(l_続き);
                    }
                }
            }

            return l_外した数 < p_隣.Count;
        }

        /// <summary>
        /// 辿った範囲の k-mer が、自分の末尾の近くとほかの頂点の先頭の近くのほかに、対象の最短長以上の配列に出る頂点を求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_範囲群">頂点ごとの辿った範囲</param>
        /// <param name="p_調べる頂点群">調べる頂点の番号</param>
        /// <returns>配列の中ほどへ入った頂点の番号</returns>
        private static HashSet<int> Get_中ほどへ入った頂点群(string[] p_頂点, 端から辿った範囲?[] p_範囲群, List<int> p_調べる頂点群)
        {
            HashSet<int> l_入った = [];
            Dictionary<string, List<int>> l_通った頂点の表 = [];
            foreach (var l_番号 in p_調べる頂点群)
            {
                foreach (var l_kmer in p_範囲群[l_番号]!.A_kmer群)
                {
                    if (!l_通った頂点の表.TryGetValue(l_kmer, out var l_番号群))
                    {
                        l_番号群 = [];
                        l_通った頂点の表[l_kmer] = l_番号群;
                    }

                    l_番号群.Add(l_番号);
                }
            }

            if (l_通った頂点の表.Count == 0)
            {
                return l_入った;
            }

            var l_探す = l_通った頂点の表.GetAlternateLookup<ReadOnlySpan<char>>();
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                var l_配列 = p_頂点[l_頂点の番号];
                if (l_配列.Length < C_対象の最短長)
                {
                    continue;
                }

                for (var l_位置 = 0; l_位置 + C_k長 <= l_配列.Length; l_位置++)
                {
                    if (!l_探す.TryGetValue(l_配列.AsSpan(l_位置, C_k長), out var l_番号群))
                    {
                        continue;
                    }

                    foreach (var l_番号 in l_番号群)
                    {
                        var l_Is端の近く = l_番号 == l_頂点の番号 ? l_位置 >= l_配列.Length - C_k長 - C_端の近く : l_位置 <= C_端の近く;
                        if (!l_Is端の近く)
                        {
                            _ = l_入った.Add(l_番号);
                        }
                    }
                }
            }

            return l_入った;
        }

        #endregion
    }
}
