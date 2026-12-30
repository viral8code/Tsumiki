using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 縦列反復などで切れた両端を、間の長さを決めずに長さ不明のギャップで繋ぐ<br/>
    /// 端からリードの k-mer を辿り、届くほかの配列の端が互いに相手だけで、両方の配列が反復ほど深くない組を選ぶ<br/>
    /// k-mer は決まった長さと、それよりリード長に近い長さの 2 通りで辿る。決まった組は、出現数の少ない枝まで辿ってもほかの端に届かないものだけを使う<br/>
    /// 配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class TandemEndJoiner
    {
        #region 定数

        /// <summary>
        /// 辿る k-mer の短いほうの長さ (長いほうは、この長さとリード長の中間)
        /// </summary>
        internal const int C_短いk長 = 91;

        /// <summary>
        /// 辿ってよい k-mer のリードでの出現数の下限
        /// </summary>
        private const int C_出現数の下限 = 3;

        /// <summary>
        /// 決まった相手を確かめるときの、出現数の下限 (浅いデータや長い k-mer では、本物の枝も 3 回に届かないことがある)
        /// </summary>
        private const int C_確かめる出現数の下限 = 1;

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
        /// 繋ぐ配列の、全配列の深さに対する比の上限 (1 コピーと 2 コピーの中間)
        /// </summary>
        private const double C_深さの比の上限 = 1.5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 互いに相手の端だけに届く組を長さ不明のギャップで繋ぎ、鎖にして配列を書き出す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0 (短いほうの長さだけで辿る)</param>
        /// <param name="p_スレッド数">端を辿るスレッド数 (結果は変わらない)</param>
        /// <param name="p_統計">繋いだ結果の統計</param>
        /// <returns>繋いだ後の配列の ID と配列 (鎖に入らなかった配列は元のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_リード長, int p_スレッド数, out 縦列反復の端を繋いだ統計 p_統計)
        {
            var l_頂点 = ReadWalkJoiner.Get_頂点群(p_配列群);
            var l_対象 = l_頂点.Select((x, l_番号) => x.Length >= C_対象の最短長 && !Util.Is環状の名前(p_配列群[l_番号 / 2].A_ID)).ToArray();
            var l_k長群 = Get_辿るk長群(p_リード長);
            var l_組群 = Get_食い違わない組群([.. l_k長群.Select(x => Get_互いに届く組群(l_頂点, l_対象, p_索引, x, p_スレッド数))], out var l_食い違う組数);
            V_除く_深い組(l_組群, p_配列群, p_索引, out var l_輪の無い組数, out var l_深い組数);
            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            var l_印 = new string(Consts.塩基コード.N, FinalAssemblyPipeline.C_長さ不明のギャップ長);
            foreach (var (l_u, l_x, _) in l_組群)
            {
                l_出る[l_u] = (l_x, 0, l_印, 0);
                l_出る[l_x ^ 1] = (l_u ^ 1, 0, l_印, 0);
                l_入る[l_x] = l_u;
                l_入る[l_u ^ 1] = l_x ^ 1;
            }

            var l_書き出した配列群 = ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out var l_繋いだ組数);
            p_統計 = new 縦列反復の端を繋いだ統計(l_対象.Count(static x => x), l_組群.Count, l_繋いだ組数, l_輪の無い組数, l_深い組数, l_食い違う組数, l_k長群);
            return l_書き出した配列群;
        }

        /// <summary>
        /// 辿る k-mer の長さを決める (短いほうの長さと、それとリード長の中間の奇数)
        /// </summary>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        /// <returns>辿る k-mer の長さ (中間が短いほうより長くならなければ、短いほうだけ)</returns>
        internal static int[] Get_辿るk長群(int p_リード長)
        {
            var l_長いk長 = (C_短いk長 + ((p_リード長 - C_短いk長) / 2)) | 1;
            return l_長いk長 > C_短いk長 && l_長いk長 <= p_リード長 ? [C_短いk長, l_長いk長] : [C_短いk長];
        }

        /// <summary>
        /// k-mer の長さごとの組を合わせ、頂点の番号の順に返す<br/>
        /// 同じ組は 1 つにし (どれかの長さで輪があれば輪があるとする)、同じ端が違う相手と組になっていれば、その端を含む組をすべて捨てる
        /// </summary>
        /// <param name="p_長さごとの組群">k-mer の長さごとの、互いに相手の端だけに届く組</param>
        /// <param name="p_食い違う組数">捨てた組の数</param>
        /// <returns>食い違わない組</returns>
        internal static List<(int A_u, int A_x, bool Has輪)> Get_食い違わない組群(IReadOnlyList<List<(int A_u, int A_x, bool Has輪)>> p_長さごとの組群, out int p_食い違う組数)
        {
            var l_組群 = p_長さごとの組群.SelectMany(static x => x).GroupBy(static x => (x.A_u, x.A_x)).Select(static x => (x.Key.A_u, x.Key.A_x, Has輪: x.Any(static l_組 => l_組.Has輪))).ToList();
            var l_食い違う端群 = l_組群.SelectMany(static x => new[] { x.A_u, x.A_x ^ 1, }).GroupBy(static x => x).Where(static x => x.Count() > 1).Select(static x => x.Key).ToHashSet();
            p_食い違う組数 = l_組群.RemoveAll(x => l_食い違う端群.Contains(x.A_u) || l_食い違う端群.Contains(x.A_x ^ 1));
            return [.. l_組群.OrderBy(static x => x.A_u)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 決まった長さの k-mer で辿り、互いに相手の端だけに届く組を求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_対象">端を辿る対象の頂点か</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_k長">辿る k-mer の長さ</param>
        /// <param name="p_スレッド数">端を辿るスレッド数</param>
        /// <returns>組 (u の末尾の先に x の先頭が続く。u &lt; x^1 の向きのものだけ) と、辿った範囲に輪があるか</returns>
        private static List<(int A_u, int A_x, bool Has輪)> Get_互いに届く組群(string[] p_頂点, bool[] p_対象, ReadMinimizerIndex p_索引, int p_k長, int p_スレッド数)
        {
            var l_先頭の表 = Get_先頭の表(p_頂点, p_k長);
            var l_続き = new NextKmerCache(p_索引);
            var l_範囲群 = new 端から辿った範囲?[p_頂点.Length];
            _ = Parallel.For(0, p_頂点.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, u =>
            {
                l_範囲群[u] = p_対象[u] ? Get_辿った範囲(p_頂点[u], u, l_先頭の表, l_続き, p_k長, C_出現数の下限) : null;
            });

            List<(int A_u, int A_x, bool Has輪)> l_組群 = [];
            for (var l_u = 0; l_u < p_頂点.Length; l_u++)
            {
                if (l_範囲群[l_u] is { } l_範囲 && l_u < (l_範囲.A_届いた頂点 ^ 1) && l_範囲群[l_範囲.A_届いた頂点 ^ 1] is { } l_相手の範囲 && l_相手の範囲.A_届いた頂点 == (l_u ^ 1))
                {
                    l_組群.Add((l_u, l_範囲.A_届いた頂点, l_範囲.Has輪 || l_相手の範囲.Has輪));
                }
            }

            var l_中ほどへ入った = Get_中ほどへ入った頂点群(p_頂点, l_範囲群, [.. l_組群.SelectMany(static x => new[] { x.A_u, x.A_x ^ 1, })], p_k長);
            _ = l_組群.RemoveAll(x => l_中ほどへ入った.Contains(x.A_u) || l_中ほどへ入った.Contains(x.A_x ^ 1));
            _ = l_組群.RemoveAll(x => !Isほかの端に届かない(p_頂点, x.A_u, x.A_x, l_先頭の表, l_続き, p_k長) || !Isほかの端に届かない(p_頂点, x.A_x ^ 1, x.A_u ^ 1, l_先頭の表, l_続き, p_k長));
            return l_組群;
        }

        /// <summary>
        /// 出現数の少ない枝まで辿っても、相手の端だけに届くか
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_番号">辿る頂点の番号</param>
        /// <param name="p_相手">決まった相手の頂点の番号</param>
        /// <param name="p_先頭の表">先頭の近くの k-mer の表</param>
        /// <param name="p_続き">リードで続く次の k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>相手の端だけに届けば true (ほかの端に届くか、上限を超えれば false)</returns>
        private static bool Isほかの端に届かない(string[] p_頂点, int p_番号, int p_相手, Dictionary<string, List<(int A_頂点, int A_距離)>> p_先頭の表, NextKmerCache p_続き, int p_k長)
        {
            return Get_辿った範囲(p_頂点[p_番号], p_番号, p_先頭の表, p_続き, p_k長, C_確かめる出現数の下限)?.A_届いた頂点 == p_相手;
        }

        /// <summary>
        /// どちらかの配列が深い組を除く (反復がまとまった配列は、相手が 1 つに見えても、どの写しの続きか決まらない)
        /// </summary>
        /// <param name="p_組群">組 (除いたものは消える)</param>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_輪の無い組数">残した組のうち、辿った範囲に輪が無い組の数</param>
        /// <param name="p_深い組数">除いた組の数</param>
        private static void V_除く_深い組(List<(int A_u, int A_x, bool Has輪)> p_組群, IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, out int p_輪の無い組数, out int p_深い組数)
        {
            var l_深い配列群 = Get_深い配列群(p_配列群, [.. p_組群.SelectMany(static x => new[] { x.A_u / 2, x.A_x / 2, }).Distinct()], p_索引);
            p_深い組数 = p_組群.RemoveAll(x => l_深い配列群.Contains(x.A_u / 2) || l_深い配列群.Contains(x.A_x / 2));
            p_輪の無い組数 = p_組群.Count(static x => !x.Has輪);
        }

        /// <summary>
        /// 全配列の深さに対する比が上限を超える配列を求める (反復がまとまった配列とみなす)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_調べる配列群">調べる配列の番号</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>深い配列の番号</returns>
        internal static HashSet<int> Get_深い配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, int[] p_調べる配列群, ReadMinimizerIndex p_索引)
        {
            if (p_調べる配列群.Length == 0)
            {
                return [];
            }

            var l_基準 = Get_全体の深さ(p_配列群, p_索引);
            return [.. p_調べる配列群.Where(x => ErrorFragmentRemover.Get_中央の本数([p_配列群[x].A_配列], p_索引) > C_深さの比の上限 * l_基準)];
        }

        /// <summary>
        /// 対象の最短長以上で環状でない配列の、深さの中央を求める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>深さの中央 (リードの本数)</returns>
        internal static int Get_全体の深さ(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引)
        {
            return ErrorFragmentRemover.Get_中央の本数([.. p_配列群.Where(static x => x.A_配列.Length >= C_対象の最短長 && !Util.Is環状の名前(x.A_ID)).Select(static x => x.A_配列)], p_索引);
        }

        /// <summary>
        /// 対象の最短長以上の頂点の、先頭の近くの k-mer から、頂点と先頭からの距離への表を作る
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>向き付きの k-mer から、頂点と先頭からの距離への表</returns>
        private static Dictionary<string, List<(int A_頂点, int A_距離)>> Get_先頭の表(string[] p_頂点, int p_k長)
        {
            Dictionary<string, List<(int A_頂点, int A_距離)>> l_表 = [];
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                var l_配列 = p_頂点[l_頂点の番号];
                if (l_配列.Length < C_対象の最短長)
                {
                    continue;
                }

                for (var l_距離 = 0; l_距離 <= C_端の近く && l_距離 + p_k長 <= l_配列.Length; l_距離++)
                {
                    var l_kmer = l_配列.Substring(l_距離, p_k長);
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
        /// <param name="p_続き">リードで続く次の k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_出現数の下限">辿ってよい k-mer のリードでの出現数の下限</param>
        /// <returns>辿った範囲、端がリードに無いか、上限を超えるか、届く頂点がただ 1 つでなければ null</returns>
        private static 端から辿った範囲? Get_辿った範囲(string p_頂点, int p_番号, Dictionary<string, List<(int A_頂点, int A_距離)>> p_先頭の表, NextKmerCache p_続き, int p_k長, int p_出現数の下限)
        {
            if (Get_始まりのkmer(p_頂点, p_続き, p_k長) is not { } l_始まり)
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
                foreach (var l_次 in p_続き.Get_次のkmer群(l_kmer, p_出現数の下限))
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
        /// <param name="p_続き">リードで続く次の k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>始まりの k-mer、無ければ null</returns>
        private static string? Get_始まりのkmer(string p_頂点, NextKmerCache p_続き, int p_k長)
        {
            for (var l_ずれ = 0; l_ずれ < C_端からずらす上限 && l_ずれ + p_k長 <= p_頂点.Length; l_ずれ++)
            {
                var l_kmer = p_頂点.AsSpan(p_頂点.Length - l_ずれ - p_k長, p_k長);
                if (l_kmer.IndexOfAnyExcept(Consts.塩基文字) < 0 && p_続き.Get_出現数(l_kmer, C_出現数の下限) >= C_出現数の下限)
                {
                    return l_kmer.ToString();
                }
            }

            return null;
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
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>配列の中ほどへ入った頂点の番号</returns>
        private static HashSet<int> Get_中ほどへ入った頂点群(string[] p_頂点, 端から辿った範囲?[] p_範囲群, List<int> p_調べる頂点群, int p_k長)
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

                for (var l_位置 = 0; l_位置 + p_k長 <= l_配列.Length; l_位置++)
                {
                    if (!l_探す.TryGetValue(l_配列.AsSpan(l_位置, p_k長), out var l_番号群))
                    {
                        continue;
                    }

                    foreach (var l_番号 in l_番号群)
                    {
                        var l_Is端の近く = l_番号 == l_頂点の番号 ? l_位置 >= l_配列.Length - p_k長 - C_端の近く : l_位置 <= C_端の近く;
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
