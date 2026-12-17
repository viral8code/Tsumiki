using System.Runtime.InteropServices;
using System.Text;
using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列の端どうしを、リードの 31-mer を 1 塩基ずつ辿った道で繋ぐ (リードの深さが穴になった所を越える)<br/>
    /// 次の塩基は、リードに 2 本以上ある k-mer があればそれだけ、無ければ 1 本ある k-mer。互いの端に同じ形で着く組だけを繋ぎ、1 本のリードにしか無い塩基は N にする<br/>
    /// 配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class ReadWalkJoiner
    {
        #region 定数

        /// <summary>
        /// 辿る k-mer の長さ (窓 17 の索引の最短の問い合わせ長)
        /// </summary>
        internal const int C_k長 = ReadMinimizerIndex.C_短い問い合わせの最短長;

        /// <summary>
        /// 確かな k-mer とみなすリードの本数の下限
        /// </summary>
        private const int C_支持数の下限 = 2;

        /// <summary>
        /// 端の k-mer がリードに無いとき、内へずらす長さの上限
        /// </summary>
        private const int C_端から削る上限 = 200;

        /// <summary>
        /// 端の k-mer を内へずらす幅
        /// </summary>
        private const int C_端から削る幅 = 10;

        /// <summary>
        /// 繋ぐ間の長さの上限 (道の長さの上限は 2k + 両端の削りの上限 + これ)
        /// </summary>
        private const int C_間の長さの上限 = 1_000;

        /// <summary>
        /// 1 つの端から進めてよい回数の上限
        /// </summary>
        private const int C_進める回数の上限 = 5_000;

        /// <summary>
        /// 同じ塩基がこれ以上続く k-mer に入ったら、読み取りの作り物とみなして辿るのをやめる
        /// </summary>
        private const int C_作り物とみなす連なり = 28;

        /// <summary>
        /// 端を辿る対象の配列の最短の長さ (両端を削っても配列が残るように)
        /// </summary>
        private const int C_対象の最短長 = 500;

        /// <summary>
        /// k-mer を詰めた値のマスク
        /// </summary>
        private const ulong C_マスク = (1UL << (2 * C_k長)) - 1UL;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 互いの端に同じ形で着く組を、辿った道で繋ぎ、鎖にして配列を書き出す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">窓 17 のリードの索引 (31 塩基から問い合わせられるもの)</param>
        /// <param name="p_スレッド数">端を辿るスレッド数 (結果は変わらない)</param>
        /// <param name="p_統計">繋いだ結果の統計</param>
        /// <returns>繋いだ後の配列の ID と配列 (鎖に入らなかった配列は元の順と ID のまま、道に入った短い配列は外す)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_スレッド数, out リードを辿って繋いだ統計 p_統計)
        {
            var l_頂点 = Get_頂点群(p_配列群);
            var l_繋ぎ方群 = Get_繋ぎ方群(p_配列群, l_頂点, p_索引, p_スレッド数, out p_統計, out var l_道のkmer);
            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            foreach (var (l_u, l_x, l_u側の削り, l_道, l_x側の削り) in l_繋ぎ方群)
            {
                l_出る[l_u] = (l_x, l_u側の削り, l_道, l_x側の削り);
                l_出る[l_x ^ 1] = (l_u ^ 1, l_x側の削り, Util.V_逆相補_曖昧塩基あり(l_道), l_u側の削り);
                l_入る[l_x] = l_u;
                l_入る[l_u ^ 1] = l_x ^ 1;
            }

            var l_書き出した配列群 = ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out _);
            var l_外す前の数 = l_書き出した配列群.Count;
            _ = l_書き出した配列群.RemoveAll(x => Is道に入った短い配列(x.A_配列, l_道のkmer));
            p_統計 = p_統計 with { A_外した短い配列数 = l_外す前の数 - l_書き出した配列群.Count };
            return l_書き出した配列群;
        }

        /// <summary>
        /// 頂点ごとに端から辿り、互いの端に同じ形で着く組を、頂点の番号の順に返す<br/>
        /// 繋ぎ方は (u, x, u の末尾から削る長さ, 間に入れる道, x の先頭から削る長さ)。道は u の始まりの k-mer から x の着き先の k-mer までで、1 本のリードにしか無い塩基は N
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_頂点">向き付きの配列 (Get_頂点群)</param>
        /// <param name="p_索引">窓 17 のリードの索引</param>
        /// <param name="p_スレッド数">端を辿るスレッド数</param>
        /// <param name="p_統計">繋いだ結果の統計</param>
        /// <param name="p_道のkmer">繋いだ組の道 (N にする前) の k-mer の正準形</param>
        /// <returns>繋ぎ方 (u &lt; x^1 の向きのものだけ)</returns>
        internal static List<(int A_u, int A_x, int A_u側の削り, string A_道, int A_x側の削り)> Get_繋ぎ方群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, string[] p_頂点, ReadMinimizerIndex p_索引, int p_スレッド数, out リードを辿って繋いだ統計 p_統計, out HashSet<ulong> p_道のkmer)
        {
            var l_対象 = new bool[p_配列群.Count];
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                l_対象[l_配列群の番号] = p_配列群[l_配列群の番号].A_配列.Length >= C_対象の最短長 && !p_配列群[l_配列群の番号].A_ID.Contains(Consts.環状の目印, StringComparison.OrdinalIgnoreCase);
            }

            var l_配列のkmer = Get_配列のkmerの数(p_頂点);
            var l_削り = new int?[p_頂点.Length];
            _ = Parallel.For(0, p_頂点.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, v =>
            {
                l_削り[v] = l_対象[v / 2] ? Get_末尾の削り(p_頂点[v], p_索引) : null;
            });

            var (l_着き先, l_通ってよい) = Get_着き先の表(p_頂点, l_削り, l_配列のkmer);
            var l_結果 = new (int A_x, string A_道, リードを辿って繋がない理由? A_理由)[p_頂点.Length];
            _ = Parallel.For(0, p_頂点.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, u =>
            {
                l_結果[u] = !l_対象[u / 2] ? (-1, string.Empty, null)
                    : l_削り[u] is not { } l_u削り ? (-1, string.Empty, リードを辿って繋がない理由.端がリードに無い)
                    : Get_辿った道(p_頂点[u], u, l_u削り, l_着き先, l_通ってよい, l_配列のkmer, p_索引);
            });

            List<(int A_u, int A_x, int A_u側の削り, string A_道, int A_x側の削り)> l_繋ぎ方群 = [];
            p_道のkmer = [];
            var l_理由ごとの数 = new int[Enum.GetValues<リードを辿って繋がない理由>().Length];
            int l_対象の端数 = 0, l_着いた端数 = 0, l_Nにした塩基数 = 0;
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                if (!l_対象[l_頂点の番号 / 2])
                {
                    continue;
                }

                l_対象の端数++;
                var (l_x, l_道, l_理由) = l_結果[l_頂点の番号];
                if (l_理由 is { } l_止めた理由)
                {
                    l_理由ごとの数[(int)l_止めた理由]++;
                    continue;
                }

                l_着いた端数++;
                var (l_戻り先, l_戻った道, _) = l_結果[l_x ^ 1];
                if (l_戻り先 != (l_頂点の番号 ^ 1) || l_戻った道 != Util.V_逆相補(l_道))
                {
                    l_理由ごとの数[(int)リードを辿って繋がない理由.戻らない]++;
                    continue;
                }

                if (l_頂点の番号 > (l_x ^ 1))
                {
                    continue;
                }

                foreach (var (_, l_正準) in Get_kmer群(l_道))
                {
                    _ = p_道のkmer.Add(l_正準);
                }

                var l_印を付けた道 = Get_1本のリードの塩基をNにした道(l_道, p_索引, out var l_N数);
                l_Nにした塩基数 += l_N数;
                l_繋ぎ方群.Add((l_頂点の番号, l_x, l_削り[l_頂点の番号]!.Value + C_k長, l_印を付けた道, l_削り[l_x ^ 1]!.Value + C_k長));
            }

            p_統計 = new リードを辿って繋いだ統計(l_対象の端数, l_着いた端数, l_繋ぎ方群.Count, l_Nにした塩基数,
                l_理由ごとの数[(int)リードを辿って繋がない理由.端がリードに無い], l_理由ごとの数[(int)リードを辿って繋がない理由.道が無い],
                l_理由ごとの数[(int)リードを辿って繋がない理由.道が2本以上], l_理由ごとの数[(int)リードを辿って繋がない理由.ある配列に入った],
                l_理由ごとの数[(int)リードを辿って繋がない理由.作り物の連なり], l_理由ごとの数[(int)リードを辿って繋がない理由.打ち切り],
                l_理由ごとの数[(int)リードを辿って繋がない理由.戻らない], 0);
            return l_繋ぎ方群;
        }

        /// <summary>
        /// 配列群から向き付きの頂点を作る (2i が順向き、2i+1 が逆相補)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>向き付きの配列</returns>
        internal static string[] Get_頂点群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            var l_頂点 = new string[2 * p_配列群.Count];
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                l_頂点[2 * l_配列群の番号] = p_配列群[l_配列群の番号].A_配列;
                l_頂点[(2 * l_配列群の番号) + 1] = Util.V_逆相補_曖昧塩基あり(p_配列群[l_配列群の番号].A_配列);
            }

            return l_頂点;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 頂点の末尾の k-mer がリードに C_支持数の下限 本以上あるまで、末尾から C_端から削る幅 ずつ内へずらした長さを求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>末尾から削る長さ (始まりの k-mer の後ろの長さ)、C_端から削る上限 までずらしても無ければ null</returns>
        private static int? Get_末尾の削り(string p_頂点, ReadMinimizerIndex p_索引)
        {
            for (var l_削り = 0; l_削り <= C_端から削る上限 && l_削り + C_k長 <= p_頂点.Length; l_削り += C_端から削る幅)
            {
                var l_kmer = p_頂点.AsSpan(p_頂点.Length - l_削り - C_k長, C_k長);
                if (l_kmer.IndexOfAnyExcept(Consts.塩基文字) < 0 && p_索引.Get_出現数(l_kmer, C_支持数の下限) >= C_支持数の下限)
                {
                    return l_削り;
                }
            }

            return null;
        }

        /// <summary>
        /// 道に入った短い配列か (対象の最短長未満で、A・C・G・T だけの k-mer が 1 つ以上あり、どれも道の k-mer にある)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_道のkmer">繋いだ組の道の k-mer の正準形</param>
        /// <returns>道に入っていれば真</returns>
        private static bool Is道に入った短い配列(string p_配列, HashSet<ulong> p_道のkmer)
        {
            if (p_配列.Length >= C_対象の最短長 || p_道のkmer.Count == 0)
            {
                return false;
            }

            var l_kmer群 = Get_kmer群(p_配列);
            return l_kmer群.Count > 0 && l_kmer群.TrueForAll(x => p_道のkmer.Contains(x.A_正準));
        }

        /// <summary>
        /// 対象の最短長以上の配列の、A・C・G・T だけからなる k-mer の正準形ごとに、出る数を 2 で頭打ちにして数える (短い配列は道を塞がない)
        /// </summary>
        /// <param name="p_頂点">向き付きの配列 (順向きの頂点だけを数える)</param>
        /// <returns>正準形から出る数 (1 か 2) への表</returns>
        private static Dictionary<ulong, byte> Get_配列のkmerの数(string[] p_頂点)
        {
            var l_表 = new Dictionary<ulong, byte>();
            for (var l_頂点 = 0; l_頂点 < p_頂点.Length; l_頂点 += 2)
            {
                if (p_頂点[l_頂点].Length < C_対象の最短長)
                {
                    continue;
                }

                foreach (var (_, l_正準) in Get_kmer群(p_頂点[l_頂点]))
                {
                    ref var l_数 = ref CollectionsMarshal.GetValueRefOrAddDefault(l_表, l_正準, out _);
                    l_数 = (byte)Math.Min(2, l_数 + 1);
                }
            }

            return l_表;
        }

        /// <summary>
        /// 着き先の k-mer の表と、辿る途中で通ってよい配列の k-mer の表を作る<br/>
        /// 頂点 x の着き先は、x^1 の始まりの k-mer の逆相補 (x の先頭から x^1 の削りだけ内の k-mer) で、配列群で 1 回だけ出るもの。<br/>
        /// 通ってよいのは、その手前 (x の先頭の削った所) の k-mer で、配列群で 1 回だけ出るもの
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_削り">頂点ごとの末尾の削り (対象でないか端がリードに無ければ null)</param>
        /// <param name="p_配列のkmer">配列群の k-mer の正準形ごとの出る数</param>
        /// <returns>着き先の表 (向き付きの k-mer から頂点と削り) と、通ってよい k-mer (向き付き)</returns>
        private static (Dictionary<ulong, (int A_頂点, int A_削り)> A_着き先, HashSet<ulong> A_通ってよい) Get_着き先の表(string[] p_頂点, int?[] p_削り, Dictionary<ulong, byte> p_配列のkmer)
        {
            Dictionary<ulong, (int A_頂点, int A_削り)> l_着き先 = [];
            HashSet<ulong> l_通ってよい = [];
            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号++)
            {
                if (p_削り[l_頂点の番号 ^ 1] is not { } l_削り)
                {
                    continue;
                }

                var l_先頭 = p_頂点[l_頂点の番号].AsSpan(0, Math.Min(p_頂点[l_頂点の番号].Length, l_削り + C_k長));
                foreach (var (l_位置, l_正準) in Get_kmer群(l_先頭))
                {
                    if (p_配列のkmer[l_正準] != 1)
                    {
                        continue;
                    }

                    var l_向き付き = Get_詰めた値(l_先頭.Slice(l_位置, C_k長));
                    if (l_位置 == l_削り)
                    {
                        l_着き先[l_向き付き] = (l_頂点の番号, l_削り);
                    }
                    else
                    {
                        _ = l_通ってよい.Add(l_向き付き);
                    }
                }
            }

            return (l_着き先, l_通ってよい);
        }

        /// <summary>
        /// 頂点 u の始まりの k-mer から深さ優先で辿り、ほかの頂点の着き先の k-mer に着く道を探す (ReadGraphGapFiller.Get_道群 と同じ順)<br/>
        /// 次の塩基は、リードに 2 本以上ある k-mer があればそれだけ、無ければ 1 本ある k-mer。<br/>
        /// 道が 2 本か、配列群のほかの所に出る k-mer か、同じ塩基が長く続く k-mer に入るか、進めた回数が上限を超えたら、u は繋がない
        /// </summary>
        /// <param name="p_頂点">u の配列</param>
        /// <param name="p_u">u の番号</param>
        /// <param name="p_削り">u の末尾の削り</param>
        /// <param name="p_着き先">着き先の表</param>
        /// <param name="p_通ってよい">着き先の手前で通ってよい k-mer</param>
        /// <param name="p_配列のkmer">配列群の k-mer の正準形ごとの出る数</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>着いた頂点と道 (始まりの k-mer から着き先の k-mer まで)、繋がなければ理由</returns>
        private static (int A_x, string A_道, リードを辿って繋がない理由? A_理由) Get_辿った道(string p_頂点, int p_u, int p_削り, Dictionary<ulong, (int A_頂点, int A_削り)> p_着き先, HashSet<ulong> p_通ってよい, Dictionary<ulong, byte> p_配列のkmer, ReadMinimizerIndex p_索引)
        {
            var l_始まりの位置 = p_頂点.Length - p_削り - C_k長;
            HashSet<ulong> l_自分の末尾 = [];
            foreach (var (l_位置, l_正準) in Get_kmer群(p_頂点.AsSpan(l_始まりの位置 + 1)))
            {
                if (p_配列のkmer[l_正準] == 1)
                {
                    _ = l_自分の末尾.Add(Get_詰めた値(p_頂点.AsSpan(l_始まりの位置 + 1 + l_位置, C_k長)));
                }
            }

            var l_長さの上限 = (2 * C_k長) + p_削り + C_端から削る上限 + C_間の長さの上限;
            var l_道 = new StringBuilder(p_頂点.Substring(l_始まりの位置, C_k長), l_長さの上限 + 1);
            var l_窓 = new char[C_k長];
            Dictionary<ulong, int> l_数の表 = [];
            Stack<(int A_長さ, char A_塩基)> l_枝 = new();
            V_積む_次の塩基(l_道, l_窓, p_索引, l_数の表, l_枝);
            var l_着いた先 = -1;
            string? l_着いた道 = null;
            var l_回数 = 0;
            while (l_枝.Count > 0)
            {
                if (++l_回数 > C_進める回数の上限)
                {
                    return (-1, string.Empty, リードを辿って繋がない理由.打ち切り);
                }

                var (l_長さ, l_塩基) = l_枝.Pop();
                l_道.Length = l_長さ;
                _ = l_道.Append(l_塩基);
                l_道.CopyTo(l_道.Length - C_k長, l_窓, C_k長);
                if (Is作り物の連なり(l_窓))
                {
                    return (-1, string.Empty, リードを辿って繋がない理由.作り物の連なり);
                }

                var l_向き付き = Get_詰めた値(l_窓);
                if (p_着き先.TryGetValue(l_向き付き, out var l_先))
                {
                    if (l_先.A_頂点 == p_u || l_先.A_頂点 == (p_u ^ 1) || l_着いた道 is not null)
                    {
                        return (-1, string.Empty, l_着いた道 is not null ? リードを辿って繋がない理由.道が2本以上 : リードを辿って繋がない理由.ある配列に入った);
                    }

                    l_着いた先 = l_先.A_頂点;
                    l_着いた道 = l_道.ToString();
                    continue;
                }

                if (p_配列のkmer.ContainsKey(Get_正準(l_向き付き)) && !l_自分の末尾.Contains(l_向き付き) && !p_通ってよい.Contains(l_向き付き))
                {
                    return (-1, string.Empty, リードを辿って繋がない理由.ある配列に入った);
                }

                if (l_道.Length < l_長さの上限)
                {
                    V_積む_次の塩基(l_道, l_窓, p_索引, l_数の表, l_枝);
                }
            }

            return l_着いた道 is null ? (-1, string.Empty, リードを辿って繋がない理由.道が無い) : (l_着いた先, l_着いた道, null);
        }

        /// <summary>
        /// 道の末尾 k − 1 塩基のあとに各塩基を付けた k-mer のうち、リードに 2 本以上あるものの塩基を枝として積む。2 本以上のものが無ければ、1 本あるものの塩基を積む
        /// </summary>
        /// <param name="p_道">今の道</param>
        /// <param name="p_窓">k-mer を組む作業域 (長さ k)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_数の表">k-mer (向き付きの詰めた値) ごとのリードの本数 (C_支持数の下限 で頭打ち)</param>
        /// <param name="p_枝">枝を積む先 (積む前の道の長さと塩基)</param>
        private static void V_積む_次の塩基(StringBuilder p_道, char[] p_窓, ReadMinimizerIndex p_索引, Dictionary<ulong, int> p_数の表, Stack<(int A_長さ, char A_塩基)> p_枝)
        {
            p_道.CopyTo(p_道.Length - C_k長 + 1, p_窓.AsSpan(0, C_k長 - 1), C_k長 - 1);
            Span<int> l_数 = stackalloc int[Consts.塩基文字.Length];
            var l_最多 = 0;
            for (var l_塩基文字の位置 = 0; l_塩基文字の位置 < Consts.塩基文字.Length; l_塩基文字の位置++)
            {
                p_窓[^1] = Consts.塩基文字[l_塩基文字の位置];
                l_数[l_塩基文字の位置] = Get_本数(p_窓, p_索引, p_数の表);
                l_最多 = Math.Max(l_最多, l_数[l_塩基文字の位置]);
            }

            var l_下限 = l_最多 >= C_支持数の下限 ? C_支持数の下限 : 1;
            for (var l_塩基文字の位置 = 0; l_塩基文字の位置 < Consts.塩基文字.Length; l_塩基文字の位置++)
            {
                if (l_数[l_塩基文字の位置] >= l_下限)
                {
                    p_枝.Push((p_道.Length, Consts.塩基文字[l_塩基文字の位置]));
                }
            }
        }

        /// <summary>
        /// k-mer がリードかその逆相補に出てくる本数を、C_支持数の下限 で頭打ちにして返す (表に覚える)
        /// </summary>
        /// <param name="p_kmer">k-mer (A・C・G・T だけ)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_数の表">k-mer (向き付きの詰めた値) ごとの本数</param>
        /// <returns>本数 (0 から C_支持数の下限)</returns>
        private static int Get_本数(ReadOnlySpan<char> p_kmer, ReadMinimizerIndex p_索引, Dictionary<ulong, int> p_数の表)
        {
            var l_値 = Get_詰めた値(p_kmer);
            if (!p_数の表.TryGetValue(l_値, out var l_数))
            {
                l_数 = p_索引.Get_出現数(p_kmer, C_支持数の下限);
                p_数の表[l_値] = l_数;
            }

            return l_数;
        }

        /// <summary>
        /// 道のうち、その塩基を含む k-mer がどれもリードに 1 本しかない塩基を N にする (1 本のリードの読み誤りを書かない)
        /// </summary>
        /// <param name="p_道">道 (始まりの k-mer から着き先の k-mer まで)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_N数">N にした塩基の数</param>
        /// <returns>N を入れた道</returns>
        internal static string Get_1本のリードの塩基をNにした道(string p_道, ReadMinimizerIndex p_索引, out int p_N数)
        {
            var l_確か = new bool[p_道.Length];
            for (var l_道の位置 = 0; l_道の位置 + C_k長 <= p_道.Length; l_道の位置++)
            {
                if (p_索引.Get_出現数(p_道.AsSpan(l_道の位置, C_k長), C_支持数の下限) >= C_支持数の下限)
                {
                    Array.Fill(l_確か, true, l_道の位置, C_k長);
                }
            }

            var l_塩基 = p_道.ToCharArray();
            p_N数 = 0;
            for (var l_塩基の位置 = 0; l_塩基の位置 < l_塩基.Length; l_塩基の位置++)
            {
                if (!l_確か[l_塩基の位置])
                {
                    l_塩基[l_塩基の位置] = Consts.塩基コード.N;
                    p_N数++;
                }
            }

            return new string(l_塩基);
        }

        /// <summary>
        /// 同じ塩基が C_作り物とみなす連なり 以上続くか
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>続けば真</returns>
        private static bool Is作り物の連なり(ReadOnlySpan<char> p_kmer)
        {
            var l_連なり = 1;
            for (var l_kmerの位置 = 1; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                l_連なり = p_kmer[l_kmerの位置] == p_kmer[l_kmerの位置 - 1] ? l_連なり + 1 : 1;
                if (l_連なり >= C_作り物とみなす連なり)
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 配列の A・C・G・T だけからなる k-mer ごとに、位置と正準形を列挙する
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>k-mer の位置と正準形</returns>
        private static List<(int A_位置, ulong A_正準)> Get_kmer群(ReadOnlySpan<char> p_配列)
        {
            List<(int A_位置, ulong A_正準)> l_群 = [];
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(p_配列[l_配列の位置]);
                if (l_値 < 0)
                {
                    l_連続 = 0;
                    continue;
                }

                l_順 = ((l_順 << 2) | (uint)l_値) & C_マスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_k長 - 1)));
                l_連続++;
                if (l_連続 >= C_k長)
                {
                    l_群.Add((l_配列の位置 - C_k長 + 1, Math.Min(l_順, l_逆)));
                }
            }

            return l_群;
        }

        /// <summary>
        /// k-mer (A・C・G・T だけ) を 2 bit ずつ詰めた値 (向き付き)
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>詰めた値</returns>
        private static ulong Get_詰めた値(ReadOnlySpan<char> p_kmer)
        {
            var l_値 = 0UL;
            foreach (var l_塩基 in p_kmer)
            {
                l_値 = (l_値 << 2) | (uint)ReadEndJoiner.Get_塩基値(l_塩基);
            }

            return l_値;
        }

        /// <summary>
        /// 詰めた k-mer の正準形 (逆相補と小さいほう)
        /// </summary>
        /// <param name="p_値">詰めた k-mer (向き付き)</param>
        /// <returns>正準形</returns>
        private static ulong Get_正準(ulong p_値)
        {
            var l_逆 = 0UL;
            var l_残り = p_値;
            for (var l_位置 = 0; l_位置 < C_k長; l_位置++)
            {
                l_逆 = (l_逆 << 2) | (3UL - (l_残り & 3UL));
                l_残り >>= 2;
            }

            return Math.Min(p_値, l_逆);
        }

        #endregion
    }
}
