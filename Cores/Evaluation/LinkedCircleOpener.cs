using System.Collections.Concurrent;
using Tsumiki.Commons;
using Tsumiki.Cores.Mapping;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 環の両側が線状の配列の端に続いていれば、染色体の一部とみなし、続いた所で開いて線状の配列にする
    /// </summary>
    internal static class LinkedCircleOpener
    {
        #region 定数

        /// <summary>
        /// 環と線状の配列を見分ける k 長
        /// </summary>
        private const int C_照合するk長 = 31;

        /// <summary>
        /// 線状の配列の端とみなす、端からの長さ (bp)
        /// </summary>
        private const int C_端とみなす長さ = 500;

        /// <summary>
        /// 端を見る線状の配列の、リード長に対する最短の倍率 (これ以下の配列は、環の読み誤りや型違いからできたものがほとんど)
        /// </summary>
        private const int C_線状の最短の倍率 = 2;

        /// <summary>
        /// 環が端に続いているとみなす、両方に当たるペアの数
        /// </summary>
        private const int C_続くとみなすペア数 = 2;

        /// <summary>
        /// 開くのに要る、環が続く端の数
        /// </summary>
        private const int C_開くのに要る端の数 = 2;

        /// <summary>
        /// 線状の配列の深さに対してこの倍以上深い環は、染色体と挿入配列を共有するプラスミドとみなして開かない
        /// </summary>
        internal const double C_開かない深さの比 = 15D;

        /// <summary>
        /// 2 つの組の環を同じものとみなす、長さの比と、共有する k-mer の割合の下限
        /// </summary>
        private const double C_同じ環とみなす割合 = 0.95D;

        /// <summary>
        /// 配列 ID の中で環状の目印の前に付く区切り
        /// </summary>
        private const string C_目印の区切り = "_";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 両側が線状の配列の端に続く環を開いた配列群を返す。ある組で開いた環は、ほかの組でも開く
        /// </summary>
        /// <param name="p_組群">配列の ID と配列の組 (k ごと)</param>
        /// <param name="p_ペア列">生リードのペア (相手が無ければ空文字)</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>組ごとの配列群 (並びは同じ。開いた配列は ID から環状の目印を外す)</returns>
        public static List<List<(string A_ID, string A_配列)>> Get_開いた組群(IReadOnlyList<List<(string A_ID, string A_配列)>> p_組群, IEnumerable<(string A_順リード, string A_逆リード)> p_ペア列, int p_リード長)
        {
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_目印群 = new (Dictionary<UInt128, (int A_環, int A_位置)> A_環, Dictionary<UInt128, int> A_端)[p_組群.Count];
            _ = Parallel.For(0, p_組群.Count, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, x => l_目印群[x] = Get_目印(p_組群[x], C_線状の最短の倍率 * p_リード長));
            if (l_目印群.All(static x => x.A_環.Count == 0))
            {
                return [.. p_組群];
            }

            var l_環の種 = new 種の集合([.. l_目印群.SelectMany(static x => x.A_環.Keys).SelectMany(static x => new[] { (ulong)x, (ulong)KmerPacking.Get_逆相補(x, C_照合するk長) })], C_照合するk長);
            var l_ペア数 = new long[l_スレッド数];
            var l_環のペア数 = p_組群.Select(x => new int[x.Count]).ToArray();
            ConcurrentBag<(int A_組, int A_環, int A_端, int A_位置)> l_続き群 = [];
            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 256, p_ペア列, (l_ペア, l_番号) =>
            {
                l_ペア数[l_番号]++;
                if (!l_環の種.Has種(l_ペア.A_順リード) && !l_環の種.Has種(l_ペア.A_逆リード))
                {
                    return;
                }

                var l_鍵群 = Get_鍵群(l_ペア.A_順リード).Concat(Get_鍵群(l_ペア.A_逆リード)).Select(x => x.A_鍵).ToList();
                for (var l_ギャップ = 0; l_ギャップ < l_目印群.Length; l_ギャップ++)
                {
                    var l_当たり = l_鍵群.Select(x => l_目印群[l_ギャップ].A_環.GetValueOrDefault(x, (-1, 0))).FirstOrDefault(x => x.Item1 >= 0, (-1, 0));
                    if (l_当たり.Item1 < 0)
                    {
                        continue;
                    }

                    _ = Interlocked.Increment(ref l_環のペア数[l_ギャップ][l_当たり.Item1]);
                    var l_端 = l_鍵群.Select(x => l_目印群[l_ギャップ].A_端.GetValueOrDefault(x, -1)).FirstOrDefault(x => x >= 0, -1);
                    if (l_端 >= 0)
                    {
                        l_続き群.Add((l_ギャップ, l_当たり.Item1, l_端, l_当たり.Item2));
                    }
                }
            });

            var l_続き = l_続き群.ToLookup(x => (x.A_組, x.A_環), x => (x.A_端, x.A_位置));
            var l_開く位置 = p_組群.Select((x, g) => x.Select((_, i) => Get_開く位置(x, i, [.. l_続き[(g, i)]], l_環のペア数[g], l_ペア数.Sum())).ToArray()).ToArray();
            var l_開いた環群 = p_組群.SelectMany((x, g) => x.Select((y, i) => l_開く位置[g][i] is { } l_位置 ? Get_回した配列(y.A_配列, l_位置) : null)).OfType<string>().ToList();
            return [.. p_組群.Select((x, g) => x.Select((y, i) => Is環状(y.A_ID) && (l_開く位置[g][i] ?? l_開いた環群.Select(z => Get_同じ環の位置(y.A_配列, z)).FirstOrDefault(z => z is not null)) is { } l_位置 ? (y.A_ID.Replace(C_目印の区切り + Consts.環状の目印, string.Empty, StringComparison.Ordinal), Get_回した配列(y.A_配列, l_位置)) : y).ToList())];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 環だけにある k-mer と、線状の配列の端の近くだけにある k-mer に印を付ける
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_線状の最短長">端を見る線状の配列の最短長 (これより長いものだけを見る)</param>
        /// <returns>環の k-mer から配列の番号と位置への表と、端の k-mer から端の番号 (配列の番号の 2 倍、後ろの端は 1 を足す) への表</returns>
        private static (Dictionary<UInt128, (int A_環, int A_位置)> A_環, Dictionary<UInt128, int> A_端) Get_目印(List<(string A_ID, string A_配列)> p_配列群, int p_線状の最短長)
        {
            Dictionary<UInt128, (int A_環, int A_位置)> l_環 = [];
            Dictionary<UInt128, int> l_端 = [];
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_配列群の番号];
                if (!Is環状(l_ID) || l_配列.Length < C_照合するk長)
                {
                    continue;
                }

                foreach (var (l_位置, l_鍵) in Get_鍵群(l_配列 + l_配列[..(C_照合するk長 - 1)]))
                {
                    l_環[l_鍵] = l_環.TryGetValue(l_鍵, out var l_先) && l_先.A_環 != l_配列群の番号 ? (-1, 0) : (l_配列群の番号, l_位置);
                }
            }

            if (l_環.Count == 0)
            {
                return (l_環, l_端);
            }

            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_配列群の番号];
                if (Is環状(l_ID))
                {
                    continue;
                }

                foreach (var (l_位置, l_鍵) in Get_鍵群(l_配列))
                {
                    _ = l_環.Remove(l_鍵);
                    var l_後ろまで = l_配列.Length - C_照合するk長 - l_位置;
                    if (l_配列.Length > p_線状の最短長 && Math.Min(l_位置, l_後ろまで) < C_端とみなす長さ)
                    {
                        var l_番号 = (2 * l_配列群の番号) + (l_位置 <= l_後ろまで ? 0 : 1);
                        l_端[l_鍵] = l_端.GetValueOrDefault(l_鍵, l_番号) == l_番号 ? l_番号 : -1;
                    }
                }
            }

            return (l_環, l_端);
        }

        /// <summary>
        /// 環を開く位置を返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_番号">調べる配列の番号</param>
        /// <param name="p_続き">環と線状の配列の端の両方に当たったペアの、端の番号と環の中の位置</param>
        /// <param name="p_環のペア数">配列ごとの、環に当たったペアの数</param>
        /// <param name="p_ペア数">ペアの総数</param>
        /// <returns>両側が別の端に続いていなければ null</returns>
        private static int? Get_開く位置(List<(string A_ID, string A_配列)> p_配列群, int p_番号, List<(int A_端, int A_位置)> p_続き, int[] p_環のペア数, long p_ペア数)
        {
            var l_長さ = p_配列群[p_番号].A_配列.Length;
            var l_端群 = p_続き.CountBy(x => x.A_端).Where(x => x.Value >= C_続くとみなすペア数).Select(x => x.Key).ToHashSet();
            if (l_端群.Count < C_開くのに要る端の数
                || l_端群.Select(x => x / 2).Distinct().Sum(x => (long)p_配列群[x].A_配列.Length) <= l_長さ
                || (double)p_環のペア数[p_番号] / l_長さ >= C_開かない深さの比 * (p_ペア数 - p_環のペア数.Sum()) / p_配列群.Where(x => !Is環状(x.A_ID)).Sum(x => (long)x.A_配列.Length))
            {
                return null;
            }

            var l_位置群 = p_続き.Where(x => l_端群.Contains(x.A_端)).Select(x => x.A_位置).Distinct().Order().ToList();
            return l_位置群.MinBy(x => l_位置群.Sum(y => (long)Math.Min(Math.Abs(x - y), l_長さ - Math.Abs(x - y))));
        }

        /// <summary>
        /// 環が開いた環と同じものなら、開いた環の先頭に当たる位置を返す
        /// </summary>
        /// <param name="p_環">環の配列</param>
        /// <param name="p_開いた環">開く位置を先頭にした、ほかの組の環の配列</param>
        /// <returns>同じ環でなければ null</returns>
        private static int? Get_同じ環の位置(string p_環, string p_開いた環)
        {
            if (Math.Min(p_環.Length, p_開いた環.Length) < C_同じ環とみなす割合 * Math.Max(p_環.Length, p_開いた環.Length))
            {
                return null;
            }

            var l_位置表 = Get_鍵群(p_環 + p_環[..(C_照合するk長 - 1)]).DistinctBy(x => x.A_鍵).ToDictionary(x => x.A_鍵, x => x.A_位置);
            var l_当たり = Get_鍵群(p_開いた環).Select(x => x.A_鍵).Distinct().Where(l_位置表.ContainsKey).ToList();
            return l_当たり.Count > 0 && l_当たり.Count >= C_同じ環とみなす割合 * l_位置表.Count ? l_位置表[l_当たり[0]] : null;
        }

        /// <summary>
        /// 環の配列を、位置が先頭になるように回す
        /// </summary>
        /// <param name="p_環">環の配列</param>
        /// <param name="p_位置">先頭にする位置</param>
        /// <returns></returns>
        private static string Get_回した配列(string p_環, int p_位置)
        {
            return p_環[p_位置..] + p_環[..p_位置];
        }

        /// <summary>
        /// 塩基だけからなる k-mer の、位置と向きによらない鍵を返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns></returns>
        private static IEnumerable<(int A_位置, UInt128 A_鍵)> Get_鍵群(string p_配列)
        {
            var l_窓 = new RollingKmer(C_照合するk長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                if (l_窓.Is成功_追加(p_配列[l_配列の位置], out var l_鍵))
                {
                    yield return (l_配列の位置 - C_照合するk長 + 1, l_鍵.A_下位);
                }
            }
        }

        /// <summary>
        /// 環状の配列か
        /// </summary>
        /// <param name="p_ID">配列 ID</param>
        /// <returns></returns>
        private static bool Is環状(string p_ID)
        {
            return Util.Is環状の名前(p_ID);
        }

        #endregion
    }
}
