using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// k ごとのアセンブリの環状の配列を突き合わせ、偽の環を外すか開き、残った環をほかの k の結果にも写す
    /// </summary>
    internal static class CircleReconciler
    {
        #region 定数

        /// <summary>
        /// 環と線状の配列を照合する k 長
        /// </summary>
        public const int C_照合するk長 = 31;

        /// <summary>
        /// 環と線状の配列の一方がもう一方を含むとみなす、含まれる側の k-mer のうち相手にあるものの割合
        /// </summary>
        public const double C_含むとみなす割合 = 0.95D;

        /// <summary>
        /// 続きとみなす、環の片側に続く環に無い配列の長さ (bp)
        /// </summary>
        public const int C_片側に要る長さ = 500;

        /// <summary>
        /// 調べる環の最長 (bp)
        /// </summary>
        public const int C_調べる環の最長 = 200_000;

        /// <summary>
        /// 調べる環の最大数
        /// </summary>
        private const int C_調べる環の最大数 = 64;

        /// <summary>
        /// 環より余計に持っていてよい断片の延長 (k の倍数)
        /// </summary>
        private const int C_余ってよい延長 = 3;

        /// <summary>
        /// 環をそろえた成果物の接頭辞
        /// </summary>
        private const string C_接頭辞 = "circles_";

        /// <summary>
        /// ログに並べる環の一覧の区切り
        /// </summary>
        private const string C_区切り = ", ";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 大きい k で線状に通っている環を外し、リードの裏付けが無い環を開き、残った環を閉じていないほかの k に写す。変わった k は、書き出し直した FASTA を指す結果に置き換えて返す
        /// </summary>
        /// <param name="p_実行結果一覧">k ごとの結果</param>
        /// <param name="p_一時ディレクトリ">書き出す先の親ディレクトリ</param>
        /// <param name="p_リード索引">生リードの索引を返す処理 (環があるときだけ呼ぶ。索引が使えなければ null を返す)</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0</param>
        /// <param name="p_ペア列">生リードのペア (相手が無ければ空文字。環が残っているときだけ読む)</param>
        /// <returns>k ごとの結果 (並びは同じ)</returns>
        public static List<アセンブリ実行結果> Get_環をそろえた結果(List<アセンブリ実行結果> p_実行結果一覧, string p_一時ディレクトリ, Func<ReadMinimizerIndex?> p_リード索引, int p_リード長, IEnumerable<(string A_順リード, string A_逆リード)> p_ペア列)
        {
            var l_元 = p_実行結果一覧.Select(x => (x.A_k長, A_配列群: FastaReader.Get_全エントリ(x.A_最終パス))).ToList();
            if (l_元.All(x => x.A_配列群.All(y => !Is環状(y.A_ID))))
            {
                return p_実行結果一覧;
            }

            var l_偽の環 = Get_偽の環(l_元);
            if (l_偽の環.Count > 0)
            {
                Logger.V_出力(メッセージID.偽の環を外した, l_偽の環.Count, Get_一覧(l_元, (x, y) => l_偽の環.Contains((x, y.A_ID))));
            }

            List<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> l_k別 = [.. l_元.Select(x => (x.A_k長, x.A_配列群.Where(y => !l_偽の環.Contains((x.A_k長, y.A_ID))).ToList()))];
            if (p_リード長 > 0 && p_リード索引() is { } l_索引)
            {
                l_k別 = Get_差し替えた結果(l_k別, [.. l_k別.Select(x => UnsupportedCircleOpener.Get_開いた配列群(x.A_配列群, l_索引, p_リード長))], メッセージID.裏付けの無い環を開いた);
            }

            l_k別 = Get_差し替えた結果(l_k別, LinkedCircleOpener.Get_開いた組群([.. l_k別.Select(x => x.A_配列群)], p_ペア列, p_リード長), メッセージID.両側が続く環を開いた);

            var l_写す環 = Get_写す環(l_k別);
            if (l_写す環.Count > 0)
            {
                Logger.V_出力(メッセージID.環をほかのkに写した, l_写す環.Count, string.Join(C_区切り, l_写す環.Select(x => $"k={x.A_k長} {x.A_環.A_配列.Length}bp")));
            }

            List<アセンブリ実行結果> l_結果 = [];
            for (var l_実行結果一覧の番号 = 0; l_実行結果一覧の番号 < p_実行結果一覧.Count; l_実行結果一覧の番号++)
            {
                var l_この環 = l_写す環.Where(x => x.A_k長 == l_k別[l_実行結果一覧の番号].A_k長).ToList();
                var l_外すID群 = l_この環.SelectMany(x => x.A_断片ID群).ToHashSet();
                List<(string A_ID, string A_配列)> l_配列群 = [.. l_k別[l_実行結果一覧の番号].A_配列群.Where(x => !l_外すID群.Contains(x.A_ID)), .. l_この環.Select(x => x.A_環)];
                if (l_配列群.SequenceEqual(l_元[l_実行結果一覧の番号].A_配列群))
                {
                    l_結果.Add(p_実行結果一覧[l_実行結果一覧の番号]);
                    continue;
                }

                var l_ディレクトリ = Directory.CreateDirectory(Path.Combine(p_一時ディレクトリ, $"k{l_k別[l_実行結果一覧の番号].A_k長}")).FullName;
                var l_scaffoldパス = Path.Combine(l_ディレクトリ, C_接頭辞 + Consts.Scaffoldファイル名);
                using (var l_書き込み = new FastaWriter(l_scaffoldパス))
                {
                    foreach (var (l_ID, l_配列) in l_配列群)
                    {
                        l_書き込み.V_書き込み(l_ID, l_配列);
                    }
                }

                var l_contigパス = Path.Combine(l_ディレクトリ, C_接頭辞 + AssemblyPipeline.C_Contigファイル名);
                MultiKAssembler.V_書き出し_N分割(l_scaffoldパス, l_contigパス);
                l_結果.Add(p_実行結果一覧[l_実行結果一覧の番号] with
                {
                    A_contigパス = l_contigパス,
                    A_scaffoldパス = l_scaffoldパス,
                });
            }

            return l_結果;
        }

        /// <summary>
        /// 環より大きい k の線状の配列が、環の全体を、両側に続きを持って継ぎ目の印なしに含む環を返す<br/>さらに大きい k でも同じ環に閉じているものは含めない
        /// </summary>
        /// <param name="p_k別">k ごとの配列</param>
        /// <returns>偽の環の k と配列 ID</returns>
        public static HashSet<(int A_k長, string A_ID)> Get_偽の環(IReadOnlyList<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> p_k別)
        {
            var l_環群 = Get_環群(p_k別);
            if (l_環群.Count == 0)
            {
                return [];
            }

            var (l_目印, l_種類数) = Get_目印(l_環群);
            var l_線状に含む = 0UL;
            foreach (var (l_k長, l_配列群) in p_k別)
            {
                var l_対象 = Get_印(l_環群, x => x.A_k長 < l_k長);
                var l_線状 = l_対象 == 0UL ? [] : l_配列群.Where(x => !Is環状(x.A_ID)).ToArray();
                _ = Parallel.For(0, l_線状.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i => Interlocked.Or(ref l_線状に含む, Get_線状に含む環(l_線状[i].A_配列, l_目印, l_種類数) & l_対象));
            }

            HashSet<(int, string)> l_結果 = [];
            var l_偽 = 0UL;
            foreach (var l_要素 in Enumerable.Range(0, l_環群.Count).Where(x => (l_線状に含む >> x & 1UL) != 0UL).OrderByDescending(x => l_環群[x].A_k長))
            {
                if (!Has同じ環(l_目印.Values, l_種類数, l_要素, Get_印(l_環群, x => x.A_k長 > l_環群[l_要素].A_k長) & ~l_偽))
                {
                    l_偽 |= 1UL << l_要素;
                    _ = l_結果.Add((l_環群[l_要素].A_k長, l_環群[l_要素].A_ID));
                }
            }

            return l_結果;
        }

        /// <summary>
        /// ある k で閉じた環を持たないほかの k のうち、その環の断片だけで環をほぼ覆うものを返す
        /// </summary>
        /// <param name="p_k別">k ごとの配列</param>
        /// <returns>環を写す k、写す環、代わりに外す断片の配列 ID</returns>
        public static List<(int A_k長, (string A_ID, string A_配列) A_環, List<string> A_断片ID群)> Get_写す環(IReadOnlyList<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> p_k別)
        {
            var l_環群 = Get_環群(p_k別).OrderByDescending(x => x.A_k長).ToList();
            if (l_環群.Count == 0)
            {
                return [];
            }

            var (l_目印, l_種類数) = Get_目印(l_環群);
            var l_代表 = 0UL;
            for (var l_環群の番号 = 0; l_環群の番号 < l_環群.Count; l_環群の番号++)
            {
                l_代表 |= Has同じ環(l_目印.Values, l_種類数, l_環群の番号, l_代表) ? 0UL : 1UL << l_環群の番号;
            }

            List<(int, (string, string), List<string>)> l_結果 = [];
            foreach (var (l_k長, l_配列群) in p_k別)
            {
                var l_余り = C_余ってよい延長 * l_k長;
                var l_対象 = l_配列群.Where(x => x.A_配列.Length <= l_環群.Max(y => y.A_配列.Length) + l_余り + l_k長).ToArray();
                var l_当たり群 = new (int A_窓数, Dictionary<int, (int A_件数, HashSet<UInt128> A_kmer)> A_環別)[l_対象.Length];
                _ = Parallel.For(0, l_対象.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i => l_当たり群[i] = Get_当たり(l_対象[i].A_配列, l_目印, l_代表));
                for (var l_環群の番号 = 0; l_環群の番号 < l_環群.Count; l_環群の番号++)
                {
                    var l_当たる番号群 = Enumerable.Range(0, l_対象.Length).Where(x => l_当たり群[x].A_環別.ContainsKey(l_環群の番号)).ToList();
                    if (l_当たる番号群.Any(x => Is環状(l_対象[x].A_ID) && l_当たり群[x].A_環別[l_環群の番号].A_kmer.Count * 2 >= l_種類数[l_環群の番号]))
                    {
                        continue;
                    }

                    HashSet<UInt128> l_覆ったkmer = [];
                    var l_断片群 = l_当たる番号群.Where(x => !Is環状(l_対象[x].A_ID) && l_当たり群[x].A_環別[l_環群の番号].A_件数 >= C_含むとみなす割合 * l_当たり群[x].A_窓数).OrderByDescending(x => l_対象[x].A_配列.Length).Where(x => Is追加(l_覆ったkmer, l_当たり群[x].A_環別[l_環群の番号].A_kmer)).ToList();
                    if (l_覆ったkmer.Count >= C_含むとみなす割合 * l_種類数[l_環群の番号] && l_断片群.Sum(x => Math.Max(0, l_対象[x].A_配列.Length - l_k長 + 1)) <= l_環群[l_環群の番号].A_配列.Length + l_余り)
                    {
                        l_結果.Add((l_k長, ($"{Consts.補完配列の接頭辞}{l_環群[l_環群の番号].A_k長}_{l_環群[l_環群の番号].A_ID}", l_環群[l_環群の番号].A_配列), [.. l_断片群.Select(x => l_対象[x].A_ID)]));
                    }
                }
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k ごとの配列群を、環を開いた後のものに差し替え、開いた環をログに出す
        /// </summary>
        /// <param name="p_k別">k ごとの配列</param>
        /// <param name="p_開いた後">環を開いた後の配列群 (並びは k ごとの配列と同じ)</param>
        /// <param name="p_メッセージ">開いた環があるときに出すメッセージ</param>
        /// <returns></returns>
        private static List<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> Get_差し替えた結果(List<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> p_k別, List<List<(string A_ID, string A_配列)>> p_開いた後, メッセージID p_メッセージ)
        {
            var l_開いた環 = p_k別.Zip(p_開いた後).SelectMany(x => x.First.A_配列群.Except(x.Second).Select(y => (x.First.A_k長, y.A_ID))).ToHashSet();
            if (l_開いた環.Count > 0)
            {
                Logger.V_出力(p_メッセージ, l_開いた環.Count, Get_一覧(p_k別, (x, y) => l_開いた環.Contains((x, y.A_ID))));
            }

            return [.. p_k別.Zip(p_開いた後, (x, y) => (x.A_k長, y))];
        }

        /// <summary>
        /// ログに並べる、条件に当たる配列の k と長さの一覧を作る
        /// </summary>
        /// <param name="p_k別">k ごとの配列</param>
        /// <param name="p_条件">k と配列が当たるか</param>
        /// <returns></returns>
        private static string Get_一覧(IEnumerable<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> p_k別, Func<int, (string A_ID, string A_配列), bool> p_条件)
        {
            return string.Join(C_区切り, p_k別.SelectMany(x => x.A_配列群.Where(y => p_条件(x.A_k長, y)).Select(y => $"k={x.A_k長} {y.A_配列.Length}bp")));
        }

        /// <summary>
        /// 調べる環を集める
        /// </summary>
        /// <param name="p_k別">k ごとの配列</param>
        /// <returns>環の k、配列 ID、配列</returns>
        private static List<(int A_k長, string A_ID, string A_配列)> Get_環群(IReadOnlyList<(int A_k長, List<(string A_ID, string A_配列)> A_配列群)> p_k別)
        {
            return [.. p_k別.SelectMany(x => x.A_配列群.Where(y => Is環状(y.A_ID) && y.A_配列.Length >= C_照合するk長 && y.A_配列.Length <= C_調べる環の最長).Select(y => (x.A_k長, y.A_ID, y.A_配列))).Take(C_調べる環の最大数)];
        }

        /// <summary>
        /// 環の k-mer に、その環の番号の印を付ける
        /// </summary>
        /// <param name="p_環群">環</param>
        /// <returns>k-mer の正規形ごとの印と、環ごとの k-mer の種類数</returns>
        private static (Dictionary<UInt128, ulong> A_目印, int[] A_種類数) Get_目印(List<(int A_k長, string A_ID, string A_配列)> p_環群)
        {
            Dictionary<UInt128, ulong> l_目印 = [];
            for (var l_環群の番号 = 0; l_環群の番号 < p_環群.Count; l_環群の番号++)
            {
                V_登録_環(l_目印, p_環群[l_環群の番号].A_配列, 1UL << l_環群の番号);
            }

            return (l_目印, [.. Enumerable.Range(0, p_環群.Count).Select(x => l_目印.Values.Count(y => (y >> x & 1UL) != 0UL))]);
        }

        /// <summary>
        /// 配列の k-mer のうち、代表の環にあるものを環ごとに集める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_目印">k-mer の正規形ごとの、含む環の印</param>
        /// <param name="p_代表">代表の環の印</param>
        /// <returns>塩基だけの k-mer の数と、環ごとの当たった数と種類</returns>
        private static (int A_窓数, Dictionary<int, (int A_件数, HashSet<UInt128> A_kmer)> A_環別) Get_当たり(string p_配列, Dictionary<UInt128, ulong> p_目印, ulong p_代表)
        {
            var l_窓数 = 0;
            Dictionary<int, (int A_件数, HashSet<UInt128> A_kmer)> l_環別 = [];
            for (var l_配列の位置 = 0; l_配列の位置 + C_照合するk長 <= p_配列.Length; l_配列の位置++)
            {
                if (!KmerPacking.Is成功_正規化パック(p_配列, l_配列の位置, C_照合するk長, out var l_鍵))
                {
                    continue;
                }

                l_窓数++;
                for (var l_印 = p_目印.GetValueOrDefault(l_鍵) & p_代表; l_印 != 0UL; l_印 &= l_印 - 1UL)
                {
                    var l_環 = BitOperations.TrailingZeroCount(l_印);
                    var (l_件数, l_kmer) = l_環別.GetValueOrDefault(l_環, (0, []));
                    _ = l_kmer.Add(l_鍵);
                    l_環別[l_環] = (l_件数 + 1, l_kmer);
                }
            }

            return (l_窓数, l_環別);
        }

        /// <summary>
        /// 集合に足し、増えたかを返す
        /// </summary>
        /// <param name="p_集合">足す先</param>
        /// <param name="p_足すもの">足すもの</param>
        /// <returns></returns>
        private static bool Is追加(HashSet<UInt128> p_集合, HashSet<UInt128> p_足すもの)
        {
            var l_前 = p_集合.Count;
            p_集合.UnionWith(p_足すもの);
            return p_集合.Count > l_前;
        }

        /// <summary>
        /// 環状の配列か
        /// </summary>
        /// <param name="p_ID">配列 ID</param>
        /// <returns></returns>
        private static bool Is環状(string p_ID)
        {
            return p_ID.Contains(Consts.環状の目印, StringComparison.OrdinalIgnoreCase);
        }

        /// <summary>
        /// 条件に当たる環の印を合わせた値を返す
        /// </summary>
        /// <param name="p_環群">環の一覧</param>
        /// <param name="p_条件">環が当たるか</param>
        /// <returns></returns>
        private static ulong Get_印(List<(int A_k長, string A_ID, string A_配列)> p_環群, Func<(int A_k長, string A_ID, string A_配列), bool> p_条件)
        {
            var l_印 = 0UL;
            for (var l_環群の番号 = 0; l_環群の番号 < p_環群.Count; l_環群の番号++)
            {
                l_印 |= p_条件(p_環群[l_環群の番号]) ? 1UL << l_環群の番号 : 0UL;
            }

            return l_印;
        }

        /// <summary>
        /// 環の k-mer に印を付ける (終わりから始まりへ回り込むものを含む)
        /// </summary>
        /// <param name="p_目印">k-mer の正規形ごとの、含む環の印</param>
        /// <param name="p_環">環の配列</param>
        /// <param name="p_印">この環の印</param>
        private static void V_登録_環(Dictionary<UInt128, ulong> p_目印, string p_環, ulong p_印)
        {
            var l_一周 = p_環 + p_環[..(C_照合するk長 - 1)];
            for (var l_環の位置 = 0; l_環の位置 < p_環.Length; l_環の位置++)
            {
                if (KmerPacking.Is成功_正規化パック(l_一周, l_環の位置, C_照合するk長, out var l_鍵))
                {
                    p_目印[l_鍵] = p_目印.GetValueOrDefault(l_鍵) | p_印;
                }
            }
        }

        /// <summary>
        /// 線状の配列が、全体を両側に続きを持って含む環の印を返す
        /// </summary>
        /// <param name="p_配列">線状の配列</param>
        /// <param name="p_目印">k-mer の正規形ごとの、含む環の印</param>
        /// <param name="p_種類数">環ごとの k-mer の種類数</param>
        /// <returns></returns>
        private static ulong Get_線状に含む環(string p_配列, Dictionary<UInt128, ulong> p_目印, int[] p_種類数)
        {
            var l_結果 = 0UL;
            Dictionary<int, (int A_最初, int A_最後, HashSet<UInt128> A_見たkmer)> l_途中 = [];
            for (var l_配列の位置 = 0; l_配列の位置 + C_照合するk長 <= p_配列.Length; l_配列の位置++)
            {
                if (!KmerPacking.Is成功_正規化パック(p_配列, l_配列の位置, C_照合するk長, out var l_鍵) || !p_目印.TryGetValue(l_鍵, out var l_印))
                {
                    continue;
                }

                for (; l_印 != 0UL; l_印 &= l_印 - 1UL)
                {
                    var l_環 = BitOperations.TrailingZeroCount(l_印);
                    if (l_途中.TryGetValue(l_環, out var l_塊) && l_配列の位置 - l_塊.A_最後 < C_片側に要る長さ)
                    {
                        _ = l_塊.A_見たkmer.Add(l_鍵);
                        l_途中[l_環] = (l_塊.A_最初, l_配列の位置, l_塊.A_見たkmer);
                        continue;
                    }

                    l_結果 |= l_塊.A_見たkmer is not null && Has両側の続き(p_配列, l_塊, p_種類数[l_環]) ? 1UL << l_環 : 0UL;
                    l_途中[l_環] = (l_配列の位置, l_配列の位置, [l_鍵]);
                }
            }

            foreach (var (l_環, l_塊) in l_途中)
            {
                l_結果 |= Has両側の続き(p_配列, l_塊, p_種類数[l_環]) ? 1UL << l_環 : 0UL;
            }

            return l_結果;
        }

        /// <summary>
        /// 続けて当たった塊が環の k-mer をほぼすべて含み、継ぎ目の印を挟まずに両側に続きがあるか
        /// </summary>
        /// <param name="p_配列">線状の配列</param>
        /// <param name="p_塊">最初と最後の当たりの位置と、当たった k-mer</param>
        /// <param name="p_種類数">環の k-mer の種類数</param>
        /// <returns></returns>
        private static bool Has両側の続き(string p_配列, (int A_最初, int A_最後, HashSet<UInt128> A_見たkmer) p_塊, int p_種類数)
        {
            var l_終わり = p_塊.A_最後 + C_照合するk長;
            return p_塊.A_見たkmer.Count >= C_含むとみなす割合 * p_種類数 && Is塩基のみ(p_配列, p_塊.A_最初 - C_片側に要る長さ, l_終わり + C_片側に要る長さ);
        }

        /// <summary>
        /// 範囲が配列に収まり、塩基だけから成るか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_開始">開始位置</param>
        /// <param name="p_終了">終了位置 (含まない)</param>
        /// <returns></returns>
        private static bool Is塩基のみ(string p_配列, int p_開始, int p_終了)
        {
            return p_開始 >= 0 && p_終了 <= p_配列.Length && p_配列.AsSpan(p_開始, p_終了 - p_開始).IndexOfAnyExcept(Consts.塩基文字) < 0;
        }

        /// <summary>
        /// 印を付けた環のどれかが、その環とほぼ同じ k-mer から成るか
        /// </summary>
        /// <param name="p_印群">k-mer ごとの、含む環の印</param>
        /// <param name="p_種類数">環ごとの k-mer の種類数</param>
        /// <param name="p_環">比べる環の番号</param>
        /// <param name="p_相手">比べる相手の環の印</param>
        /// <returns></returns>
        private static bool Has同じ環(IReadOnlyCollection<ulong> p_印群, int[] p_種類数, int p_環, ulong p_相手)
        {
            for (; p_相手 != 0UL; p_相手 &= p_相手 - 1UL)
            {
                var l_両方 = p_相手 & (~p_相手 + 1UL) | 1UL << p_環;
                if (p_印群.Count(x => (x & l_両方) == l_両方) >= C_含むとみなす割合 * Math.Max(p_種類数[p_環], p_種類数[BitOperations.TrailingZeroCount(p_相手)]))
                {
                    return true;
                }
            }

            return false;
        }

        #endregion
    }
}
