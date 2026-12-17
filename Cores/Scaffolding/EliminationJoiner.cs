using System.Text;
using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 2 コピーの反復が 1 本の短い配列 (型) として残り、型に端が載る 4 本のうち片方の組だけがギャップで繋がっているとき、残った入口と出口を型の配列で繋ぐ (消去法)<br/>
    /// 片は配列をギャップで分けたもので、片 i の順向きを端 2i、逆相補を端 2i+1 とする (端は、その向きの片の右端を指す)
    /// </summary>
    internal static class EliminationJoiner
    {
        #region 定数

        /// <summary>
        /// 型と片の端を突き合わせる鍵の長さ
        /// </summary>
        private const int C_鍵長 = 31;

        /// <summary>
        /// 型の最短の長さ (反復の入口と出口の枝を、リードの索引に問い合わせられる長さ)
        /// </summary>
        private const int C_型の最短長 = ReadMinimizerIndex.C_最短の問い合わせ長;

        /// <summary>
        /// 型の最長の長さ
        /// </summary>
        internal const int C_型の最長長 = 1_000;

        /// <summary>
        /// 繋ぐ配列の最短の長さ
        /// </summary>
        internal const int C_対象の最短長 = 500;

        /// <summary>
        /// 型の入口に載る片の数と、出口に載る片の数 (反復のコピー数)
        /// </summary>
        private const int C_コピー数 = 2;

        /// <summary>
        /// 枝のリードを数える上限
        /// </summary>
        private const int C_枝を数える上限 = 1_000;

        /// <summary>
        /// ほかの枝が、2 本の枝の少ないほうのこの分の 1 より多ければ、3 本目の枝とみなす
        /// </summary>
        private const int C_ほかの枝の比の分母 = 5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 消去法で決まる入口と出口を型の配列で繋ぎ、すでに繋がっている組のギャップも型の配列で埋めて、使った型を外す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列 (ギャップは N の連続か未確認の繋ぎ目の印)</param>
        /// <param name="p_索引">リードの索引を返す関数 (候補があるときだけ呼ぶ)。作れなければ null を返す</param>
        /// <param name="p_候補数">配列だけから決まった候補の数</param>
        /// <param name="p_繋いだ数">繋いだ組の数</param>
        /// <returns>繋いだ後の配列の ID と配列 (ほかの配列は元の順と ID のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Func<ReadMinimizerIndex?> p_索引, out int p_候補数, out int p_繋いだ数)
        {
            var l_片群 = Get_片群(p_配列群);
            var l_端 = new string[2 * l_片群.Count];
            for (var l_片群の番号 = 0; l_片群の番号 < l_片群.Count; l_片群の番号++)
            {
                var (l_配列番号, l_始め, l_長さ) = l_片群[l_片群の番号];
                l_端[2 * l_片群の番号] = p_配列群[l_配列番号].A_配列.Substring(l_始め, l_長さ);
                l_端[(2 * l_片群の番号) + 1] = Util.V_逆相補_曖昧塩基あり(l_端[2 * l_片群の番号]);
            }

            var l_候補群 = Get_候補群(p_配列群, l_片群, l_端);
            p_候補数 = l_候補群.Count;
            p_繋いだ数 = 0;
            if (l_候補群.Count == 0 || p_索引() is not { } l_索引)
            {
                return [.. p_配列群];
            }

            _ = l_候補群.RemoveAll(x => !Is枝が2本だけ(l_端[2 * x.A_型], l_端[x.A_入口], l_端[x.A_繋がった入口], l_索引) || !Is枝が2本だけ(l_端[(2 * x.A_型) + 1], l_端[x.A_出口 ^ 1], l_端[x.A_繋がった出口 ^ 1], l_索引));
            return l_候補群.Count == 0 ? [.. p_配列群] : Get_候補を繋いだ配列群(p_配列群, l_片群, l_端, l_候補群, out p_繋いだ数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列をギャップで分けた片を、配列の順に返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>片の配列の番号、始まりの位置、長さ</returns>
        private static List<(int A_配列番号, int A_始め, int A_長さ)> Get_片群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            List<(int A_配列番号, int A_始め, int A_長さ)> l_片群 = [];
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                var l_配列 = p_配列群[l_配列群の番号].A_配列;
                var l_始め = 0;
                for (var l_位置 = 0; l_位置 <= l_配列.Length; l_位置++)
                {
                    if (l_位置 < l_配列.Length && !Util.Isギャップ文字(l_配列[l_位置]))
                    {
                        continue;
                    }

                    if (l_位置 > l_始め)
                    {
                        l_片群.Add((l_配列群の番号, l_始め, l_位置 - l_始め));
                    }

                    l_始め = l_位置 + 1;
                }
            }

            return l_片群;
        }

        /// <summary>
        /// 配列だけを見て、消去法で入口と出口が決まる型の候補を返す (同じ端や同じ型を使う候補は、どれも採らない)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_片群">片</param>
        /// <param name="p_端">向き付きの片の配列</param>
        /// <returns>型の片の番号と、残った入口と出口、すでに繋がっている入口と出口 (どれも型の順向きに合わせた向き付きの片)</returns>
        private static List<消去法の候補> Get_候補群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_長さ)> p_片群, string[] p_端)
        {
            var l_末尾 = new Dictionary<string, List<int>>(StringComparer.Ordinal);
            for (var l_辺 = 0; l_辺 < p_端.Length; l_辺++)
            {
                if (p_端[l_辺].Length < C_鍵長)
                {
                    continue;
                }

                var l_鍵 = p_端[l_辺][^C_鍵長..];
                if (!l_末尾.TryGetValue(l_鍵, out var l_群))
                {
                    l_末尾[l_鍵] = l_群 = [];
                }

                l_群.Add(l_辺);
            }

            List<消去法の候補> l_候補群 = [];
            for (var l_片群の番号 = 0; l_片群の番号 < p_片群.Count; l_片群の番号++)
            {
                var l_長さ = p_片群[l_片群の番号].A_長さ;
                if (l_長さ is >= C_型の最短長 and <= C_型の最長長 && l_長さ == p_配列群[p_片群[l_片群の番号].A_配列番号].A_配列.Length
                    && Get_載る端(p_端[2 * l_片群の番号], l_末尾, p_端) is { } l_入口群 && Get_載る端(p_端[(2 * l_片群の番号) + 1], l_末尾, p_端) is { } l_出口群
                    && Get_残りの組(p_配列群, p_片群, l_入口群, [.. l_出口群.Select(x => x ^ 1)]) is { } l_組
                    && Get_載る長さ(p_端[l_組.A_入口], p_端[2 * l_片群の番号]) + Get_載る長さ(p_端[l_組.A_出口 ^ 1], p_端[(2 * l_片群の番号) + 1]) <= l_長さ
                    && Get_載る長さ(p_端[l_組.A_繋がった入口], p_端[2 * l_片群の番号]) + Get_載る長さ(p_端[l_組.A_繋がった出口 ^ 1], p_端[(2 * l_片群の番号) + 1]) <= l_長さ)
                {
                    l_候補群.Add(new 消去法の候補(l_片群の番号, l_組.A_入口, l_組.A_出口, l_組.A_繋がった入口, l_組.A_繋がった出口));
                }
            }

            var l_使う数 = l_候補群.SelectMany(Get_使う端).CountBy(x => x).ToDictionary();
            _ = l_候補群.RemoveAll(x => Get_使う端(x).Any(e => l_使う数[e] > 1));
            return l_候補群;
        }

        /// <summary>
        /// 候補が使う端 (型は両方の端)
        /// </summary>
        /// <param name="p_候補">候補</param>
        /// <returns>端の番号</returns>
        private static int[] Get_使う端(消去法の候補 p_候補)
        {
            return [2 * p_候補.A_型, (2 * p_候補.A_型) + 1, p_候補.A_入口, p_候補.A_出口 ^ 1, p_候補.A_繋がった入口, p_候補.A_繋がった出口 ^ 1];
        }

        /// <summary>
        /// 型の先頭から途中まで一致する末尾を持ち、型の手前へ続く片を返す (型に丸ごと入る片は除く)
        /// </summary>
        /// <param name="p_型">向き付きの型の配列</param>
        /// <param name="p_末尾">片の末尾の鍵から、向き付きの片への表</param>
        /// <param name="p_端">向き付きの片の配列</param>
        /// <returns>向き付きの片。型の途中で一致が切れる片があるか、数がコピー数と違えば null</returns>
        private static List<int>? Get_載る端(string p_型, Dictionary<string, List<int>> p_末尾, string[] p_端)
        {
            var l_鍵の表 = p_末尾.GetAlternateLookup<ReadOnlySpan<char>>();
            List<int> l_載る端 = [];
            for (var l_終わり = C_鍵長; l_終わり <= p_型.Length; l_終わり++)
            {
                if (!l_鍵の表.TryGetValue(p_型.AsSpan(l_終わり - C_鍵長, C_鍵長), out var l_群))
                {
                    continue;
                }

                foreach (var l_片 in l_群)
                {
                    var l_配列 = p_端[l_片];
                    var l_一致 = Get_末尾の一致(l_配列, p_型.AsSpan(0, l_終わり));
                    if (l_一致 == l_配列.Length)
                    {
                        continue;
                    }

                    if (l_一致 < l_終わり || l_載る端.Count == C_コピー数)
                    {
                        return null;
                    }

                    l_載る端.Add(l_片);
                }
            }

            return l_載る端.Count == C_コピー数 ? l_載る端 : null;
        }

        /// <summary>
        /// 2 つの配列の末尾から、続けて一致する長さ
        /// </summary>
        /// <param name="p_左">配列</param>
        /// <param name="p_右">配列</param>
        /// <returns>一致する長さ</returns>
        private static int Get_末尾の一致(ReadOnlySpan<char> p_左, ReadOnlySpan<char> p_右)
        {
            var l_長さ = 0;
            while (l_長さ < p_左.Length && l_長さ < p_右.Length && p_左[^(l_長さ + 1)] == p_右[^(l_長さ + 1)])
            {
                l_長さ++;
            }

            return l_長さ;
        }

        /// <summary>
        /// 片の末尾が、型の先頭から何塩基目までに載るか (Get_載る端 が返した片で使う)
        /// </summary>
        /// <param name="p_片">向き付きの片の配列</param>
        /// <param name="p_型">向き付きの型の配列</param>
        /// <returns>載る長さ</returns>
        private static int Get_載る長さ(string p_片, string p_型)
        {
            var l_長さ = Math.Min(p_片.Length - 1, p_型.Length);
            while (!p_片.EndsWith(p_型[..l_長さ], StringComparison.Ordinal))
            {
                l_長さ--;
            }

            return l_長さ;
        }

        /// <summary>
        /// 向き付きの片の右に、ギャップを挟んで並ぶ片
        /// </summary>
        /// <param name="p_片群">片</param>
        /// <param name="p_端">向き付きの片</param>
        /// <returns>右に並ぶ向き付きの片、無ければ -1</returns>
        private static int Get_次の片(List<(int A_配列番号, int A_始め, int A_長さ)> p_片群, int p_端)
        {
            var l_次 = (p_端 / 2) + ((p_端 & 1) == 0 ? 1 : -1);
            return l_次 >= 0 && l_次 < p_片群.Count && p_片群[l_次].A_配列番号 == p_片群[p_端 / 2].A_配列番号 ? (2 * l_次) + (p_端 & 1) : -1;
        }

        /// <summary>
        /// 入口 2 つと出口 2 つのうち、1 組がギャップで直に繋がり、残りの入口と出口が別の配列の端にあれば、その組み合わせを返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_片群">片</param>
        /// <param name="p_入口群">型の手前から入る向き付きの片</param>
        /// <param name="p_出口群">型の先へ出る向き付きの片</param>
        /// <returns>残った入口と出口、すでに繋がっている入口と出口。決まらなければ null</returns>
        private static (int A_入口, int A_出口, int A_繋がった入口, int A_繋がった出口)? Get_残りの組(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_長さ)> p_片群, List<int> p_入口群, List<int> p_出口群)
        {
            var l_繋がった番号 = p_出口群.Contains(Get_次の片(p_片群, p_入口群[0])) ? 0 : 1;
            var l_繋がった入口 = p_入口群[l_繋がった番号];
            var l_入口 = p_入口群[1 - l_繋がった番号];
            var l_繋がった出口 = Get_次の片(p_片群, l_繋がった入口);
            if (!p_出口群.Contains(l_繋がった出口))
            {
                return null;
            }

            var l_出口 = p_出口群[0] == l_繋がった出口 ? p_出口群[1] : p_出口群[0];
            var l_入口の配列 = p_配列群[p_片群[l_入口 / 2].A_配列番号];
            var l_出口の配列 = p_配列群[p_片群[l_出口 / 2].A_配列番号];
            return Get_次の片(p_片群, l_入口) >= 0 || Get_次の片(p_片群, l_出口 ^ 1) >= 0 || p_片群[l_入口 / 2].A_配列番号 == p_片群[l_出口 / 2].A_配列番号
                || !Is対象(l_入口の配列) || !Is対象(l_出口の配列)
                ? null
                : (l_入口, l_出口, l_繋がった入口, l_繋がった出口);
        }

        /// <summary>
        /// 繋ぐ対象の配列か (短くなく、環状の印が無い)
        /// </summary>
        /// <param name="p_配列">配列の ID と配列</param>
        /// <returns>対象なら true</returns>
        private static bool Is対象((string A_ID, string A_配列) p_配列)
        {
            return p_配列.A_配列.Length >= C_対象の最短長 && !p_配列.A_ID.Contains(Consts.環状の目印, StringComparison.OrdinalIgnoreCase);
        }

        /// <summary>
        /// リードで見て、型の手前に続く塩基が 2 つの片の塩基だけか
        /// </summary>
        /// <param name="p_型">向き付きの型の配列</param>
        /// <param name="p_片1">型の手前から入る片の配列</param>
        /// <param name="p_片2">型の手前から入るもう 1 つの片の配列</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>2 つの片の塩基が違い、ほかの塩基のリードが少なければ true</returns>
        private static bool Is枝が2本だけ(string p_型, string p_片1, string p_片2, ReadMinimizerIndex p_索引)
        {
            var l_塩基1 = p_片1[^(Get_載る長さ(p_片1, p_型) + 1)];
            var l_塩基2 = p_片2[^(Get_載る長さ(p_片2, p_型) + 1)];
            if (l_塩基1 == l_塩基2)
            {
                return false;
            }

            var l_先頭 = p_型[..(C_型の最短長 - 1)];
            var l_少ないほう = Math.Min(Get_枝の数(l_塩基1), Get_枝の数(l_塩基2));
            return l_少ないほう > 0 && Consts.塩基文字.Where(x => x != l_塩基1 && x != l_塩基2).All(x => Get_枝の数(x) * C_ほかの枝の比の分母 <= l_少ないほう);

            int Get_枝の数(char p_塩基)
            {
                return p_索引.Get_出現数(p_塩基 + l_先頭, C_枝を数える上限);
            }
        }

        /// <summary>
        /// 候補の入口と出口を型で繋ぎ、すでに繋がっている組のギャップを型で埋めて、型を外した配列群を返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_片群">片</param>
        /// <param name="p_端">向き付きの片の配列</param>
        /// <param name="p_候補群">候補</param>
        /// <param name="p_繋いだ数">繋いだ組の数</param>
        /// <returns>繋いだ後の配列の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_候補を繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_長さ)> p_片群, string[] p_端, List<消去法の候補> p_候補群, out int p_繋いだ数)
        {
            var l_埋める = new Dictionary<int, string>();
            foreach (var l_候補 in p_候補群)
            {
                var l_間 = Get_間(p_端, l_候補.A_型, l_候補.A_繋がった入口, l_候補.A_繋がった出口);
                var l_Is順向き = (l_候補.A_繋がった入口 & 1) == 0;
                l_埋める[(l_Is順向き ? l_候補.A_繋がった入口 : l_候補.A_繋がった出口) / 2] = l_Is順向き ? l_間 : Util.V_逆相補(l_間);
            }

            var l_外す = p_候補群.Select(x => p_片群[x.A_型].A_配列番号).ToHashSet();
            var l_新しい番号 = new int[p_配列群.Count];
            List<(string A_ID, string A_配列)> l_残す配列群 = [];
            var l_埋めた配列群 = Get_埋めた配列群(p_配列群, p_片群, l_埋める);
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                l_新しい番号[l_配列群の番号] = l_残す配列群.Count;
                if (!l_外す.Contains(l_配列群の番号))
                {
                    l_残す配列群.Add((p_配列群[l_配列群の番号].A_ID, l_埋めた配列群[l_配列群の番号]));
                }
            }

            var l_頂点 = ReadWalkJoiner.Get_頂点群(l_残す配列群);
            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            foreach (var l_候補 in p_候補群)
            {
                var l_入口の頂点 = (2 * l_新しい番号[p_片群[l_候補.A_入口 / 2].A_配列番号]) + (l_候補.A_入口 & 1);
                var l_出口の頂点 = (2 * l_新しい番号[p_片群[l_候補.A_出口 / 2].A_配列番号]) + (l_候補.A_出口 & 1);
                var l_間 = Get_間(p_端, l_候補.A_型, l_候補.A_入口, l_候補.A_出口);
                l_出る[l_入口の頂点] = (l_出口の頂点, 0, l_間, 0);
                l_出る[l_出口の頂点 ^ 1] = (l_入口の頂点 ^ 1, 0, Util.V_逆相補(l_間), 0);
                l_入る[l_出口の頂点] = l_入口の頂点;
                l_入る[l_入口の頂点 ^ 1] = l_出口の頂点 ^ 1;
            }

            return ReadEndJoiner.Get_鎖にして書き出す(l_残す配列群, l_頂点, l_出る, l_入る, out p_繋いだ数);
        }

        /// <summary>
        /// 入口と出口の間に入る、型の配列 (どちらにも載っていない部分)
        /// </summary>
        /// <param name="p_端">向き付きの片の配列</param>
        /// <param name="p_型">型の片の番号</param>
        /// <param name="p_入口">入口の向き付きの片</param>
        /// <param name="p_出口">出口の向き付きの片</param>
        /// <returns>間の配列</returns>
        private static string Get_間(string[] p_端, int p_型, int p_入口, int p_出口)
        {
            return p_端[2 * p_型][Get_載る長さ(p_端[p_入口], p_端[2 * p_型])..^Get_載る長さ(p_端[p_出口 ^ 1], p_端[(2 * p_型) + 1])];
        }

        /// <summary>
        /// 指定した片の右のギャップを、配列で置き換えた配列群を返す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_片群">片</param>
        /// <param name="p_埋める">片の番号から、右のギャップに入れる配列への表</param>
        /// <returns>配列 (番号は元のまま)</returns>
        private static string[] Get_埋めた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_長さ)> p_片群, Dictionary<int, string> p_埋める)
        {
            string[] l_埋めた配列群 = [.. p_配列群.Select(x => x.A_配列)];
            foreach (var l_片番号 in p_埋める.Keys.OrderDescending())
            {
                var (l_配列番号, l_始め, l_長さ) = p_片群[l_片番号];
                var l_元 = l_埋めた配列群[l_配列番号];
                l_埋めた配列群[l_配列番号] = new StringBuilder(l_元, 0, l_始め + l_長さ, l_元.Length + p_埋める[l_片番号].Length)
                    .Append(p_埋める[l_片番号]).Append(l_元, p_片群[l_片番号 + 1].A_始め, l_元.Length - p_片群[l_片番号 + 1].A_始め).ToString();
            }

            return l_埋めた配列群;
        }

        #endregion
    }
}
