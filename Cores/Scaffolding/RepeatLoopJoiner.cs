using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 2 コピーの反復が 1 本の配列として残り、その前後の 4 つの端のうち 2 つが 1 本の配列の両端であるとき、手前 → 反復 → 間 → 反復 → 先 の順に繋ぐ<br/>
    /// もう 1 つの組み合わせ (手前 → 反復 → 先) では、間の配列が反復 1 つと一緒に別の環になる<br/>
    /// 反復の 2 コピーが途中で違うとリードが割れる所は、どちらのコピーの配列か決まらないので N にする<br/>
    /// 配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class RepeatLoopJoiner
    {
        #region 定数

        /// <summary>
        /// 繋ぐ配列の最短の長さ
        /// </summary>
        internal const int C_対象の最短長 = 500;

        /// <summary>
        /// 反復の前に来る端の数と、後ろに来る端の数 (反復のコピー数)
        /// </summary>
        private const int C_コピー数 = 2;

        /// <summary>
        /// 間の配列と周りの深さの比の上限 (1 コピーと 2 コピーの中間)。間が深い側にも浅い側にも使う
        /// </summary>
        private const double C_深さの比の上限 = 1.5;

        /// <summary>
        /// 周りの深さを見る、手前と先の繋ぐ側の長さ
        /// </summary>
        private const int C_周りの長さ = 3_000;

        /// <summary>
        /// コピーの違いを見る k-mer の長さの下限
        /// </summary>
        private const int C_最短のk長 = 41;

        /// <summary>
        /// コピーの違いを見る k-mer の長さの上限
        /// </summary>
        private const int C_最長のk長 = 91;

        /// <summary>
        /// コピーの違いを見る k-mer の、リード長に対する比
        /// </summary>
        private const double C_k長のリード長に対する比 = 0.6;

        /// <summary>
        /// コピーの違いとみなす、反復と違う塩基に続くリードの本数の下限
        /// </summary>
        private const int C_違う塩基の本数の下限 = 3;

        /// <summary>
        /// コピーの違いとみなす、反復と違う塩基に続くリードの割合の下限 (コピーが違えばおよそ半分になる)
        /// </summary>
        private const double C_違う塩基の割合の下限 = 0.25;

        /// <summary>
        /// 次の塩基を見るリードの数の上限
        /// </summary>
        private const int C_数える上限 = 10_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 両端が同じ反復に入る配列を、反復の配列で手前と先に繋ぎ、使った反復を外す (2 コピーが違う反復は、違う区間を N にして繋ぎ、外さない)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_索引">リードの索引 (深さとコピーの違いを見る)</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_統計">繋いだ結果の統計</param>
        /// <returns>繋いだ後の配列の ID と配列 (ほかの配列は元の順と ID のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_索引, int p_リード長, out 両端が同じ反復の配列を繋いだ統計 p_統計)
        {
            var l_頂点 = ReadWalkJoiner.Get_頂点群(p_配列群);
            var l_片長 = l_頂点.Select((x, l_番号) => Util.Is環状の名前(p_配列群[l_番号 / 2].A_ID) ? 0 : EndOverlapJoiner.Get_右端の片長(x)).ToArray();
            var l_相手 = EndOverlapJoiner.Get_重なる相手(l_頂点, l_片長);
            var l_輪群 = Get_輪群(l_頂点, l_片長, l_相手);
            var l_深い配列群 = TandemEndJoiner.Get_深い配列群(p_配列群, [.. l_輪群.SelectMany(static x => new[] { x.A_手前 / 2, x.A_間 / 2, x.A_先 / 2, }).Distinct()], p_索引);
            var l_深い数 = l_輪群.RemoveAll(x => l_深い配列群.Contains(x.A_手前 / 2) || l_深い配列群.Contains(x.A_先 / 2) || (l_深い配列群.Contains(x.A_間 / 2) && Is間が隣より深い(l_頂点, x, p_索引)));
            var l_全体の深さ = l_輪群.Count == 0 ? 0 : TandemEndJoiner.Get_全体の深さ(p_配列群, p_索引);
            var l_浅い数 = l_輪群.RemoveAll(x => Is間が周りより浅い(l_頂点, x, p_索引, l_全体の深さ));
            if (l_輪群.Count == 0)
            {
                p_統計 = new 両端が同じ反復の配列を繋いだ統計(0, l_深い数, l_浅い数, 0, 0);
                return [.. p_配列群];
            }

            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            HashSet<string> l_外す反復群 = [];
            foreach (var l_輪 in l_輪群)
            {
                var l_埋める反復 = Get_違う区間をNにした反復(l_頂点, l_相手, l_輪, p_索引, p_リード長);
                V_記録_繋ぎ方(l_埋める反復, l_相手, l_出る, l_入る, l_輪.A_手前, l_輪.A_反復, l_輪.A_間);
                V_記録_繋ぎ方(l_埋める反復, l_相手, l_出る, l_入る, l_輪.A_間, l_輪.A_反復, l_輪.A_先);
                if (l_埋める反復 == l_頂点[l_輪.A_反復])
                {
                    _ = l_外す反復群.Add(p_配列群[l_輪.A_反復 / 2].A_ID);
                }
            }

            var l_書き出した配列群 = ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out var l_繋いだ組数);
            _ = l_書き出した配列群.RemoveAll(x => l_外す反復群.Contains(x.A_ID));
            p_統計 = new 両端が同じ反復の配列を繋いだ統計(l_輪群.Count, l_深い数, l_浅い数, l_繋いだ組数, l_輪群.Count - l_外す反復群.Count);
            return l_書き出した配列群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 端の重なりだけから、1 本の配列の両端が同じ反復に入る形を求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_片長">頂点ごとの右端の片の長さ (環状の配列は 0)</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <returns>見つけた形 (反復の配列の順)</returns>
        private static List<反復の輪> Get_輪群(string[] p_頂点, int[] p_片長, Dictionary<int, int>[] p_相手)
        {
            List<反復の輪> l_輪群 = [];
            for (var l_反復 = 0; l_反復 < p_頂点.Length; l_反復 += 2)
            {
                if (p_片長[l_反復] == p_頂点[l_反復].Length && Get_輪(p_相手, l_反復) is { } l_輪 && Is端の相手が反復だけ(p_相手, l_輪)
                    && p_頂点[l_輪.A_手前].Length >= C_対象の最短長 && p_頂点[l_輪.A_間].Length >= C_対象の最短長 && p_頂点[l_輪.A_先].Length >= C_対象の最短長
                    && Is反復が重なりより長い(p_頂点, p_相手, l_輪))
                {
                    l_輪群.Add(l_輪);
                }
            }

            return l_輪群;
        }

        /// <summary>
        /// 反復の前後の相手が 2 つずつで、そのうち 1 本が前と後ろの両方に同じ向きで来るかを調べる
        /// </summary>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_反復">反復の頂点</param>
        /// <returns>見つけた形、無ければ null (手前と先が同じ配列なら、環が 1 つか 2 つか決まらないので null)</returns>
        private static 反復の輪? Get_輪(Dictionary<int, int>[] p_相手, int p_反復)
        {
            if (p_相手[p_反復].Count != C_コピー数 || p_相手[p_反復 ^ 1].Count != C_コピー数)
            {
                return null;
            }

            var l_後ろ群 = p_相手[p_反復].Keys.ToArray();
            var l_前群 = p_相手[p_反復 ^ 1].Keys.Select(static x => x ^ 1).ToArray();
            var l_間群 = l_後ろ群.Intersect(l_前群).ToArray();
            if (l_間群.Length != 1)
            {
                return null;
            }

            var l_間 = l_間群[0];
            var l_手前 = l_前群.Single(x => x != l_間);
            var l_先 = l_後ろ群.Single(x => x != l_間);
            return l_手前 / 2 == l_先 / 2 || l_手前 / 2 == l_間 / 2 || l_先 / 2 == l_間 / 2 ? null : new 反復の輪(p_反復, l_手前, l_間, l_先);
        }

        /// <summary>
        /// 繋ぐ 4 つの端に重なる配列が、反復だけか
        /// </summary>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_輪">調べる形</param>
        /// <returns>どの端も反復だけに重なれば true</returns>
        private static bool Is端の相手が反復だけ(Dictionary<int, int>[] p_相手, 反復の輪 p_輪)
        {
            return p_相手[p_輪.A_手前].Count == 1 && p_相手[p_輪.A_間].Count == 1 && p_相手[p_輪.A_間 ^ 1].Count == 1 && p_相手[p_輪.A_先 ^ 1].Count == 1;
        }

        /// <summary>
        /// 反復が、どちらの通り方でも両側の重なりの合計より長いか (間に入れる配列が残るか)
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_輪">調べる形</param>
        /// <returns>長ければ true</returns>
        private static bool Is反復が重なりより長い(string[] p_頂点, Dictionary<int, int>[] p_相手, 反復の輪 p_輪)
        {
            var l_前の重なり = Math.Max(p_相手[p_輪.A_手前][p_輪.A_反復], p_相手[p_輪.A_間][p_輪.A_反復]);
            var l_後ろの重なり = Math.Max(p_相手[p_輪.A_反復][p_輪.A_間], p_相手[p_輪.A_反復][p_輪.A_先]);
            return p_頂点[p_輪.A_反復].Length > l_前の重なり + l_後ろの重なり;
        }

        /// <summary>
        /// 間の配列が、手前と先の繋ぐ側のどちらよりも深いか (複製の起点の近くのように、辺りがそろって深い所と見分ける)
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_輪">調べる形</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>深ければ true</returns>
        private static bool Is間が隣より深い(string[] p_頂点, 反復の輪 p_輪, ReadMinimizerIndex p_索引)
        {
            var (l_手前, l_先) = Get_繋ぐ側の深さ(p_頂点, p_輪, p_索引);
            return ErrorFragmentRemover.Get_中央の本数([p_頂点[p_輪.A_間]], p_索引) > C_深さの比の上限 * Math.Max(l_手前, l_先);
        }

        /// <summary>
        /// 間の配列が、全体よりも、手前と先の繋ぐ側のどちらよりも浅いか (同じ反復を 1 つ持つ、コピー数の少ないプラスミドを見分ける)<br/>
        /// 周りの深さを見る長さより短い間は、深さが局所の揺れで決まるので浅いとみなさない
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_輪">調べる形</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_全体の深さ">全体の深さの中央</param>
        /// <returns>浅ければ true</returns>
        private static bool Is間が周りより浅い(string[] p_頂点, 反復の輪 p_輪, ReadMinimizerIndex p_索引, int p_全体の深さ)
        {
            if (p_頂点[p_輪.A_間].Length < C_周りの長さ)
            {
                return false;
            }

            var (l_手前, l_先) = Get_繋ぐ側の深さ(p_頂点, p_輪, p_索引);
            return C_深さの比の上限 * ErrorFragmentRemover.Get_中央の本数([p_頂点[p_輪.A_間]], p_索引) < Math.Min(p_全体の深さ, Math.Min(l_手前, l_先));
        }

        /// <summary>
        /// 手前の終わりと先の始まりの、深さの中央を求める
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_輪">調べる形</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>手前の深さと先の深さ (リードの本数)</returns>
        private static (int A_手前, int A_先) Get_繋ぐ側の深さ(string[] p_頂点, 反復の輪 p_輪, ReadMinimizerIndex p_索引)
        {
            var l_手前 = p_頂点[p_輪.A_手前];
            var l_先 = p_頂点[p_輪.A_先];
            return (
                ErrorFragmentRemover.Get_中央の本数([l_手前[^Math.Min(l_手前.Length, C_周りの長さ)..]], p_索引),
                ErrorFragmentRemover.Get_中央の本数([l_先[..Math.Min(l_先.Length, C_周りの長さ)]], p_索引));
        }

        /// <summary>
        /// 反復の 2 コピーが違う区間 (リードが割れる最初の位置から最後の位置まで) を N にした反復の配列を返す
        /// </summary>
        /// <param name="p_頂点">向き付きの配列</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_輪">調べる形</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>反復の配列 (違う区間が無ければ元のまま)</returns>
        private static string Get_違う区間をNにした反復(string[] p_頂点, Dictionary<int, int>[] p_相手, 反復の輪 p_輪, ReadMinimizerIndex p_索引, int p_リード長)
        {
            var l_反復 = p_頂点[p_輪.A_反復];
            var l_k長 = Math.Clamp((int)(C_k長のリード長に対する比 * p_リード長) | 1, C_最短のk長, C_最長のk長);
            var l_始め = Math.Min(p_相手[p_輪.A_手前][p_輪.A_反復], p_相手[p_輪.A_間][p_輪.A_反復]);
            var l_終わり = l_反復.Length - Math.Min(p_相手[p_輪.A_反復][p_輪.A_間], p_相手[p_輪.A_反復][p_輪.A_先]);
            var l_位置群 = Get_割れる位置群(l_反復, p_索引, l_k長)
                .Concat(Get_割れる位置群(p_頂点[p_輪.A_反復 ^ 1], p_索引, l_k長).Select(x => l_反復.Length - 1 - x))
                .Where(x => x >= l_始め && x < l_終わり)
                .ToList();
            if (l_位置群.Count == 0)
            {
                return l_反復;
            }

            var l_最初 = l_位置群.Min();
            var l_最後 = l_位置群.Max();
            return $"{l_反復[..l_最初]}{new string(Consts.塩基コード.N, l_最後 - l_最初 + 1)}{l_反復[(l_最後 + 1)..]}";
        }

        /// <summary>
        /// 直前の k-mer を含むリードが、配列と違う 1 つの塩基にも続く位置を求める
        /// </summary>
        /// <param name="p_配列">調べる配列 (N を含まない)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>割れる位置 (昇順)</returns>
        private static IEnumerable<int> Get_割れる位置群(string p_配列, ReadMinimizerIndex p_索引, int p_k長)
        {
            for (var l_位置 = p_k長; l_位置 < p_配列.Length; l_位置++)
            {
                var l_次の塩基群 = p_索引.Get_前後群(p_配列.AsSpan(l_位置 - p_k長, p_k長), 1, C_数える上限).Where(static x => x.A_続き.Length > 0).Select(static x => x.A_続き[0]).ToList();
                var l_違う本数 = l_次の塩基群.Where(x => x != p_配列[l_位置]).GroupBy(static x => x).Select(static x => x.Count()).DefaultIfEmpty(0).Max();
                if (l_違う本数 >= C_違う塩基の本数の下限 && l_違う本数 >= C_違う塩基の割合の下限 * l_次の塩基群.Count)
                {
                    yield return l_位置;
                }
            }
        }

        /// <summary>
        /// 前の配列から反復を通って後ろの配列へ続く繋ぎ方を、両方の向きで記録する
        /// </summary>
        /// <param name="p_埋める反復">間に入れる反復の配列 (反復の頂点の向き)</param>
        /// <param name="p_相手">頂点ごとの、末尾に先頭が重なる頂点と重なりの長さ</param>
        /// <param name="p_出る">頂点ごとの、続く頂点と間に入れる配列 (書き込む)</param>
        /// <param name="p_入る">頂点ごとの、前に来る頂点 (書き込む)</param>
        /// <param name="p_前">前の配列の頂点</param>
        /// <param name="p_反復">反復の頂点</param>
        /// <param name="p_後ろ">後ろの配列の頂点</param>
        private static void V_記録_繋ぎ方(string p_埋める反復, Dictionary<int, int>[] p_相手, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る, int p_前, int p_反復, int p_後ろ)
        {
            var l_埋める配列 = p_埋める反復[p_相手[p_前][p_反復]..^p_相手[p_反復][p_後ろ]];
            p_出る[p_前] = (p_後ろ, 0, l_埋める配列, 0);
            p_出る[p_後ろ ^ 1] = (p_前 ^ 1, 0, Util.V_逆相補_曖昧塩基あり(l_埋める配列), 0);
            p_入る[p_後ろ] = p_前;
            p_入る[p_前 ^ 1] = p_後ろ ^ 1;
        }

        #endregion
    }
}
