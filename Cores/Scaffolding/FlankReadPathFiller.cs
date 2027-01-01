using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 最後まで残った N の列を、両脇の片に触れるリードとその相方だけから作った k-mer の道で埋める<br/>
    /// k-mer は、2 回以上出るものと、全部の塩基の品質が高いリードに 1 回でも出るものを使う。<br/>
    /// 道がただ 1 本なら丸ごと埋め、2 本以上なら、どの道にも共通の頭と尾だけを埋めて間は N のまま残す<br/>
    /// どちらもできなければ、1 回だけの k-mer も使って長さを合わせ、確かな塩基だけを書く (ConfidentBaseFiller)
    /// </summary>
    internal static class FlankReadPathFiller
    {
        #region 定数

        /// <summary>
        /// 道を辿る k-mer の長さ
        /// </summary>
        internal const int C_k長 = 31;

        /// <summary>
        /// リードを集めるのに見る、両脇の片の長さ
        /// </summary>
        private const int C_片の長さ = 300;

        /// <summary>
        /// リードが片に触れるかを見る k-mer の間隔
        /// </summary>
        private const int C_触れるかを見る間隔 = 4;

        /// <summary>
        /// 1 つの N の列に集めるリードの数の上限、超えたら埋めない (両脇がアダプタなどで、別の場所のリードまで集まっている)
        /// </summary>
        internal const int C_集めるリードの上限 = 32_768;

        /// <summary>
        /// 確かな塩基に要る品質 (Phred)
        /// </summary>
        private const int C_確かな品質 = 20;

        /// <summary>
        /// 端の k-mer がリードに無いとき、片の端から内へずらす長さの上限
        /// </summary>
        private const int C_端から削る上限 = 100;

        /// <summary>
        /// 端の k-mer を内へずらす幅
        /// </summary>
        private const int C_端から削る幅 = 10;

        /// <summary>
        /// 埋める間の長さの上限
        /// </summary>
        private const int C_間の長さの上限 = 500;

        /// <summary>
        /// 数える道の数の上限 (これに届いたら埋めない)
        /// </summary>
        private const int C_道の数の上限 = 50;

        /// <summary>
        /// 道を 1 塩基進める回数の上限
        /// </summary>
        private const int C_進める回数の上限 = 20_000;

        /// <summary>
        /// リードが埋めた形と合うかを見るときに、隙間に入っているべき長さ
        /// </summary>
        private const int C_隙間に入る長さの下限 = 10;

        /// <summary>
        /// リードを埋めた形に置く場所を探す間隔
        /// </summary>
        private const int C_置く場所を探す間隔 = 3;

        /// <summary>
        /// 埋めた形と合うとみなす、確かな塩基の違いの上限
        /// </summary>
        private const int C_合うとみなす違いの上限 = 1;

        /// <summary>
        /// 埋めた形と食い違うとみなす、確かな塩基の違いの下限
        /// </summary>
        private const int C_食い違うとみなす違いの下限 = 3;

        /// <summary>
        /// 長さが決まらないまま残す N の数の下限
        /// </summary>
        private const int C_残すNの最少数 = 10;

        /// <summary>
        /// リードの照合を並列にする 1 まとまりのペア数
        /// </summary>
        private const int C_照合のバッチサイズ = 8_192;

        /// <summary>
        /// 塩基 1 つを表すビット数
        /// </summary>
        private const int C_塩基のビット数 = 2;

        /// <summary>
        /// 塩基 1 つのビットのマスク
        /// </summary>
        private const ulong C_塩基のマスク = 3UL;

        /// <summary>
        /// k-mer のビットのマスク
        /// </summary>
        private const ulong C_kmerのマスク = (1UL << (C_塩基のビット数 * C_k長)) - 1UL;

        /// <summary>
        /// k-mer の先頭の塩基までのビットのずれ
        /// </summary>
        private const int C_先頭のずれ = C_塩基のビット数 * (C_k長 - 1);

        /// <summary>
        /// 2 ビットの値の順に並べた塩基
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の N の列を、両脇のリードの道で埋める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ペア群">リードの組を流す関数 (N の列があるときだけ 1 回呼ぶ)。品質は Phred 値、逆リードが無ければ空</param>
        /// <param name="p_統計">結果の統計</param>
        /// <param name="p_残る列の数">配列の ID ごとの、長さが決まった N の列の番号 (埋める前の配列での 0 始まり) と、そこに残った N の列の数 (丸ごと埋めたら 0)</param>
        /// <param name="p_出現数の下限">1 以上なら、この数以上出る k-mer の道だけで埋める (品質の高い 1 本だけの k-mer も、確かな塩基だけを書く埋め方も使わない)</param>
        /// <returns>埋めた後の配列の ID と配列 (順と ID は入力のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_埋めた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Func<IEnumerable<(string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質)>> p_ペア群, out 両脇の道で埋めた統計 p_統計, out Dictionary<string, Dictionary<int, int>> p_残る列の数, int p_出現数の下限 = 0)
        {
            p_残る列の数 = [];
            var l_片群 = Get_片群(p_配列群);
            if (l_片群.Count == 0)
            {
                p_統計 = default;
                return [.. p_配列群];
            }

            var l_リード群 = Get_触れるリード群(l_片群, p_ペア群());
            var l_結果群 = new (両脇の道の判定 A_判定, 両脇の道の埋め方? A_埋め方)[l_片群.Count];
            _ = Parallel.For(0, l_片群.Count, Get_並列設定(), l_番号 =>
            {
                if (l_リード群[l_番号].Count > C_集めるリードの上限)
                {
                    l_結果群[l_番号] = (両脇の道の判定.道が多い, null);
                    return;
                }

                var l_数えた表 = FlankKmerCounter.Get_数えた表(l_リード群[l_番号], C_k長);
                var l_kmer群 = p_出現数の下限 > 0 ? FlankKmerCounter.Get_両方の向き_出現数で(l_数えた表, C_k長, p_出現数の下限) : FlankKmerCounter.Get_両方の向き(l_数えた表, C_k長, true);
                var l_結果 = Get_埋め方(l_片群[l_番号], l_リード群[l_番号], l_kmer群);
                l_結果群[l_番号] = l_結果.A_埋め方 is null && p_出現数の下限 <= 0 && ConfidentBaseFiller.Get_埋め方(l_片群[l_番号], l_リード群[l_番号], l_数えた表, l_kmer群) is { } l_埋め方 ? (両脇の道の判定.確かな塩基だけを書いた, l_埋め方) : l_結果;
            });
            var l_出力 = new List<(string A_ID, string A_配列)>(p_配列群.Count);
            var l_次の片 = 0;
            for (var l_配列番号 = 0; l_配列番号 < p_配列群.Count; l_配列番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_配列番号];
                var l_始めの片 = l_次の片;
                while (l_次の片 < l_片群.Count && l_片群[l_次の片].A_配列番号 == l_配列番号)
                {
                    l_次の片++;
                }

                Dictionary<int, int> l_残る列の数 = [];
                l_出力.Add((l_ID, Get_書き換えた配列(l_配列, l_片群, l_結果群, l_始めの片, l_次の片, l_残る列の数)));
                if (l_残る列の数.Count > 0)
                {
                    p_残る列の数[l_ID] = l_残る列の数;
                }
            }

            p_統計 = new 両脇の道で埋めた統計(l_片群.Count, Get_数(l_結果群, 両脇の道の判定.埋めた), Get_数(l_結果群, 両脇の道の判定.一部を埋めた), Get_数(l_結果群, 両脇の道の判定.確かな塩基だけを書いた), Get_数(l_結果群, 両脇の道の判定.道が無い), Get_数(l_結果群, 両脇の道の判定.道が多い), Get_数(l_結果群, 両脇の道の判定.食い違う));
            return l_出力;
        }

        /// <summary>
        /// 長さ不明のギャップの N の列の番号を、書き換えた後の配列での番号に付け直す
        /// </summary>
        /// <param name="p_長さ不明の番号">長さ不明のギャップの N の列の番号 (書き換える前)</param>
        /// <param name="p_残る列の数">長さが決まった N の列の番号 (同じ) と、そこに残った N の列の数</param>
        /// <returns>長さが決まらなかったものだけの、書き換えた後の番号</returns>
        public static HashSet<int> Get_変えた後の番号(IReadOnlySet<int> p_長さ不明の番号, IReadOnlyDictionary<int, int> p_残る列の数)
        {
            return [.. p_長さ不明の番号.Where(x => !p_残る列の数.ContainsKey(x)).Select(x => x + p_残る列の数.Where(y => y.Key < x).Sum(static y => y.Value - 1))];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 つの N の列の埋め方を、両脇に触れるリードから求める
        /// </summary>
        /// <param name="p_片">N の列と両脇の片</param>
        /// <param name="p_リード群">両脇に触れるリードとその相方 (配列と Phred 値)</param>
        /// <param name="p_kmer群">使ってよい k-mer (2 回以上出るものと、全部の塩基が確かなリードに出るもの)</param>
        /// <returns>判定と埋め方 (埋めなければ null)</returns>
        internal static (両脇の道の判定 A_判定, 両脇の道の埋め方? A_埋め方) Get_埋め方(両脇の片 p_片, IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群, HashSet<ulong> p_kmer群)
        {
            if (Get_端の削り(p_片.A_左, true, p_kmer群) is not { } l_左の削り || Get_端の削り(p_片.A_右, false, p_kmer群) is not { } l_右の削り)
            {
                return (両脇の道の判定.道が無い, null);
            }

            var l_始まり = p_片.A_左.Substring(p_片.A_左.Length - l_左の削り - C_k長, C_k長);
            var l_終わり = p_片.A_右.Substring(l_右の削り, C_k長);
            var l_道群 = Get_道群(l_始まり, l_終わり, C_間の長さの上限 + C_k長 + l_左の削り + l_右の削り, p_kmer群, out var l_Is打ち切り);
            if (l_Is打ち切り)
            {
                return (両脇の道の判定.道が多い, null);
            }

            if (l_道群.Count == 0)
            {
                return (両脇の道の判定.道が無い, null);
            }

            if (l_道群.Count == 1)
            {
                return Is食い違う(p_片, l_左の削り, l_右の削り, l_道群[0], p_リード群) ? (両脇の道の判定.食い違う, null) : (両脇の道の判定.埋めた, new 両脇の道の埋め方(l_左の削り + C_k長, l_道群[0], 0, string.Empty, l_右の削り + C_k長, true));
            }

            return Get_共通の所だけの埋め方(p_片, l_左の削り, l_右の削り, l_道群) is { } l_埋め方 ? (両脇の道の判定.一部を埋めた, l_埋め方) : (両脇の道の判定.道が多い, null);
        }

        /// <summary>
        /// どの道にも共通の頭と尾だけを残し、間を N にする埋め方を求める
        /// </summary>
        /// <param name="p_片">N の列と両脇の片</param>
        /// <param name="p_左の削り">左の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_右の削り">右の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_道群">始まりの k-mer から終わりの k-mer までの道 (2 本以上)</param>
        /// <returns>埋め方、両脇より伸びず長さも決まらなければ null</returns>
        private static 両脇の道の埋め方? Get_共通の所だけの埋め方(両脇の片 p_片, int p_左の削り, int p_右の削り, List<string> p_道群)
        {
            var l_最短 = p_道群.Min(static x => x.Length);
            var l_頭 = 0;
            while (l_頭 < l_最短 && p_道群.TrueForAll(x => x[l_頭] == p_道群[0][l_頭]))
            {
                l_頭++;
            }

            var l_尾 = 0;
            while (l_尾 < l_最短 - l_頭 && p_道群.TrueForAll(x => x[^(l_尾 + 1)] == p_道群[0][^(l_尾 + 1)]))
            {
                l_尾++;
            }

            if (l_頭 < C_k長 || l_尾 < C_k長)
            {
                return null;
            }

            var l_Is同じ長さ = p_道群.TrueForAll(x => x.Length == l_最短);
            var l_伸び = l_頭 + l_尾 - (2 * C_k長) - p_左の削り - p_右の削り;
            if (!l_Is同じ長さ && l_伸び <= 0)
            {
                return null;
            }

            var l_元のNの数 = p_片.A_終わり - p_片.A_始め;
            var l_Nの数 = l_Is同じ長さ ? l_最短 - l_頭 - l_尾 : l_元のNの数 == FinalAssemblyPipeline.C_長さ不明のギャップ長 ? l_元のNの数 : Math.Max(C_残すNの最少数, l_元のNの数 - l_伸び);
            return new 両脇の道の埋め方(p_左の削り + C_k長, p_道群[0][..l_頭], l_Nの数, p_道群[0][^l_尾..], p_右の削り + C_k長, l_Is同じ長さ);
        }

        /// <summary>
        /// 埋めた形と食い違うリードが、合うリードより多いか<br/>
        /// 片の中の k-mer で場所が 1 つに決まり、隙間に C_隙間に入る長さの下限 以上入るリードだけを見る
        /// </summary>
        /// <param name="p_片">N の列と両脇の片</param>
        /// <param name="p_左の削り">左の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_右の削り">右の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_道">始まりの k-mer から終わりの k-mer までの道</param>
        /// <param name="p_リード群">両脇に触れるリードとその相方</param>
        /// <returns>食い違うほうが多ければ true</returns>
        private static bool Is食い違う(両脇の片 p_片, int p_左の削り, int p_右の削り, string p_道, IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群)
        {
            var l_形 = string.Concat(p_片.A_左.AsSpan(0, p_片.A_左.Length - p_左の削り - C_k長), p_道, p_片.A_右.AsSpan(p_右の削り + C_k長));
            var l_左の終わり = p_片.A_左.Length - p_左の削り;
            var l_右の始め = l_形.Length - (p_片.A_右.Length - p_右の削り);
            var l_隙間の始め = Math.Min(l_左の終わり, l_右の始め);
            var l_隙間の終わり = Math.Max(Math.Max(l_左の終わり, l_右の始め), l_隙間の始め + C_隙間に入る長さの下限);
            Dictionary<string, int> l_場所 = [];
            foreach (var l_位置 in Enumerable.Range(0, Math.Max(0, l_左の終わり - C_k長 + 1)).Concat(Enumerable.Range(Math.Max(0, l_右の始め), Math.Max(0, l_形.Length - C_k長 + 1 - Math.Max(0, l_右の始め)))))
            {
                var l_kmer = l_形.Substring(l_位置, C_k長);
                l_場所[l_kmer] = l_場所.ContainsKey(l_kmer) ? -1 : l_位置;
            }

            var l_合う数 = 0;
            var l_食い違う数 = 0;
            foreach (var (l_配列, l_品質) in p_リード群)
            {
                if (Get_違いの数(l_配列, l_品質, l_形, l_場所, l_隙間の始め, l_隙間の終わり) is not { } l_違い)
                {
                    continue;
                }

                l_合う数 += l_違い <= C_合うとみなす違いの上限 ? 1 : 0;
                l_食い違う数 += l_違い >= C_食い違うとみなす違いの下限 ? 1 : 0;
            }

            return l_食い違う数 > l_合う数;
        }

        /// <summary>
        /// リードを埋めた形に置いたときの、確かな塩基の違いの数
        /// </summary>
        /// <param name="p_配列">リードの配列</param>
        /// <param name="p_品質">リードの Phred 値</param>
        /// <param name="p_形">埋めた形</param>
        /// <param name="p_場所">片の k-mer から埋めた形での位置を引く表、2 か所以上に出るものは負</param>
        /// <param name="p_隙間の始め">埋めた形での隙間の始まり</param>
        /// <param name="p_隙間の終わり">埋めた形での隙間の終わり (含まない)</param>
        /// <returns>違いの数、置けないか隙間に入らなければ null</returns>
        private static int? Get_違いの数(string p_配列, byte[] p_品質, string p_形, Dictionary<string, int> p_場所, int p_隙間の始め, int p_隙間の終わり)
        {
            foreach (var l_Is逆 in new[] { false, true })
            {
                var l_配列 = l_Is逆 ? Util.V_逆相補_曖昧塩基あり(p_配列) : p_配列;
                for (var l_位置 = 0; l_位置 + C_k長 <= l_配列.Length; l_位置 += C_置く場所を探す間隔)
                {
                    if (!p_場所.TryGetValue(l_配列.Substring(l_位置, C_k長), out var l_場所) || l_場所 < 0)
                    {
                        continue;
                    }

                    var l_始め = l_場所 - l_位置;
                    var l_終わり = Math.Min(l_始め + l_配列.Length, p_形.Length);
                    if (Math.Min(l_終わり, p_隙間の終わり) - Math.Max(l_始め, p_隙間の始め) < C_隙間に入る長さの下限)
                    {
                        return null;
                    }

                    var l_違い = 0;
                    for (var l_形の位置 = Math.Max(l_始め, 0); l_形の位置 < l_終わり; l_形の位置++)
                    {
                        var l_リードの位置 = l_形の位置 - l_始め;
                        l_違い += l_配列[l_リードの位置] != p_形[l_形の位置] && p_品質[l_Is逆 ? p_品質.Length - 1 - l_リードの位置 : l_リードの位置] >= C_確かな品質 ? 1 : 0;
                    }

                    return l_違い;
                }
            }

            return null;
        }

        /// <summary>
        /// 始まりの k-mer から終わりの k-mer までの道を集める
        /// </summary>
        /// <param name="p_始まり">始まりの k-mer</param>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_足す上限">始まりの k-mer に足す塩基の数の上限</param>
        /// <param name="p_kmer群">使ってよい k-mer</param>
        /// <param name="p_Is打ち切り">道の数か進めた回数が上限に届いたか</param>
        /// <returns>道の配列 (始まりと終わりの k-mer を含む)</returns>
        internal static List<string> Get_道群(string p_始まり, string p_終わり, int p_足す上限, HashSet<ulong> p_kmer群, out bool p_Is打ち切り)
        {
            p_Is打ち切り = false;
            if (p_始まり == p_終わり)
            {
                return [p_始まり];
            }

            var l_始まり = Get_値(p_始まり);
            var l_終わり = Get_値(p_終わり);
            var l_残り = Get_終わりまでの長さ(l_終わり, p_足す上限, p_kmer群);
            if (!l_残り.ContainsKey(l_始まり))
            {
                return [];
            }

            List<string> l_道群 = [];
            var l_積み = new Stack<(ulong A_値, int A_深さ, char A_塩基)>();
            var l_道 = new StringBuilder(p_始まり);
            l_積み.Push((l_始まり, 0, default));
            var l_回数 = 0;
            while (l_積み.TryPop(out var l_今))
            {
                l_回数++;
                if (l_回数 > C_進める回数の上限)
                {
                    p_Is打ち切り = true;
                    return l_道群;
                }

                if (l_今.A_深さ > 0)
                {
                    l_道.Length = C_k長 + l_今.A_深さ - 1;
                    _ = l_道.Append(l_今.A_塩基);
                }

                if (l_今.A_値 == l_終わり && l_今.A_深さ > 0)
                {
                    l_道群.Add(l_道.ToString());
                    if (l_道群.Count >= C_道の数の上限)
                    {
                        p_Is打ち切り = true;
                        return l_道群;
                    }
                }

                for (var l_塩基番号 = 0; l_塩基番号 < C_塩基.Length; l_塩基番号++)
                {
                    var l_次 = ((l_今.A_値 << C_塩基のビット数) & C_kmerのマスク) | (uint)l_塩基番号;
                    if (l_残り.TryGetValue(l_次, out var l_残りの長さ) && l_今.A_深さ + 1 + l_残りの長さ <= p_足す上限)
                    {
                        l_積み.Push((l_次, l_今.A_深さ + 1, C_塩基[l_塩基番号]));
                    }
                }
            }

            return l_道群;
        }

        /// <summary>
        /// 終わりの k-mer へ着ける k-mer ごとに、着くまでに足す塩基の最少の数を求める
        /// </summary>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_上限">足す塩基の数の上限</param>
        /// <param name="p_kmer群">使ってよい k-mer</param>
        /// <returns>k-mer から最少の数を引く表</returns>
        private static Dictionary<ulong, int> Get_終わりまでの長さ(ulong p_終わり, int p_上限, HashSet<ulong> p_kmer群)
        {
            var l_長さ = new Dictionary<ulong, int> { [p_終わり] = 0 };
            var l_待ち = new Queue<ulong>([p_終わり]);
            while (l_待ち.TryDequeue(out var l_今))
            {
                var l_次の長さ = l_長さ[l_今] + 1;
                if (l_次の長さ > p_上限)
                {
                    break;
                }

                for (var l_塩基番号 = 0; l_塩基番号 < C_塩基.Length; l_塩基番号++)
                {
                    var l_前 = (l_今 >> C_塩基のビット数) | ((ulong)l_塩基番号 << C_先頭のずれ);
                    if (p_kmer群.Contains(l_前) && l_長さ.TryAdd(l_前, l_次の長さ))
                    {
                        l_待ち.Enqueue(l_前);
                    }
                }
            }

            return l_長さ;
        }

        /// <summary>
        /// 片の端の k-mer がリードにあるまで内へずらした長さを求める
        /// </summary>
        /// <param name="p_片">片の配列</param>
        /// <param name="p_Is末尾">片の末尾の側か</param>
        /// <param name="p_kmer群">使ってよい k-mer</param>
        /// <returns>ずらした長さ、上限まで見つからなければ null</returns>
        private static int? Get_端の削り(string p_片, bool p_Is末尾, HashSet<ulong> p_kmer群)
        {
            for (var l_削り = 0; l_削り <= C_端から削る上限 && p_片.Length - l_削り >= C_k長; l_削り += C_端から削る幅)
            {
                var l_kmer = p_片.AsSpan(p_Is末尾 ? p_片.Length - l_削り - C_k長 : l_削り, C_k長);
                if (!l_kmer.ContainsAnyExcept(C_塩基) && p_kmer群.Contains(Get_値(l_kmer)))
                {
                    return l_削り;
                }
            }

            return null;
        }

        /// <summary>
        /// リードの組を 1 回読み、片の k-mer を持つリードとその相方を、N の列ごとに集める
        /// </summary>
        /// <param name="p_片群">N の列と両脇の片</param>
        /// <param name="p_ペア群">リードの組</param>
        /// <returns>N の列ごとのリード (読み込み順、C_集めるリードの上限 を超えたら、そこで集めるのをやめる)</returns>
        private static List<(string A_配列, byte[] A_品質)>[] Get_触れるリード群(List<両脇の片> p_片群, IEnumerable<(string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質)> p_ペア群)
        {
            Dictionary<ulong, List<int>> l_表 = [];
            for (var l_番号 = 0; l_番号 < p_片群.Count; l_番号++)
            {
                foreach (var l_片 in new[] { p_片群[l_番号].A_左, p_片群[l_番号].A_右 })
                {
                    for (var l_位置 = 0; l_位置 + C_k長 <= l_片.Length; l_位置++)
                    {
                        if (Get_正準値(l_片.AsSpan(l_位置, C_k長)) is not { } l_値)
                        {
                            continue;
                        }

                        if (!l_表.TryGetValue(l_値, out var l_番号群))
                        {
                            l_番号群 = [];
                            l_表[l_値] = l_番号群;
                        }

                        if (l_番号群.Count == 0 || l_番号群[^1] != l_番号)
                        {
                            l_番号群.Add(l_番号);
                        }
                    }
                }
            }

            var l_ふるい = new SeedSieve(l_表.Keys);
            var l_結果 = Enumerable.Range(0, p_片群.Count).Select(static _ => new List<(string A_配列, byte[] A_品質)>()).ToArray();
            foreach (var l_まとまり in p_ペア群.Chunk(C_照合のバッチサイズ))
            {
                var l_当たり群 = new SortedSet<int>?[l_まとまり.Length];
                _ = Parallel.For(0, l_まとまり.Length, Get_並列設定(), l_番号 =>
                {
                    SortedSet<int>? l_当たり = null;
                    V_足す_触れる番号(l_まとまり[l_番号].A_順, l_表, l_ふるい, ref l_当たり);
                    V_足す_触れる番号(l_まとまり[l_番号].A_逆, l_表, l_ふるい, ref l_当たり);
                    l_当たり群[l_番号] = l_当たり;
                });
                for (var l_番号 = 0; l_番号 < l_まとまり.Length; l_番号++)
                {
                    foreach (var l_片の番号 in (l_当たり群[l_番号] ?? []).Where(x => l_結果[x].Count <= C_集めるリードの上限))
                    {
                        l_結果[l_片の番号].Add((l_まとまり[l_番号].A_順, l_まとまり[l_番号].A_順の品質));
                        l_結果[l_片の番号].Add((l_まとまり[l_番号].A_逆, l_まとまり[l_番号].A_逆の品質));
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// リードの k-mer を間を置いて引き、触れる N の列の番号を足す
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_表">片の正準の k-mer から N の列の番号を引く表</param>
        /// <param name="p_ふるい">表のふるい</param>
        /// <param name="p_当たり">触れる N の列の番号 (足す先、無ければ作る)</param>
        private static void V_足す_触れる番号(string p_リード, Dictionary<ulong, List<int>> p_表, SeedSieve p_ふるい, ref SortedSet<int>? p_当たり)
        {
            var (l_順, l_逆, l_連続) = (0UL, 0UL, 0);
            for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
            {
                var l_塩基番号 = ReadEndJoiner.Get_塩基値(p_リード[l_位置]);
                if (l_塩基番号 < 0)
                {
                    l_連続 = 0;
                    continue;
                }

                l_順 = ((l_順 << C_塩基のビット数) & C_kmerのマスク) | (uint)l_塩基番号;
                l_逆 = (l_逆 >> C_塩基のビット数) | ((C_塩基のマスク - (uint)l_塩基番号) << C_先頭のずれ);
                l_連続++;
                if (l_連続 >= C_k長 && (l_位置 + 1 - C_k長) % C_触れるかを見る間隔 == 0 && p_ふるい.Isありうる(Math.Min(l_順, l_逆)) && p_表.TryGetValue(Math.Min(l_順, l_逆), out var l_番号群))
                {
                    p_当たり ??= [];
                    p_当たり.UnionWith(l_番号群);
                }
            }
        }

        /// <summary>
        /// 配列群の N の列と両脇の片を、配列の順・位置の順に並べる
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>N の列と両脇の片</returns>
        private static List<両脇の片> Get_片群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            List<両脇の片> l_片群 = [];
            for (var l_配列番号 = 0; l_配列番号 < p_配列群.Count; l_配列番号++)
            {
                var l_配列 = p_配列群[l_配列番号].A_配列;
                var l_列群 = OverlapGapFolder.Get_Nの列群(l_配列);
                for (var l_列番号 = 0; l_列番号 < l_列群.Count; l_列番号++)
                {
                    var (l_始め, l_終わり) = l_列群[l_列番号];
                    var l_左の始め = Math.Max(l_列番号 > 0 ? l_列群[l_列番号 - 1].A_終わり : 0, l_始め - C_片の長さ);
                    var l_右の終わり = Math.Min(l_列番号 + 1 < l_列群.Count ? l_列群[l_列番号 + 1].A_始め : l_配列.Length, l_終わり + C_片の長さ);
                    l_片群.Add(new 両脇の片(l_配列番号, l_列番号, l_始め, l_終わり, l_配列[l_左の始め..l_始め].ToUpperInvariant(), l_配列[l_終わり..l_右の終わり].ToUpperInvariant()));
                }
            }

            return l_片群;
        }

        /// <summary>
        /// 1 本の配列の N の列を、決まった埋め方で前から書き換える<br/>
        /// 前の列の右の削りと次の列の左の削りが片の中で重なるときは、次の列を埋めない
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_片群">N の列と両脇の片</param>
        /// <param name="p_結果群">N の列ごとの判定と埋め方 (埋めなかった列の判定は書き直す)</param>
        /// <param name="p_始めの片">この配列の最初の N の列の番号</param>
        /// <param name="p_次の片">この配列の最後の N の列の次の番号</param>
        /// <param name="p_残る列の数">長さが決まった列の番号と、そこに残った N の列の数 (足す先)</param>
        /// <returns>書き換えた配列</returns>
        private static string Get_書き換えた配列(string p_配列, List<両脇の片> p_片群, (両脇の道の判定 A_判定, 両脇の道の埋め方? A_埋め方)[] p_結果群, int p_始めの片, int p_次の片, Dictionary<int, int> p_残る列の数)
        {
            var l_出力 = new StringBuilder(p_配列.Length);
            var l_次の始め = 0;
            for (var l_番号 = p_始めの片; l_番号 < p_次の片; l_番号++)
            {
                if (p_結果群[l_番号].A_埋め方 is not { } l_埋め方)
                {
                    continue;
                }

                var l_片 = p_片群[l_番号];
                var l_左の終わり = l_片.A_始め - l_埋め方.A_左の削り;
                if (l_左の終わり < l_次の始め)
                {
                    p_結果群[l_番号] = (両脇の道の判定.道が無い, null);
                    continue;
                }

                _ = l_出力.Append(p_配列, l_次の始め, l_左の終わり - l_次の始め).Append(l_埋め方.A_頭).Append(Consts.塩基コード.N, l_埋め方.A_Nの数).Append(l_埋め方.A_尾);
                l_次の始め = l_片.A_終わり + l_埋め方.A_右の削り;
                if (l_埋め方.A_Is長さが決まる)
                {
                    p_残る列の数[l_片.A_列番号] = OverlapGapFolder.Get_Nの列群(l_埋め方.A_頭).Count + (l_埋め方.A_Nの数 > 0 ? 1 : 0);
                }
            }

            return l_出力.Append(p_配列, l_次の始め, p_配列.Length - l_次の始め).ToString();
        }

        /// <summary>
        /// k-mer の、逆相補と比べて小さいほうの値
        /// </summary>
        /// <param name="p_kmer">k-mer の配列</param>
        /// <returns>値、A・C・G・T 以外があれば null</returns>
        private static ulong? Get_正準値(ReadOnlySpan<char> p_kmer)
        {
            ulong l_順 = 0UL, l_逆 = 0UL;
            foreach (var l_塩基 in p_kmer)
            {
                var l_塩基番号 = C_塩基.IndexOf(l_塩基, StringComparison.Ordinal);
                if (l_塩基番号 < 0)
                {
                    return null;
                }

                l_順 = (l_順 << C_塩基のビット数) | (uint)l_塩基番号;
                l_逆 = (l_逆 >> C_塩基のビット数) | ((C_塩基のマスク - (uint)l_塩基番号) << C_先頭のずれ);
            }

            return Math.Min(l_順, l_逆);
        }

        /// <summary>
        /// A・C・G・T だけの k-mer を 2 ビットずつ詰めた値
        /// </summary>
        /// <param name="p_kmer">k-mer の配列</param>
        /// <returns>値</returns>
        internal static ulong Get_値(ReadOnlySpan<char> p_kmer)
        {
            var l_値 = 0UL;
            foreach (var l_塩基 in p_kmer)
            {
                l_値 = (l_値 << C_塩基のビット数) | (uint)C_塩基.IndexOf(l_塩基, StringComparison.Ordinal);
            }

            return l_値;
        }

        /// <summary>
        /// 判定が同じ N の列の数
        /// </summary>
        /// <param name="p_結果群">N の列ごとの判定と埋め方</param>
        /// <param name="p_判定">数える判定</param>
        /// <returns>数</returns>
        private static int Get_数((両脇の道の判定 A_判定, 両脇の道の埋め方? A_埋め方)[] p_結果群, 両脇の道の判定 p_判定)
        {
            return p_結果群.Count(x => x.A_判定 == p_判定);
        }

        /// <summary>
        /// 設定のスレッド数での並列の設定
        /// </summary>
        /// <returns>並列の設定</returns>
        private static ParallelOptions Get_並列設定()
        {
            return new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
        }

        #endregion
    }
}
