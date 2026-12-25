using Tsumiki.Commons;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 両脇の片に触れるリードの k-mer を 1 回だけのものも使って N の列を渡り、長さを合わせ、確かな塩基だけを書く (残りは 1 塩基ずつ N)<br/>
    /// 道は、確かでない k-mer を使う数が最小のもの。最小の道が 2 本以上でも長さが同じなら、違う塩基だけを N にする
    /// </summary>
    internal static class ConfidentBaseFiller
    {
        #region 定数

        /// <summary>
        /// 道を辿る k-mer の長さ (前から順に試す)
        /// </summary>
        private static readonly int[] C_k長群 = [31, 21];

        /// <summary>
        /// 確かな塩基に要る品質 (Phred)
        /// </summary>
        private const int C_確かな品質 = 20;

        /// <summary>
        /// 品質を見ずに確かとみなす、k-mer の出現数とリードの本数の下限
        /// </summary>
        private const int C_確かとみなす数 = 2;

        /// <summary>
        /// 端の k-mer が確かでないとき、片の端から内へずらす長さの上限
        /// </summary>
        private const int C_端から削る上限 = 100;

        /// <summary>
        /// 端の k-mer を内へずらす幅
        /// </summary>
        private const int C_端から削る幅 = 10;

        /// <summary>
        /// 渡る間の長さの上限
        /// </summary>
        private const int C_間の長さの上限 = 500;

        /// <summary>
        /// 最小の道を探すときに調べる k-mer の数の上限
        /// </summary>
        private const int C_調べるkmerの上限 = 40_000;

        /// <summary>
        /// 数える最小の道の数の上限 (これを超えたら渡らない)
        /// </summary>
        private const int C_道の数の上限 = 50;

        /// <summary>
        /// 最小の道を並べるときに溜める途中の道の数の上限
        /// </summary>
        private const int C_途中の道の上限 = 2_000;

        /// <summary>
        /// 道に輪があるかを見るときに進む歩数の上限
        /// </summary>
        private const int C_輪を探す歩数 = 600;

        /// <summary>
        /// 道に輪があるかを見るときに調べる k-mer の数の上限
        /// </summary>
        private const int C_輪を探すkmerの上限 = 3_000;

        /// <summary>
        /// リードを渡った形に置く種の長さ
        /// </summary>
        private const int C_種長 = 31;

        /// <summary>
        /// リードから種を取る間隔
        /// </summary>
        private const int C_種の間隔 = 3;

        /// <summary>
        /// 合う・食い違うを数えるリードが、間に入っているべき長さ
        /// </summary>
        private const int C_間に入る長さの下限 = 10;

        /// <summary>
        /// 渡った形と合うとみなす、確かな塩基の違いの上限
        /// </summary>
        private const int C_合うとみなす違いの上限 = 1;

        /// <summary>
        /// 渡った形と食い違うとみなす、確かな塩基の違いの下限
        /// </summary>
        private const int C_食い違うとみなす違いの下限 = 3;

        /// <summary>
        /// 塩基の支えに数えるリードの、確かな塩基の違いの上限
        /// </summary>
        private const int C_支えに数える違いの上限 = 3;

        /// <summary>
        /// 合うリードの本数に掛けて、食い違うリードの本数の上限にする比
        /// </summary>
        private const double C_食い違いの上限の比 = 0.3D;

        /// <summary>
        /// 塩基 1 つを表すビット数
        /// </summary>
        private const int C_塩基のビット数 = 2;

        /// <summary>
        /// 2 ビットの値の順に並べた塩基
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 1 つの N の列の埋め方を求める
        /// </summary>
        /// <param name="p_片">N の列と両脇の片</param>
        /// <param name="p_リード群">両脇に触れるリードとその相方 (配列と Phred 値)</param>
        /// <param name="p_数えた表">そのリードの、最初に試す長さの k-mer を数えた表</param>
        /// <param name="p_確か">そのうち確かな k-mer (両方の向き)</param>
        /// <returns>埋め方 (書かない塩基は頭の配列の中の N)、長さが決まらないかリードと食い違うなら null</returns>
        public static 両脇の道の埋め方? Get_埋め方(両脇の片 p_片, IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群, Dictionary<ulong, (int A_数, bool A_Is確か)> p_数えた表, HashSet<ulong> p_確か)
        {
            foreach (var l_k長 in C_k長群)
            {
                var l_Is最初 = l_k長 == C_k長群[0];
                var l_数えた表 = l_Is最初 ? p_数えた表 : FlankKmerCounter.Get_数えた表(p_リード群, l_k長);
                var l_確か = l_Is最初 ? p_確か : FlankKmerCounter.Get_両方の向き(l_数えた表, l_k長, true);
                if (Get_端の削り(p_片.A_左, true, l_確か, l_k長) is not { } l_左の削り || Get_端の削り(p_片.A_右, false, l_確か, l_k長) is not { } l_右の削り)
                {
                    continue;
                }

                var l_全部 = FlankKmerCounter.Get_両方の向き(l_数えた表, l_k長, false);
                var l_始まり = p_片.A_左.Substring(p_片.A_左.Length - l_左の削り - l_k長, l_k長);
                var l_終わり = p_片.A_右.Substring(l_右の削り, l_k長);
                var l_道群 = Get_最小の道群(l_始まり, l_終わり, C_間の長さの上限 + l_k長 + l_左の削り + l_右の削り, l_全部, l_確か, l_k長);
                if (l_道群.Count == 0 || l_道群.Exists(x => x.Length != l_道群[0].Length))
                {
                    continue;
                }

                return Has輪(l_道群[0], l_全部, l_k長) ? null : Get_確かな塩基だけの埋め方(p_片, l_左の削り, l_右の削り, Get_そろう塩基だけの道(l_道群), l_k長, p_リード群);
            }

            return null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 道どうしで違う塩基を N にした配列
        /// </summary>
        /// <param name="p_道群">長さの同じ道 (1 本以上)</param>
        /// <returns>道と同じ長さの配列</returns>
        private static string Get_そろう塩基だけの道(List<string> p_道群)
        {
            var l_結果 = p_道群[0].ToCharArray();
            for (var l_位置 = 0; l_位置 < l_結果.Length; l_位置++)
            {
                if (p_道群.Exists(x => x[l_位置] != p_道群[0][l_位置]))
                {
                    l_結果[l_位置] = Consts.塩基コード.N;
                }
            }

            return new string(l_結果);
        }

        /// <summary>
        /// 渡った形にリードを置き、食い違うリードが少なければ、確かな塩基だけを書いた埋め方を返す
        /// </summary>
        /// <param name="p_片">N の列と両脇の片</param>
        /// <param name="p_左の削り">左の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_右の削り">右の片の端の k-mer を内へずらした長さ</param>
        /// <param name="p_道">始まりの k-mer から終わりの k-mer までの道</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_リード群">両脇に触れるリードとその相方</param>
        /// <returns>埋め方、食い違うリードが多ければ null</returns>
        private static 両脇の道の埋め方? Get_確かな塩基だけの埋め方(両脇の片 p_片, int p_左の削り, int p_右の削り, string p_道, int p_k長, IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群)
        {
            var l_形 = string.Concat(p_片.A_左.AsSpan(0, p_片.A_左.Length - p_左の削り - p_k長), p_道, p_片.A_右.AsSpan(p_右の削り + p_k長));
            var l_左の終わり = p_片.A_左.Length - p_左の削り;
            var l_右の始め = l_形.Length - (p_片.A_右.Length - p_右の削り);
            var l_支え = new 塩基の支え[l_形.Length];
            var (l_合う数, l_食い違う数) = Get_置いた結果(l_形, l_左の終わり, l_右の始め, p_リード群, l_支え);
            if (l_食い違う数 > C_食い違いの上限の比 * l_合う数)
            {
                return null;
            }

            var l_書く = l_形.ToCharArray();
            for (var l_位置 = l_左の終わり; l_位置 < l_右の始め; l_位置++)
            {
                if (!l_支え[l_位置].Is書ける(C_確かとみなす数))
                {
                    l_書く[l_位置] = Consts.塩基コード.N;
                }
            }

            var l_道の始め = l_左の終わり - p_k長;
            return new 両脇の道の埋め方(p_左の削り + p_k長, new string(l_書く, l_道の始め, p_道.Length), 0, string.Empty, p_右の削り + p_k長, true);
        }

        /// <summary>
        /// 渡った形にリードを置き、合うリードと食い違うリードを数え、間の塩基ごとの支えを足す<br/>
        /// 置く場所は、両脇の片の中で 1 か所だけの種で決める。どちらの向きでも種が見つからないリードと、間に掛からないリードは数えない
        /// </summary>
        /// <param name="p_形">渡った形 (決まらない塩基は N)</param>
        /// <param name="p_左の終わり">左の片の終わり</param>
        /// <param name="p_右の始め">右の片の始まり</param>
        /// <param name="p_リード群">両脇に触れるリードとその相方</param>
        /// <param name="p_支え">形の位置ごとの支え (足す先)</param>
        /// <returns>合うリードと食い違うリードの本数</returns>
        private static (int A_合う数, int A_食い違う数) Get_置いた結果(string p_形, int p_左の終わり, int p_右の始め, IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群, 塩基の支え[] p_支え)
        {
            var l_場所 = Get_種の場所(p_形, p_左の終わり, p_右の始め);
            var l_間の始め = Math.Min(p_左の終わり, p_右の始め);
            var l_間の終わり = Math.Max(Math.Max(p_左の終わり, p_右の始め), l_間の始め + C_間に入る長さの下限);
            var l_合う数 = 0;
            var l_食い違う数 = 0;
            foreach (var (l_元の配列, l_元の品質) in p_リード群)
            {
                if (Get_置き方(l_元の配列, l_元の品質, l_場所) is not var (l_配列, l_品質, l_始め))
                {
                    continue;
                }

                var l_終わり = Math.Min(l_始め + l_配列.Length, p_形.Length);
                var l_入る長さ = Math.Min(l_終わり, l_間の終わり) - Math.Max(l_始め, l_間の始め);
                if (l_入る長さ < 1)
                {
                    continue;
                }

                var l_違い = 0;
                for (var l_位置 = Math.Max(l_始め, 0); l_位置 < l_終わり; l_位置++)
                {
                    l_違い += p_形[l_位置] != Consts.塩基コード.N && l_配列[l_位置 - l_始め] != p_形[l_位置] && l_品質[l_位置 - l_始め] >= C_確かな品質 ? 1 : 0;
                }

                if (l_入る長さ >= C_間に入る長さの下限)
                {
                    l_合う数 += l_違い <= C_合うとみなす違いの上限 ? 1 : 0;
                    l_食い違う数 += l_違い >= C_食い違うとみなす違いの下限 ? 1 : 0;
                }

                for (var l_位置 = Math.Max(l_始め, l_間の始め); l_違い <= C_支えに数える違いの上限 && l_位置 < Math.Min(l_終わり, l_間の終わり); l_位置++)
                {
                    p_支え[l_位置] = p_支え[l_位置].Get_足した(l_配列[l_位置 - l_始め] == p_形[l_位置], l_品質[l_位置 - l_始め] >= C_確かな品質);
                }
            }

            return (l_合う数, l_食い違う数);
        }

        /// <summary>
        /// 両脇の片の中の種から、形での位置を引く表を作る
        /// </summary>
        /// <param name="p_形">渡った形</param>
        /// <param name="p_左の終わり">左の片の終わり</param>
        /// <param name="p_右の始め">右の片の始まり</param>
        /// <returns>種から位置を引く表、2 か所以上に出る種は負</returns>
        private static Dictionary<string, int> Get_種の場所(string p_形, int p_左の終わり, int p_右の始め)
        {
            Dictionary<string, int> l_場所 = [];
            for (var l_位置 = 0; l_位置 + C_種長 <= p_形.Length; l_位置++)
            {
                if (l_位置 + C_種長 <= p_左の終わり || l_位置 >= p_右の始め)
                {
                    var l_種 = p_形.Substring(l_位置, C_種長);
                    l_場所[l_種] = l_場所.ContainsKey(l_種) ? -1 : l_位置;
                }
            }

            return l_場所;
        }

        /// <summary>
        /// リードを形に置く向きと位置を求める
        /// </summary>
        /// <param name="p_配列">リードの配列</param>
        /// <param name="p_品質">リードの Phred 値</param>
        /// <param name="p_場所">種から形での位置を引く表</param>
        /// <returns>形の向きにそろえた配列と品質と、形での始まりの位置、置けなければ null</returns>
        private static (string A_配列, byte[] A_品質, int A_始め)? Get_置き方(string p_配列, byte[] p_品質, Dictionary<string, int> p_場所)
        {
            foreach (var l_Is逆 in new[] { false, true })
            {
                var l_配列 = l_Is逆 ? Util.V_逆相補_曖昧塩基あり(p_配列) : p_配列;
                for (var l_位置 = 0; l_位置 + C_種長 <= l_配列.Length; l_位置 += C_種の間隔)
                {
                    if (p_場所.TryGetValue(l_配列.Substring(l_位置, C_種長), out var l_場所) && l_場所 >= 0)
                    {
                        return (l_配列, l_Is逆 ? [.. p_品質.AsEnumerable().Reverse()] : p_品質, l_場所 - l_位置);
                    }
                }
            }

            return null;
        }

        /// <summary>
        /// 片の端の k-mer が確かなものになるまで内へずらした長さを求める
        /// </summary>
        /// <param name="p_片">片の配列</param>
        /// <param name="p_Is末尾">片の末尾の側か</param>
        /// <param name="p_確か">確かな k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>ずらした長さ、上限まで見つからなければ null</returns>
        private static int? Get_端の削り(string p_片, bool p_Is末尾, HashSet<ulong> p_確か, int p_k長)
        {
            for (var l_削り = 0; l_削り <= C_端から削る上限 && p_片.Length - l_削り >= p_k長; l_削り += C_端から削る幅)
            {
                var l_kmer = p_片.AsSpan(p_Is末尾 ? p_片.Length - l_削り - p_k長 : l_削り, p_k長);
                if (!l_kmer.ContainsAnyExcept(C_塩基) && p_確か.Contains(FlankReadPathFiller.Get_値(l_kmer)))
                {
                    return l_削り;
                }
            }

            return null;
        }

        /// <summary>
        /// 始まりから終わりまでの道のうち、確かでない k-mer を使う数が最小のものをすべて集める
        /// </summary>
        /// <param name="p_始まり">始まりの k-mer</param>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_足す上限">始まりの k-mer に足す塩基の数の上限</param>
        /// <param name="p_全部">使ってよい k-mer</param>
        /// <param name="p_確か">確かな k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>道の配列 (始まりと終わりの k-mer を含む)、道が無いか多すぎれば空</returns>
        private static List<string> Get_最小の道群(string p_始まり, string p_終わり, int p_足す上限, HashSet<ulong> p_全部, HashSet<ulong> p_確か, int p_k長)
        {
            if (p_始まり == p_終わり)
            {
                return [p_始まり];
            }

            var l_マスク = (1UL << (C_塩基のビット数 * p_k長)) - 1UL;
            var l_始まり = FlankReadPathFiller.Get_値(p_始まり);
            var l_終わり = FlankReadPathFiller.Get_値(p_終わり);
            var l_残り = Get_終わりまでの長さ(l_終わり, p_足す上限, p_全部, p_k長);
            if (!l_残り.ContainsKey(l_始まり))
            {
                return [];
            }

            var l_費用 = new Dictionary<ulong, int> { [l_始まり] = 0 };
            var l_前 = new Dictionary<ulong, List<ulong>> { [l_始まり] = [] };
            HashSet<ulong> l_決まった = [];
            var l_待ち = new PriorityQueue<ulong, (int A_費用, int A_長さ, ulong A_値)>();
            l_待ち.Enqueue(l_始まり, (0, 0, l_始まり));
            while (l_待ち.TryDequeue(out var l_今, out var l_順位))
            {
                if (!l_決まった.Add(l_今))
                {
                    continue;
                }

                if (l_今 == l_終わり || l_決まった.Count > C_調べるkmerの上限)
                {
                    break;
                }

                for (var l_塩基番号 = 0; l_塩基番号 < C_塩基.Length; l_塩基番号++)
                {
                    var l_次 = ((l_今 << C_塩基のビット数) & l_マスク) | (uint)l_塩基番号;
                    if (!l_残り.TryGetValue(l_次, out var l_残りの長さ) || l_決まった.Contains(l_次) || l_順位.A_長さ + 1 + l_残りの長さ > p_足す上限)
                    {
                        continue;
                    }

                    var l_次の費用 = l_順位.A_費用 + (p_確か.Contains(l_次) ? 0 : 1);
                    if (!l_費用.TryGetValue(l_次, out var l_今の費用) || l_次の費用 < l_今の費用)
                    {
                        l_費用[l_次] = l_次の費用;
                        l_前[l_次] = [l_今];
                        l_待ち.Enqueue(l_次, (l_次の費用, l_順位.A_長さ + 1, l_次));
                    }
                    else if (l_次の費用 == l_今の費用)
                    {
                        l_前[l_次].Add(l_今);
                    }
                }
            }

            return l_決まった.Contains(l_終わり) ? Get_並べた道群(p_始まり, l_始まり, l_終わり, l_前) : [];
        }

        /// <summary>
        /// 終わりから手前へ辿って、最小の道をすべて並べる
        /// </summary>
        /// <param name="p_始まり">始まりの k-mer の配列</param>
        /// <param name="p_始まりの値">始まりの k-mer</param>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_前">k-mer ごとの、最小の道での手前の k-mer</param>
        /// <returns>道の配列、多すぎれば空</returns>
        private static List<string> Get_並べた道群(string p_始まり, ulong p_始まりの値, ulong p_終わり, Dictionary<ulong, List<ulong>> p_前)
        {
            List<string> l_道群 = [];
            var l_積み = new Stack<(ulong A_値, string A_後ろ)>();
            l_積み.Push((p_終わり, string.Empty));
            while (l_積み.TryPop(out var l_今))
            {
                if (l_今.A_値 == p_始まりの値)
                {
                    l_道群.Add(p_始まり + l_今.A_後ろ);
                }
                else
                {
                    foreach (var l_手前 in p_前[l_今.A_値])
                    {
                        l_積み.Push((l_手前, C_塩基[(int)(l_今.A_値 & 3UL)] + l_今.A_後ろ));
                    }
                }

                if (l_道群.Count > C_道の数の上限 || l_積み.Count > C_途中の道の上限)
                {
                    return [];
                }
            }

            return l_道群;
        }

        /// <summary>
        /// 終わりの k-mer へ着ける k-mer ごとに、着くまでに足す塩基の最少の数を求める
        /// </summary>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_上限">足す塩基の数の上限</param>
        /// <param name="p_全部">使ってよい k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>k-mer から最少の数を引く表</returns>
        private static Dictionary<ulong, int> Get_終わりまでの長さ(ulong p_終わり, int p_上限, HashSet<ulong> p_全部, int p_k長)
        {
            var l_先頭のずれ = C_塩基のビット数 * (p_k長 - 1);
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
                    var l_前 = (l_今 >> C_塩基のビット数) | ((ulong)l_塩基番号 << l_先頭のずれ);
                    if (p_全部.Contains(l_前) && l_長さ.TryAdd(l_前, l_次の長さ))
                    {
                        l_待ち.Enqueue(l_前);
                    }
                }
            }

            return l_長さ;
        }

        /// <summary>
        /// 道の k-mer から、同じか手前の k-mer へ戻れるか (縦列反復の写しの数が決まらない形)
        /// </summary>
        /// <param name="p_道">始まりの k-mer から終わりの k-mer までの道</param>
        /// <param name="p_全部">使ってよい k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static bool Has輪(string p_道, HashSet<ulong> p_全部, int p_k長)
        {
            var l_値群 = Enumerable.Range(0, p_道.Length - p_k長 + 1).Select(x => FlankReadPathFiller.Get_値(p_道.AsSpan(x, p_k長))).ToArray();
            Dictionary<ulong, int> l_番号 = [];
            for (var l_道の番号 = 0; l_道の番号 < l_値群.Length; l_道の番号++)
            {
                if (!l_番号.TryAdd(l_値群[l_道の番号], l_道の番号))
                {
                    return true;
                }
            }

            for (var l_道の番号 = 0; l_道の番号 < l_値群.Length; l_道の番号++)
            {
                foreach (var l_横 in Get_続き(l_値群[l_道の番号], p_全部, p_k長))
                {
                    if ((l_道の番号 + 1 == l_値群.Length || l_横 != l_値群[l_道の番号 + 1]) && Is戻れる(l_横, l_道の番号, l_番号, p_全部, p_k長))
                    {
                        return true;
                    }
                }
            }

            return false;
        }

        /// <summary>
        /// 道から外れた k-mer から、道の指定した番号までの k-mer へ着けるか
        /// </summary>
        /// <param name="p_横">道から外れた k-mer (道の k-mer のこともある)</param>
        /// <param name="p_番号">道の番号</param>
        /// <param name="p_道の番号">道の k-mer から番号を引く表</param>
        /// <param name="p_全部">使ってよい k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static bool Is戻れる(ulong p_横, int p_番号, Dictionary<ulong, int> p_道の番号, HashSet<ulong> p_全部, int p_k長)
        {
            if (p_道の番号.TryGetValue(p_横, out var l_横の番号) && l_横の番号 <= p_番号)
            {
                return true;
            }

            HashSet<ulong> l_見た = [p_横];
            List<ulong> l_今の群 = [p_横];
            for (var l_歩 = 0; l_歩 < C_輪を探す歩数 && l_今の群.Count > 0 && l_見た.Count < C_輪を探すkmerの上限; l_歩++)
            {
                List<ulong> l_次の群 = [];
                foreach (var l_次 in l_今の群.SelectMany(x => Get_続き(x, p_全部, p_k長)))
                {
                    if (p_道の番号.TryGetValue(l_次, out var l_着いた番号))
                    {
                        if (l_着いた番号 <= p_番号)
                        {
                            return true;
                        }
                    }
                    else if (l_見た.Add(l_次))
                    {
                        l_次の群.Add(l_次);
                    }
                }

                l_今の群 = l_次の群;
            }

            return false;
        }

        /// <summary>
        /// k-mer のあとに 1 塩基進んだ k-mer のうち、使ってよいもの
        /// </summary>
        /// <param name="p_値">k-mer</param>
        /// <param name="p_全部">使ってよい k-mer</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns></returns>
        private static IEnumerable<ulong> Get_続き(ulong p_値, HashSet<ulong> p_全部, int p_k長)
        {
            var l_頭 = (p_値 << C_塩基のビット数) & ((1UL << (C_塩基のビット数 * p_k長)) - 1UL);
            return Enumerable.Range(0, C_塩基.Length).Select(x => l_頭 | (uint)x).Where(p_全部.Contains);
        }

        #endregion
    }
}
