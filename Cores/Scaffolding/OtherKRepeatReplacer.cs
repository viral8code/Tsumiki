using System.Runtime.InteropServices;
using System.Text;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 最終配列のうち、ほかの k の contig と錨の間の長さが食い違う所を、リードに続けて出てくるほうの形に差し替える。<br/>
    /// 最終配列の形もリードに続けて出てくる所は、ReadWindowSelector の窓で比べて、ほかの k の形が選ばれたら差し替える。<br/>
    /// 錨は、最終配列の中で両鎖を通して 1 回だけ出て、ほかの k の contig の中でも 1 回だけ出る C_錨長 の k-mer
    /// </summary>
    internal static class OtherKRepeatReplacer
    {
        #region 定数

        /// <summary>
        /// 錨の長さ<br/>
        /// 2 bit で 64 bit に収まり、逆相補と同じにならない奇数
        /// </summary>
        internal const int C_錨長 = 31;

        /// <summary>
        /// 差し替える区間の長さの上限<br/>
        /// 最終配列の側とほかの k の側のどちらも、両端の錨の始まりの間でこの長さまで
        /// </summary>
        private const int C_区間の長さの上限 = 2000;

        /// <summary>
        /// 差し替える区間の、最終配列とほかの k の長さの差の下限<br/>
        /// これより小さい食い違いは、ポリッシュに任せる
        /// </summary>
        private const int C_長さの差の下限 = 11;

        /// <summary>
        /// 隣り合う食い違いを 1 つの区間にまとめる、間の錨の並びの長さの上限<br/>
        /// 縦の反復の写しどうしの違いで、反復の中にも錨が残る所を 1 つにまとめる
        /// </summary>
        private const int C_まとめる間の上限 = 100;

        /// <summary>
        /// リードで確かめる窓の長さの、リード長に対する比の分子<br/>
        /// 窓はリード長 × C_確かめる窓の分子 / C_確かめる窓の分母
        /// </summary>
        private const int C_確かめる窓の分子 = 7;

        /// <summary>
        /// リードで確かめる窓の長さの、リード長に対する比の分母<br/>
        /// 窓はリード長 × C_確かめる窓の分子 / C_確かめる窓の分母
        /// </summary>
        private const int C_確かめる窓の分母 = 10;

        /// <summary>
        /// 差し替える形を確かめるときに要る、リードの出現数の下限<br/>
        /// PairBridgeFiller.Is写しがリードに続けて出る の窓の支持数と同じ
        /// </summary>
        private const int C_支持数の下限 = 2;

        /// <summary>
        /// 差し替えた所のログに出す、両脇の配列の長さの上限<br/>
        /// 評価のあとで、最終配列の中の場所を探すのに使う
        /// </summary>
        private const int C_ログの脇の長さ = 60;

        /// <summary>
        /// 錨の表で、2 回以上出る k-mer の印
        /// </summary>
        internal const long C_一意でない = -1L;

        /// <summary>
        /// 差し替えなかった所のログで、窓で比べなかったか、どの形も選ばなかったときの選んだ番号
        /// </summary>
        private const int C_窓で選ばなかった番号 = -1;

        /// <summary>
        /// 錨を 2 bit で詰めた値に残すマスク
        /// </summary>
        private const ulong C_錨のマスク = (1UL << (2 * C_錨長)) - 1UL;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群のうち、ほかの k の contig と錨の間の長さが食い違う区間を、リードに続けて出てくるほかの k の形に差し替える<br/>
        /// 最終配列の形がリードに続けて出てくる区間、ほかの k の形がただ 1 つに決まらない区間、ほかの k の形の両端の錨の間の長さをリードで確かめられない区間は、そのまま残す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ほかのkの配列群">ほかの k の contig と scaffold の配列 (大文字)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_統計">差し替えた結果の統計</param>
        /// <returns>差し替えた後の配列の ID と配列 (順と ID は入力のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_差し替えた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, IReadOnlyList<string> p_ほかのkの配列群, ReadMinimizerIndex p_リード索引, int p_リード長, out ほかのkで差し替えた統計 p_統計)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
            var l_錨表 = Get_一意な錨の表(p_配列群);
            var l_ほかの配列ごと = new List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)>[p_ほかのkの配列群.Count];
            _ = Parallel.For(0, p_ほかのkの配列群.Count, l_並列, i =>
            {
                List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> l_食い違い群 = [];
                V_集める_食い違い(p_ほかのkの配列群[i], l_錨表, p_配列群, l_食い違い群);
                l_ほかの配列ごと[i] = l_食い違い群;
            });
            var l_配列ごとの食い違い = new List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)>[p_配列群.Count];
            foreach (var l_食い違い in l_ほかの配列ごと.SelectMany(static x => x))
            {
                (l_配列ごとの食い違い[l_食い違い.A_配列番号] ??= []).Add(l_食い違い);
            }

            var l_窓長 = Math.Max(ReadMinimizerIndex.C_最短の問い合わせ長, p_リード長 * C_確かめる窓の分子 / C_確かめる窓の分母);
            var l_配列ごと = new (string A_配列, ほかのkで差し替えた統計 A_統計, List<(メッセージID A_ID, object?[] A_引数)> A_ログ)[p_配列群.Count];
            _ = Parallel.For(0, p_配列群.Count, l_並列, l_番号 =>
            {
                l_配列ごと[l_番号] = Get_配列1本を差し替えた結果(p_配列群[l_番号].A_ID, p_配列群[l_番号].A_配列, l_配列ごとの食い違い[l_番号] ?? [], p_リード索引, p_リード長, l_窓長);
            });
            p_統計 = new ほかのkで差し替えた統計(0, 0, 0, 0, 0, 0, 0);
            List<(string A_ID, string A_配列)> l_結果 = [];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var (l_配列, l_統計, l_ログ) = l_配列ごと[l_番号];
                foreach (var (l_ID, l_引数) in l_ログ)
                {
                    Logger.V_出力(l_ID, l_引数);
                }

                p_統計 = new ほかのkで差し替えた統計(p_統計.A_対象数 + l_統計.A_対象数, p_統計.A_差し替えた数 + l_統計.A_差し替えた数, p_統計.A_窓で選んだ数 + l_統計.A_窓で選んだ数, p_統計.A_片が短い数 + l_統計.A_片が短い数, p_統計.A_骨格がリードにある数 + l_統計.A_骨格がリードにある数, p_統計.A_決まらない数 + l_統計.A_決まらない数, p_統計.A_錨を確かめられない数 + l_統計.A_錨を確かめられない数);
                l_結果.Add((p_配列群[l_番号].A_ID, l_配列));
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 最終配列 1 本の食い違いの区間を前から順に、Get_差し替える形 で差し替える (区間ごとの判断は元の配列だけを見る)<br/>
        /// 出すログは、メッセージ ID と引数の並びとして溜めて返す (並列に処理した配列のログを、元の配列の順に出すため)
        /// </summary>
        /// <param name="p_ID">配列の ID</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_食い違い群">この配列の食い違い (ほかの k の配列の順に集めたもの)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_窓長">錨の間を確かめる窓の長さ</param>
        /// <returns>差し替えた後の配列、この配列の統計、溜めたログ</returns>
        private static (string A_配列, ほかのkで差し替えた統計 A_統計, List<(メッセージID A_ID, object?[] A_引数)> A_ログ) Get_配列1本を差し替えた結果(string p_ID, string p_配列, List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群, ReadMinimizerIndex p_リード索引, int p_リード長, int p_窓長)
        {
            int l_区間数 = 0, l_片が短い数 = 0, l_骨格がリードにある数 = 0, l_決まらない数 = 0, l_錨を確かめられない数 = 0, l_窓で選んだ数 = 0, l_差し替えた数 = 0;
            List<(メッセージID A_ID, object?[] A_引数)> l_ログ = [];
            var l_出力 = new StringBuilder(p_配列.Length);
            var l_位置 = 0;
            foreach (var (l_始め, l_終わり, l_形群) in Get_区間群(p_食い違い群))
            {
                l_区間数++;
                var l_差し替える形 = Get_差し替える形(p_配列, l_始め, l_終わり, l_形群, p_リード索引, p_リード長, p_窓長, out var l_理由, out var l_窓);
                if (l_差し替える形 is null)
                {
                    switch (l_理由)
                    {
                        case ほかのkで差し替えない理由.片が短い:
                            l_片が短い数++;
                            break;
                        case ほかのkで差し替えない理由.骨格がリードにある:
                            l_骨格がリードにある数++;
                            break;
                        case ほかのkで差し替えない理由.決まらない:
                            l_決まらない数++;
                            break;
                        default:
                            l_錨を確かめられない数++;
                            break;
                    }

                    l_ログ.Add((メッセージID.ほかのkで差し替えなかった所の内訳, [p_ID, l_始め, l_終わり - l_始め, l_理由, l_形群.Count, l_窓?.A_比べた数 ?? 0, l_窓?.A_条件を満たす数 ?? 0, l_窓?.A_選んだ番号 ?? C_窓で選ばなかった番号]));
                    continue;
                }

                if (l_窓 is { } l_記録)
                {
                    l_窓で選んだ数++;
                    l_ログ.Add((メッセージID.ほかのkの形を窓で選んだ, [p_ID, l_始め, l_終わり - l_始め, ReadWindowSelector.Get_窓長(p_リード長), l_記録.A_比べた数, l_記録.A_相手の窓の最少]));
                }

                l_差し替えた数++;
                l_ログ.Add((メッセージID.ほかのkで差し替えた所の内訳, [p_ID, l_始め, l_終わり - l_始め, l_差し替える形.Length, p_配列[Math.Max(0, l_始め - C_ログの脇の長さ)..l_始め], p_配列[l_終わり..Math.Min(p_配列.Length, l_終わり + C_ログの脇の長さ)]]));
                _ = l_出力.Append(p_配列.AsSpan(l_位置, l_始め - l_位置)).Append(l_差し替える形);
                l_位置 = l_終わり;
            }

            _ = l_出力.Append(p_配列.AsSpan(l_位置));
            return (l_出力.ToString(), new ほかのkで差し替えた統計(l_区間数, l_差し替えた数, l_窓で選んだ数, l_片が短い数, l_骨格がリードにある数, l_決まらない数, l_錨を確かめられない数), l_ログ);
        }

        /// <summary>
        /// 配列群の C_錨長 の k-mer の正準形ごとに、両鎖を通して 1 回だけ出るものの場所を表にする<br/>
        /// 場所は (配列番号 &lt;&lt; 32) | (位置 &lt;&lt; 1) | (順向きが正準形なら 1)。2 回以上出るものは C_一意でない
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>正準形から場所への表</returns>
        internal static UniqueAnchorTable Get_一意な錨の表(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            return new UniqueAnchorTable(p_配列群);
        }

        /// <summary>
        /// 配列の A・C・G・T だけからなる C_錨長 の k-mer ごとに、位置、正準形、順向きが正準形かを列挙する
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>k-mer の位置、正準形、順向きが正準形か</returns>
        internal static IEnumerable<(int A_位置, ulong A_正準, bool A_順向き)> Get_錨群(string p_配列)
        {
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

                l_順 = ((l_順 << 2) | (uint)l_値) & C_錨のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_錨長 - 1)));
                l_連続++;
                if (l_連続 >= C_錨長)
                {
                    yield return (l_配列の位置 - C_錨長 + 1, Math.Min(l_順, l_逆), l_順 < l_逆);
                }
            }
        }

        /// <summary>
        /// ほかの k の配列 1 本について、両方の向きで錨の並びを作り、最終配列と錨の間の長さが食い違う所を集める<br/>
        /// 錨は、最終配列で 1 回だけ出て、この配列の中でも 1 回だけ出る k-mer。並びは最終配列の配列ごとに分けて、別の配列に当たる錨を飛ばす
        /// </summary>
        /// <param name="p_ほかの配列">ほかの k の contig か scaffold の配列</param>
        /// <param name="p_錨表">最終配列の一意な錨の表</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_食い違い群">食い違いを足す先 (配列番号、最終配列での始めと終わり、差し替える配列)</param>
        internal static void V_集める_食い違い(string p_ほかの配列, UniqueAnchorTable p_錨表, IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群)
        {
            var (l_同じ向き, l_逆の向き) = Get_錨の連なり群(p_ほかの配列, p_錨表, p_配列群);
            V_除く_繰り返す錨(ref l_同じ向き, ref l_逆の向き);
            foreach (var l_並び in l_同じ向き.GroupBy(static x => x.A_配列番号))
            {
                V_集める_並びの食い違い([.. l_並び], (x, y) => p_ほかの配列.Substring(x, y), p_配列群, p_食い違い群);
            }

            foreach (var l_並び in l_逆の向き.GroupBy(static x => x.A_配列番号))
            {
                V_集める_並びの食い違い([.. l_並び], (x, y) => Util.V_逆相補_曖昧塩基あり(p_ほかの配列.Substring(p_ほかの配列.Length - x - y, y)), p_配列群, p_食い違い群);
            }
        }

        /// <summary>
        /// ほかの k の配列の錨を前から引き、最終配列で 1 回だけ出る錨が両方の配列で 1 塩基ずつ並んで続く所を、連なりとして集める<br/>
        /// 1 つ当たったあとは、両方の配列の文字が一致する間、表を引かずに印だけを見て進む (続く錨は同じ k-mer なので、引いた答えと同じ)
        /// </summary>
        /// <param name="p_ほかの配列">ほかの k の配列</param>
        /// <param name="p_錨表">最終配列の一意な錨の表</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <returns>同じ向きの連なりと、ほかの k の配列を逆相補にしたときの位置にそろえた逆の向きの連なり (どちらもほかの k の配列の上で前から)</returns>
        private static (List<錨の連なり> A_同じ向き, List<錨の連なり> A_逆の向き) Get_錨の連なり群(string p_ほかの配列, UniqueAnchorTable p_錨表, IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            List<錨の連なり> l_同じ向き = [];
            List<錨の連なり> l_逆の向き = [];
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            var l_引いた最後 = -1;
            for (var l_配列の位置 = 0; l_配列の位置 < p_ほかの配列.Length; l_配列の位置++)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(p_ほかの配列[l_配列の位置]);
                if (l_値 < 0)
                {
                    l_連続 = 0;
                    continue;
                }

                l_順 = ((l_順 << 2) | (uint)l_値) & C_錨のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_錨長 - 1)));
                l_連続++;
                var l_始め = l_配列の位置 - C_錨長 + 1;
                if (l_連続 < C_錨長 || l_始め <= l_引いた最後 || !p_錨表.TryGetValue(Math.Min(l_順, l_逆), out var l_場所) || l_場所 == C_一意でない)
                {
                    continue;
                }

                var l_配列番号 = (int)(l_場所 >> 32);
                var l_最終の位置 = (int)((l_場所 >> 1) & int.MaxValue);
                var l_Is同じ向き = l_順 < l_逆 == ((l_場所 & 1L) == 1L);
                var l_最終配列 = p_配列群[l_配列番号].A_配列;
                var l_続く長さ = l_Is同じ向き
                    ? p_ほかの配列.AsSpan(l_配列の位置 + 1).CommonPrefixLength(l_最終配列.AsSpan(l_最終の位置 + C_錨長))
                    : Get_逆向きに続く長さ(p_ほかの配列.AsSpan(l_配列の位置 + 1), l_最終配列.AsSpan(0, l_最終の位置));
                V_足す_連なり(l_Is同じ向き ? l_同じ向き : l_逆の向き, p_錨表, l_配列番号, l_最終の位置, l_続く長さ + 1, l_Is同じ向き, l_Is同じ向き ? l_始め : p_ほかの配列.Length - C_錨長 - l_始め);
                l_引いた最後 = l_始め + l_続く長さ;
                if (l_続く長さ >= C_錨長)
                {
                    l_配列の位置 = l_引いた最後;
                    l_連続 = 0;
                }
            }

            l_逆の向き.Reverse();
            return (l_同じ向き, l_逆の向き);
        }

        /// <summary>
        /// 前へ読む配列と、後ろから読んで相補にした配列が、頭から一致する長さ
        /// </summary>
        /// <param name="p_前へ">前へ読む配列</param>
        /// <param name="p_後ろから">末尾から前へ、相補にして読む配列</param>
        /// <returns>A・C・G・T だけで一致する長さ</returns>
        private static int Get_逆向きに続く長さ(ReadOnlySpan<char> p_前へ, ReadOnlySpan<char> p_後ろから)
        {
            var l_上限 = Math.Min(p_前へ.Length, p_後ろから.Length);
            var l_長さ = 0;
            while (l_長さ < l_上限 && ReadEndJoiner.Get_塩基値(p_前へ[l_長さ]) is var l_値 and >= 0 && ReadEndJoiner.Get_塩基値(p_後ろから[^(l_長さ + 1)]) == 3 - l_値)
            {
                l_長さ++;
            }

            return l_長さ;
        }

        /// <summary>
        /// 両方の配列で並んで続く錨を、最終配列で 1 回だけ出るものが続く所ごとに分けて足す
        /// </summary>
        /// <param name="p_連なり群">足す先</param>
        /// <param name="p_錨表">最終配列の一意な錨の表</param>
        /// <param name="p_配列番号">最終配列の番号</param>
        /// <param name="p_最終の位置">最初の錨の、最終配列での位置</param>
        /// <param name="p_錨の数">並んで続く錨の数</param>
        /// <param name="p_Is同じ向き">最終配列の上で後ろへ進むか (偽なら前へ進む)</param>
        /// <param name="p_向きの位置">最初の錨の、最終配列と同じ向きにしたほかの k の配列での位置</param>
        private static void V_足す_連なり(List<錨の連なり> p_連なり群, UniqueAnchorTable p_錨表, int p_配列番号, int p_最終の位置, int p_錨の数, bool p_Is同じ向き, int p_向きの位置)
        {
            var l_向き = p_Is同じ向き ? 1 : -1;
            var l_番号 = 0;
            while (l_番号 < p_錨の数)
            {
                if (!p_錨表.Is一意(p_配列番号, p_最終の位置 + (l_向き * l_番号)))
                {
                    l_番号++;
                    continue;
                }

                var l_次 = l_番号 + 1;
                while (l_次 < p_錨の数 && p_錨表.Is一意(p_配列番号, p_最終の位置 + (l_向き * l_次)))
                {
                    l_次++;
                }

                var l_前の端 = p_Is同じ向き ? l_番号 : l_次 - 1;
                p_連なり群.Add(new 錨の連なり(p_向きの位置 + (l_向き * l_前の端), p_配列番号, p_最終の位置 + (l_向き * l_前の端), l_次 - l_番号));
                l_番号 = l_次;
            }
        }

        /// <summary>
        /// ほかの k の配列の中で 2 回以上出る錨 (最終配列の同じ錨に当たるものが 2 つ以上ある所) を、どの連なりからも除く
        /// </summary>
        /// <param name="p_同じ向き">同じ向きの連なり (除いたあとに替える)</param>
        /// <param name="p_逆の向き">逆の向きの連なり (除いたあとに替える)</param>
        private static void V_除く_繰り返す錨(ref List<錨の連なり> p_同じ向き, ref List<錨の連なり> p_逆の向き)
        {
            List<(int A_配列番号, int A_始め, int A_終わり)> l_繰り返し群 = [];
            var (l_前の番号, l_届いた所) = (-1, 0);
            foreach (var l_連なり in p_同じ向き.Concat(p_逆の向き).OrderBy(static x => x.A_配列番号).ThenBy(static x => x.A_最終の位置))
            {
                var l_終わり = l_連なり.A_最終の位置 + l_連なり.A_数;
                if (l_連なり.A_配列番号 == l_前の番号 && l_連なり.A_最終の位置 < l_届いた所)
                {
                    l_繰り返し群.Add((l_連なり.A_配列番号, l_連なり.A_最終の位置, Math.Min(l_終わり, l_届いた所)));
                }

                l_届いた所 = l_連なり.A_配列番号 == l_前の番号 ? Math.Max(l_届いた所, l_終わり) : l_終わり;
                l_前の番号 = l_連なり.A_配列番号;
            }

            if (l_繰り返し群.Count == 0)
            {
                return;
            }

            var l_配列ごと = l_繰り返し群.ToLookup(static x => x.A_配列番号, static x => (x.A_始め, x.A_終わり));
            p_同じ向き = [.. p_同じ向き.SelectMany(x => Get_除いた連なり群(x, l_配列ごと[x.A_配列番号]))];
            p_逆の向き = [.. p_逆の向き.SelectMany(x => Get_除いた連なり群(x, l_配列ごと[x.A_配列番号]))];
        }

        /// <summary>
        /// 連なりから、繰り返す錨の範囲を除いた残り
        /// </summary>
        /// <param name="p_連なり">連なり</param>
        /// <param name="p_繰り返し群">同じ最終配列の、繰り返す錨の範囲 (始めの順、重なってよい)</param>
        /// <returns>残った連なり (前から)</returns>
        private static IEnumerable<錨の連なり> Get_除いた連なり群(錨の連なり p_連なり, IEnumerable<(int A_始め, int A_終わり)> p_繰り返し群)
        {
            var l_始め = p_連なり.A_最終の位置;
            var l_終わり = l_始め + p_連なり.A_数;
            foreach (var (l_除く始め, l_除く終わり) in p_繰り返し群)
            {
                if (l_除く終わり <= l_始め || l_除く始め >= l_終わり)
                {
                    continue;
                }

                if (l_除く始め > l_始め)
                {
                    yield return Get_一部(p_連なり, l_始め, l_除く始め);
                }

                l_始め = l_除く終わり;
            }

            if (l_始め < l_終わり)
            {
                yield return Get_一部(p_連なり, l_始め, l_終わり);
            }
        }

        /// <summary>
        /// 連なりのうち、最終配列の上の範囲に始まりが入る錨だけの連なり
        /// </summary>
        /// <param name="p_連なり">連なり</param>
        /// <param name="p_始め">最終配列の上の始め</param>
        /// <param name="p_終わり">最終配列の上の終わり (含まない)</param>
        /// <returns>範囲の中の連なり</returns>
        private static 錨の連なり Get_一部(錨の連なり p_連なり, int p_始め, int p_終わり)
        {
            return new 錨の連なり(p_連なり.A_位置 + p_始め - p_連なり.A_最終の位置, p_連なり.A_配列番号, p_始め, p_終わり - p_始め);
        }

        /// <summary>
        /// ほかの k の配列 (最終配列と同じ向き) の上で前から並べた錨で、隣り合う 2 つが最終配列の同じ配列に同じ順で並ぶのに、間の長さが違う所を集める (連なりの中の隣どうしは違わないので、連なりの境だけを見る)<br/>
        /// 食い違いどうしの間の錨の並びが C_まとめる間の上限 以下なら、1 つの区間にまとめる<br/>
        /// 区間の長さがどちらも C_区間の長さの上限 以下で、長さの差が C_長さの差の下限 以上、最終配列の側に N が無く、ほかの k の側が A・C・G・T だけのものを足す
        /// </summary>
        /// <param name="p_並び">錨の連なりの並び (最終配列の同じ配列のもの)</param>
        /// <param name="p_切り出し">最終配列と同じ向きにしたほかの k の配列から、位置と長さで切り出す関数</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_食い違い群">食い違いを足す先</param>
        private static void V_集める_並びの食い違い(List<錨の連なり> p_並び, Func<int, int, string> p_切り出し, IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群)
        {
            ((int A_q, int A_t) A_前, (int A_q, int A_t) A_後)? l_組 = null;
            for (var l_並びの番号 = 0; l_並びの番号 + 1 < p_並び.Count; l_並びの番号++)
            {
                var l_連なり = p_並び[l_並びの番号];
                var l_前 = (A_q: l_連なり.A_位置 + l_連なり.A_数 - 1, A_t: l_連なり.A_最終の位置 + l_連なり.A_数 - 1);
                var l_後 = (A_q: p_並び[l_並びの番号 + 1].A_位置, A_t: p_並び[l_並びの番号 + 1].A_最終の位置);
                if (l_後.A_t <= l_前.A_t || l_後.A_q - l_前.A_q > C_区間の長さの上限 || l_後.A_t - l_前.A_t > C_区間の長さの上限)
                {
                    V_足す_食い違い(l_組, l_連なり.A_配列番号, p_切り出し, p_配列群, p_食い違い群);
                    l_組 = null;
                    continue;
                }

                if (l_後.A_q - l_前.A_q == l_後.A_t - l_前.A_t)
                {
                    continue;
                }

                if (l_組 is { } l_今の組 && l_前.A_q - l_今の組.A_後.A_q <= C_まとめる間の上限)
                {
                    l_組 = (l_今の組.A_前, l_後);
                    continue;
                }

                V_足す_食い違い(l_組, l_連なり.A_配列番号, p_切り出し, p_配列群, p_食い違い群);
                l_組 = (l_前, l_後);
            }

            V_足す_食い違い(l_組, p_並び[0].A_配列番号, p_切り出し, p_配列群, p_食い違い群);
        }

        /// <summary>
        /// 始めの錨から終わりの錨までを 1 つの食い違いの区間にして、条件を満たせば足す<br/>
        /// 区間は、始めの錨の始まりから終わりの錨の始まりまで (終わりの錨は含まない)
        /// </summary>
        /// <param name="p_組">区間の始めと終わりの錨 (ほかの k の配列での位置と最終配列での位置)、無ければ何もしない</param>
        /// <param name="p_配列番号">最終配列の番号</param>
        /// <param name="p_切り出し">最終配列と同じ向きにしたほかの k の配列から、位置と長さで切り出す関数</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_食い違い群">食い違いを足す先</param>
        private static void V_足す_食い違い(((int A_q, int A_t) A_前, (int A_q, int A_t) A_後)? p_組, int p_配列番号, Func<int, int, string> p_切り出し, IReadOnlyList<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群)
        {
            if (p_組 is not { } l_組)
            {
                return;
            }

            var (l_前, l_後) = l_組;
            var (l_q長, l_t長) = (l_後.A_q - l_前.A_q, l_後.A_t - l_前.A_t);
            if (l_q長 > C_区間の長さの上限 || l_t長 > C_区間の長さの上限 || Math.Abs(l_q長 - l_t長) < C_長さの差の下限)
            {
                return;
            }

            var l_差し替える配列 = p_切り出し(l_前.A_q, l_q長);
            if (p_配列群[p_配列番号].A_配列.AsSpan(l_前.A_t, l_t長).IndexOfAnyExcept(Consts.塩基文字) >= 0 || l_差し替える配列.AsSpan().IndexOfAnyExcept(Consts.塩基文字) >= 0)
            {
                return;
            }

            p_食い違い群.Add((p_配列番号, l_前.A_t, l_後.A_t, l_差し替える配列));
        }

        /// <summary>
        /// 1 本の最終配列の食い違いを、最終配列の上で重なるものどうし 1 つの区間にまとめる<br/>
        /// 区間ごとに、区間全体をほかの k の形にした配列 (区間の中の食い違いの外は最終配列のまま) を重ねずに集める
        /// </summary>
        /// <param name="p_食い違い群">1 本の最終配列の食い違い</param>
        /// <returns>区間の始め、終わり、ほかの k の形の群 (始めの順)</returns>
        internal static List<(int A_始め, int A_終わり, List<(int A_始め, int A_終わり, string A_差し替える配列)> A_形群)> Get_区間群(IEnumerable<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群)
        {
            List<(int A_始め, int A_終わり, List<(int A_始め, int A_終わり, string A_差し替える配列)> A_形群)> l_区間群 = [];
            foreach (var (l_A_配列番号, l_A_始め, l_A_終わり, l_A_差し替える配列) in p_食い違い群.OrderBy(static x => x.A_始め).ThenBy(static x => x.A_終わり))
            {
                if (l_区間群.Count > 0 && l_A_始め < l_区間群[^1].A_終わり)
                {
                    var (l_始め, l_終わり, l_形群) = l_区間群[^1];
                    l_形群.Add((l_A_始め, l_A_終わり, l_A_差し替える配列));
                    l_区間群[^1] = (l_始め, Math.Max(l_終わり, l_A_終わり), l_形群);
                }
                else
                {
                    l_区間群.Add((l_A_始め, l_A_終わり, [(l_A_始め, l_A_終わり, l_A_差し替える配列)]));
                }
            }

            return l_区間群;
        }

        /// <summary>
        /// 1 つの区間を差し替える形を求める。両脇の片 (隣の N の列か配列の端まで) がどちらも窓長 - 1 以上あり、最終配列の形が PairBridgeFiller.Is写しがリードに続けて出る を満たさず、<br/>
        /// ほかの k の形 (区間全体) のうち満たすものがただ 1 つで、Is錨の間がリードで確かめられる なら、それを返す。<br/>
        /// 最終配列の形が満たすときは、Get_窓で選んだほかのkの形 でほかの k の形が選ばれたら、それを返す
        /// </summary>
        /// <param name="p_配列">最終配列</param>
        /// <param name="p_始め">区間の始め</param>
        /// <param name="p_終わり">区間の終わり (含まない)</param>
        /// <param name="p_形群">区間の中の食い違い (始め、終わり、差し替える配列)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_窓長">リードで確かめる窓の長さ</param>
        /// <param name="p_理由">差し替えないときの理由 (差し替えるときは既定値)</param>
        /// <param name="p_窓">窓で比べたときの、比べた形の数、条件を満たす形の数、選んだ番号 (0 は最終配列の形、無ければ C_窓で選ばなかった番号)、ほかの形にだけある窓の数の最少 (窓で比べなければ null)</param>
        /// <returns>区間を差し替える配列、差し替えなければ null</returns>
        private static string? Get_差し替える形(string p_配列, int p_始め, int p_終わり, List<(int A_始め, int A_終わり, string A_差し替える配列)> p_形群, ReadMinimizerIndex p_リード索引, int p_リード長, int p_窓長, out ほかのkで差し替えない理由 p_理由, out (int A_比べた数, int A_条件を満たす数, int A_選んだ番号, int A_相手の窓の最少)? p_窓)
        {
            p_理由 = default;
            p_窓 = null;
            var l_片の長さ = p_窓長 - 1;
            var l_左の片の始め = p_配列.LastIndexOf(Consts.塩基コード.N, Math.Max(0, p_始め - 1)) + 1;
            var l_右の片の終わり = p_配列.IndexOf(Consts.塩基コード.N, p_終わり);
            l_右の片の終わり = l_右の片の終わり < 0 ? p_配列.Length : l_右の片の終わり;
            if (p_始め - l_左の片の始め < l_片の長さ || l_右の片の終わり - p_終わり < l_片の長さ)
            {
                p_理由 = ほかのkで差し替えない理由.片が短い;
                return null;
            }

            var l_左 = p_配列.Substring(p_始め - l_片の長さ, l_片の長さ);
            var l_右 = p_配列.Substring(p_終わり, l_片の長さ);
            var l_形群 = p_形群.Select(x => (A_食い違い: x, A_形: string.Concat(p_配列.AsSpan(p_始め, x.A_始め - p_始め), x.A_差し替える配列, p_配列.AsSpan(x.A_終わり, p_終わり - x.A_終わり)))).DistinctBy(static x => x.A_形, StringComparer.Ordinal).ToList();
            if (PairBridgeFiller.Is写しがリードに続けて出る(p_リード索引, l_左, p_配列[p_始め..p_終わり], l_右, p_窓長))
            {
                var l_窓で選んだ形 = Get_窓で選んだほかのkの形(p_配列, p_始め, p_終わり, l_左の片の始め, l_右の片の終わり, [.. l_形群.Select(static x => x.A_形)], p_リード索引, p_リード長, out var l_比べた数, out var l_条件を満たす数, out var l_選んだ番号, out var l_最少);
                p_窓 = (l_比べた数, l_条件を満たす数, l_選んだ番号, l_最少);
                if (l_窓で選んだ形 is null)
                {
                    p_理由 = ほかのkで差し替えない理由.骨格がリードにある;
                    return null;
                }

                return l_窓で選んだ形;
            }

            var l_通った = l_形群.Where(x => PairBridgeFiller.Is写しがリードに続けて出る(p_リード索引, l_左, x.A_形, l_右, p_窓長)).Take(2).ToList();
            if (l_通った.Count != 1)
            {
                p_理由 = ほかのkで差し替えない理由.決まらない;
                return null;
            }

            var (l_食い違い, l_形) = l_通った[0];
            if (!Is錨の間がリードで確かめられる(l_左 + l_形 + l_右, l_左.Length + l_食い違い.A_始め - p_始め, Math.Min(l_食い違い.A_終わり - l_食い違い.A_始め, l_食い違い.A_差し替える配列.Length) + C_錨長, p_リード索引, p_リード長, p_窓長))
            {
                p_理由 = ほかのkで差し替えない理由.錨を確かめられない;
                return null;
            }

            return l_形;
        }

        /// <summary>
        /// 最終配列の形がリードに続けて出てくる区間で、最終配列の形とほかの k の形 (最終配列の形と同じものを除く) を ReadWindowSelector.Get_選んだ番号 で比べ、<br/>
        /// ほかの k の形が選ばれたらそれを返す。形は、区間の左の片の末尾 リード長 bp + 区間 + 右の片の先頭 リード長 bp (片は隣の N の列か配列の端まで)。<br/>
        /// 広い形は、片を ReadWindowSelector.C_広い形の脇の長さ まで付けた形
        /// </summary>
        /// <param name="p_配列">最終配列</param>
        /// <param name="p_始め">区間の始め</param>
        /// <param name="p_終わり">区間の終わり (含まない)</param>
        /// <param name="p_左の片の始め">左の片の始め (隣の N の列のあとか配列の先頭)</param>
        /// <param name="p_右の片の終わり">右の片の終わり (隣の N の列の始めか配列の末尾)</param>
        /// <param name="p_ほかのkの形群">区間全体をほかの k の形にした配列</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_比べた数">比べた形の数 (最終配列の形を含む)</param>
        /// <param name="p_条件を満たす数">ReadWindowSelector の条件を満たした形の数 (比べなければ 0)</param>
        /// <param name="p_選んだ番号">選んだ形の番号 (0 は最終配列の形、選ばなければ C_窓で選ばなかった番号)</param>
        /// <param name="p_相手の窓の最少">選んだ形に対して、ほかの形にだけある窓の数の最少 (選ばなければ 0)</param>
        /// <returns>選んだほかの k の形、選ばなければ null</returns>
        private static string? Get_窓で選んだほかのkの形(string p_配列, int p_始め, int p_終わり, int p_左の片の始め, int p_右の片の終わり, IReadOnlyList<string> p_ほかのkの形群, ReadMinimizerIndex p_リード索引, int p_リード長, out int p_比べた数, out int p_条件を満たす数, out int p_選んだ番号, out int p_相手の窓の最少)
        {
            var l_最終配列の形 = p_配列[p_始め..p_終わり];
            List<string> l_候補群 = [l_最終配列の形, .. p_ほかのkの形群.Where(x => !x.Equals(l_最終配列の形, StringComparison.Ordinal))];
            p_比べた数 = l_候補群.Count;
            p_条件を満たす数 = 0;
            p_選んだ番号 = C_窓で選ばなかった番号;
            p_相手の窓の最少 = 0;
            if (l_候補群.Count < 2)
            {
                return null;
            }

            var l_左の脇 = p_配列[Math.Max(p_左の片の始め, p_始め - p_リード長)..p_始め];
            var l_右の脇 = p_配列[p_終わり..Math.Min(p_右の片の終わり, p_終わり + p_リード長)];
            var l_左の広い脇 = p_配列[Math.Max(p_左の片の始め, p_始め - ReadWindowSelector.C_広い形の脇の長さ)..p_始め];
            var l_右の広い脇 = p_配列[p_終わり..Math.Min(p_右の片の終わり, p_終わり + ReadWindowSelector.C_広い形の脇の長さ)];
            string[] l_形群 = [.. l_候補群.Select(x => l_左の脇 + x + l_右の脇)];
            string[] l_広い形群 = [.. l_候補群.Select(x => l_左の広い脇 + x + l_右の広い脇)];
            var l_番号 = ReadWindowSelector.Get_選んだ番号(l_形群, l_広い形群, ReadWindowSelector.Get_窓長(p_リード長), p_リード索引, out p_条件を満たす数, out p_相手の窓の最少);
            p_選んだ番号 = l_番号 ?? C_窓で選ばなかった番号;
            return l_番号 is > 0 and { } l_選んだ ? l_候補群[l_選んだ] : null;
        }

        /// <summary>
        /// ほかの k の形で、食い違いの左の錨から、最終配列とほかの k の区間の短いほうに C_錨長 を足した長さ (確かめる長さ) の配列が、リードに C_支持数の下限 か所以上あるか<br/>
        /// この配列は、短いほうの形なら両端の錨を、長いほうの形なら左の錨と、短いほうの形で右の錨があるはずの所を含むので、間の長さを取り違えた形はリードに無い<br/>
        /// 確かめる長さが窓長以下なら、窓の確かめで済んでいるので真。リード長より長ければ確かめられないので偽
        /// </summary>
        /// <param name="p_繋いだ配列">左の片、ほかの k の形 (区間全体)、右の片を繋いだ配列</param>
        /// <param name="p_錨の位置">繋いだ配列での、食い違いの左の錨の始まり</param>
        /// <param name="p_確かめる長さ">確かめる配列の長さ</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_窓長">リードで確かめる窓の長さ</param>
        /// <returns>確かめられれば真</returns>
        internal static bool Is錨の間がリードで確かめられる(string p_繋いだ配列, int p_錨の位置, int p_確かめる長さ, ReadMinimizerIndex p_リード索引, int p_リード長, int p_窓長)
        {
            return p_確かめる長さ <= p_窓長
                || (p_確かめる長さ <= p_リード長 && p_リード索引.Get_出現数(p_繋いだ配列.AsSpan(p_錨の位置, p_確かめる長さ), C_支持数の下限) >= C_支持数の下限);
        }

        #endregion
    }
}
