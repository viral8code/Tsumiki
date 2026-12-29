using System.Text;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 最終配列の縦の反復のうち写しが足りない所に、最初の単位の写しを 1〜2 個足す。<br/>
    /// 足した形にしか無い窓 (最終配列のほかの所に無いもの) がリードにあれば、その窓をすべて含むいちばん少ない足し方を選ぶ。<br/>
    /// 候補は、写しが 2 つ以上あり、窓の位相がそろわず、単純な配列でなく、両脇の片が窓より長い反復だけ
    /// </summary>
    internal static class TandemCopyAdder
    {
        #region 定数

        /// <summary>
        /// 探す周期の最小 (bp)<br/>
        /// OtherKRepeatReplacer の長さの差の下限と同じ
        /// </summary>
        internal const int C_周期の最小 = 11;

        /// <summary>
        /// 探す周期の最大 (bp)
        /// </summary>
        internal const int C_周期の最大 = 1000;

        /// <summary>
        /// 反復とみなす、周期だけ離れた塩基どうしの一致が続く長さの下限
        /// </summary>
        internal const int C_続きの下限 = 12;

        /// <summary>
        /// 候補にする反復の写しの数の下限
        /// </summary>
        private const int C_写しの数の下限 = 2;

        /// <summary>
        /// 足す写しの数の上限
        /// </summary>
        private const int C_足す写しの上限 = 2;

        /// <summary>
        /// 単純な配列とみなす周期の上限 (bp)
        /// </summary>
        private const int C_単純な周期の上限 = 10;

        /// <summary>
        /// 単純な配列とみなす、短い周期での一致の割合の下限 (百分率)
        /// </summary>
        private const int C_単純な一致の百分率 = 90;

        /// <summary>
        /// 百分率の分母
        /// </summary>
        private const int C_百分率の分母 = 100;

        /// <summary>
        /// 決め手の窓に要る、リードの出現数の下限
        /// </summary>
        private const int C_支持数の下限 = 2;

        /// <summary>
        /// ログに出すリードの出現数を数える上限
        /// </summary>
        private const int C_ログの数の上限 = 10000;

        /// <summary>
        /// 写しを足した所のログに出す、両脇の配列の長さ
        /// </summary>
        private const int C_ログの脇の長さ = 60;

        /// <summary>
        /// 周期の約数の周期の反復と重なるかを調べるとき、反復の始めより手前から探す長さ
        /// </summary>
        private const int C_重なりを探す手前 = 20000;

        /// <summary>
        /// 両鎖の配列を繋ぐときの区切り
        /// </summary>
        private const char C_区切り = '|';

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の縦の反復のうち、足した形にしか無い窓がリードにある所に写しを足す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列 (大文字)</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_統計">写しを足した結果の統計</param>
        /// <returns>写しを足した後の配列の ID と配列 (順と ID は入力のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_写しを足した配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, ReadMinimizerIndex p_リード索引, int p_リード長, out 縦の反復に写しを足した統計 p_統計)
        {
            var l_窓長 = ReadWindowSelector.Get_窓長(p_リード長);
            var l_全体 = string.Join(C_区切り, p_配列群.Select(static x => x.A_配列).Concat(p_配列群.Select(static x => Util.V_逆相補_曖昧塩基あり(x.A_配列))));
            Dictionary<string, int> l_数の表 = new(StringComparer.Ordinal);
            int l_反復の数 = 0, l_写しが少ない数 = 0, l_位相がそろう数 = 0, l_単純な配列の数 = 0, l_片が短い数 = 0, l_候補の数 = 0, l_足した数 = 0, l_足した長さ = 0, l_決まらない数 = 0, l_近すぎる数 = 0;
            List<(string A_ID, string A_配列)> l_結果 = [];
            foreach (var (l_ID, l_配列) in p_配列群)
            {
                var l_反復群 = Get_反復群(l_配列);
                var l_塩基でない位置 = Get_塩基でない位置群(l_配列);
                l_反復の数 += l_反復群.Count;
                var l_出力 = new StringBuilder(l_配列.Length);
                var l_位置 = 0;
                var l_前の終わり = int.MinValue;
                foreach (var (l_始め, l_終わり, l_周期) in l_反復群)
                {
                    var l_長さ = l_終わり - l_始め;
                    var (l_左の片の始め, l_右の片の終わり) = Get_片の範囲(l_塩基でない位置, l_配列.Length, l_始め, l_終わり);
                    if (l_長さ < C_写しの数の下限 * l_周期)
                    {
                        l_写しが少ない数++;
                        continue;
                    }

                    if (l_長さ >= l_窓長 + l_周期 - 1)
                    {
                        l_位相がそろう数++;
                        continue;
                    }

                    if (Is単純な配列(l_配列, l_始め, l_長さ))
                    {
                        l_単純な配列の数++;
                        continue;
                    }

                    if (l_始め - l_左の片の始め < l_窓長 - 1 || l_右の片の終わり - l_終わり < l_窓長 - 1)
                    {
                        l_片が短い数++;
                        continue;
                    }

                    l_候補の数++;
                    var l_足す数 = Get_足す写しの数(l_配列, l_始め, l_終わり, l_周期, l_左の片の始め, l_右の片の終わり, p_リード長, l_窓長, p_リード索引, l_全体, l_数の表, out var l_決め手の窓群);
                    if (l_足す数 is null)
                    {
                        l_決まらない数++;
                        continue;
                    }

                    if (l_足す数 == 0)
                    {
                        continue;
                    }

                    if (l_始め - p_リード長 < l_前の終わり)
                    {
                        l_近すぎる数++;
                        continue;
                    }

                    l_前の終わり = l_終わり + p_リード長;
                    var l_足す配列 = string.Concat(Enumerable.Repeat(l_配列.Substring(l_始め, l_周期), l_足す数.Value));
                    var l_数群 = l_決め手の窓群.Select(x => p_リード索引.Get_出現数(x, C_ログの数の上限)).ToList();
                    l_足した数++;
                    l_足した長さ += l_足す配列.Length;
                    Logger.V_出力(メッセージID.縦の反復に写しを足した所の内訳, l_ID, l_始め, l_周期, l_長さ, l_足す数.Value, l_決め手の窓群.Count, l_数群.Min(), l_数群.Max(), l_配列[Math.Max(0, l_始め - C_ログの脇の長さ)..l_始め], l_配列[l_終わり..Math.Min(l_配列.Length, l_終わり + C_ログの脇の長さ)]);
                    _ = l_出力.Append(l_配列.AsSpan(l_位置, l_始め - l_位置)).Append(l_足す配列);
                    l_位置 = l_始め;
                }

                _ = l_出力.Append(l_配列.AsSpan(l_位置));
                l_結果.Add((l_ID, l_出力.ToString()));
            }

            p_統計 = new 縦の反復に写しを足した統計(l_反復の数, l_写しが少ない数, l_位相がそろう数, l_単純な配列の数, l_片が短い数, l_候補の数, l_足した数, l_足した長さ, l_決まらない数, l_近すぎる数);
            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の縦の反復を、周期 C_周期の最小〜C_周期の最大 で探す。s[i] = s[i+周期] が C_続きの下限 以上続く所で、長さは続く長さ + 周期<br/>
        /// 周期の約数の周期の反復と半分以上重なるものは除く。A・C・G・T でない文字の所では続きを切る
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>反復の始め、終わり (含まない)、周期 (始め、周期の順)</returns>
        internal static List<(int A_始め, int A_終わり, int A_周期)> Get_反復群(string p_配列)
        {
            var l_周期の上限 = Math.Min(C_周期の最大, p_配列.Length - 1);
            if (l_周期の上限 < C_周期の最小)
            {
                return [];
            }

            var l_周期ごと = new List<(int A_始め, int A_終わり)>[l_周期の上限 + 1];
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            _ = Parallel.For(C_周期の最小, l_周期の上限 + 1, l_並列設定, x => l_周期ごと[x] = Get_続き群(p_配列, x));
            var l_採った = new List<(int A_始め, int A_終わり)>[l_周期の上限 + 1];
            List<(int A_始め, int A_終わり, int A_周期)> l_反復群 = [];
            for (var l_周期 = C_周期の最小; l_周期 <= l_周期の上限; l_周期++)
            {
                l_採った[l_周期] = [];
                foreach (var (l_始め, l_終わり) in l_周期ごと[l_周期])
                {
                    if (Is約数の周期と重なる(l_始め, l_終わり, l_周期, l_採った))
                    {
                        continue;
                    }

                    l_採った[l_周期].Add((l_始め, l_終わり));
                    l_反復群.Add((l_始め, l_終わり, l_周期));
                }
            }

            return [.. l_反復群.OrderBy(static x => x.A_始め).ThenBy(static x => x.A_周期)];
        }

        /// <summary>
        /// 1 つの周期で、s[i] = s[i+周期] (A・C・G・T どうし) が C_続きの下限 以上続く所を集める<br/>
        /// 続きの始めから C_続きの下限 だけ先を後ろから比べ、違う所があればその次まで飛ばす
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_周期">周期</param>
        /// <returns>反復の始めと終わり (含まない。続きの終わり + 周期)、始めの順</returns>
        private static List<(int A_始め, int A_終わり)> Get_続き群(string p_配列, int p_周期)
        {
            List<(int A_始め, int A_終わり)> l_続き群 = [];
            var l_比べる終わり = p_配列.Length - p_周期;
            var l_始め = 0;
            while (l_始め + C_続きの下限 <= l_比べる終わり)
            {
                var l_違う所 = l_始め + C_続きの下限 - 1;
                while (l_違う所 >= l_始め && Is続く(p_配列, l_違う所, p_周期))
                {
                    l_違う所--;
                }

                if (l_違う所 >= l_始め)
                {
                    l_始め = l_違う所 + 1;
                    continue;
                }

                var l_終わり = l_始め + C_続きの下限;
                while (l_終わり < l_比べる終わり && Is続く(p_配列, l_終わり, p_周期))
                {
                    l_終わり++;
                }

                l_続き群.Add((l_始め, l_終わり + p_周期));
                l_始め = l_終わり + 1;
            }

            return l_続き群;
        }

        /// <summary>
        /// 位置の塩基が A・C・G・T で、周期だけ後ろの文字と同じか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">位置</param>
        /// <param name="p_周期">周期</param>
        /// <returns>同じなら真</returns>
        private static bool Is続く(string p_配列, int p_位置, int p_周期)
        {
            return p_配列[p_位置] == p_配列[p_位置 + p_周期] && Is塩基(p_配列[p_位置]);
        }

        /// <summary>
        /// 反復が、先に採った周期の約数の周期の反復と、反復の長さの半分以上重なるか
        /// </summary>
        /// <param name="p_始め">反復の始め</param>
        /// <param name="p_終わり">反復の終わり (含まない)</param>
        /// <param name="p_周期">反復の周期</param>
        /// <param name="p_採った">周期ごとの、採った反復 (始めの順)</param>
        /// <returns>重なれば真</returns>
        private static bool Is約数の周期と重なる(int p_始め, int p_終わり, int p_周期, List<(int A_始め, int A_終わり)>[] p_採った)
        {
            for (var l_約数 = C_周期の最小; l_約数 <= p_周期 / 2; l_約数++)
            {
                if (p_周期 % l_約数 != 0)
                {
                    continue;
                }

                var l_一覧 = p_採った[l_約数];
                for (var l_一覧の番号 = Get_始めの下限の番号(l_一覧, p_始め - C_重なりを探す手前); l_一覧の番号 < l_一覧.Count && l_一覧[l_一覧の番号].A_始め < p_終わり; l_一覧の番号++)
                {
                    var (l_相手の始め, l_相手の終わり) = l_一覧[l_一覧の番号];
                    if (p_始め < l_相手の終わり && Math.Min(p_終わり, l_相手の終わり) - Math.Max(p_始め, l_相手の始め) >= (p_終わり - p_始め) / 2)
                    {
                        return true;
                    }
                }
            }

            return false;
        }

        /// <summary>
        /// 始めの順に並んだ反復の一覧で、始めが下限以上の最初の番号を二分探索で求める
        /// </summary>
        /// <param name="p_一覧">反復の一覧 (始めの順)</param>
        /// <param name="p_下限">始めの下限</param>
        /// <returns>番号 (無ければ一覧の長さ)</returns>
        private static int Get_始めの下限の番号(List<(int A_始め, int A_終わり)> p_一覧, int p_下限)
        {
            int l_左 = 0, l_右 = p_一覧.Count;
            while (l_左 < l_右)
            {
                var l_中 = (l_左 + l_右) / 2;
                (l_左, l_右) = p_一覧[l_中].A_始め < p_下限 ? (l_中 + 1, l_右) : (l_左, l_中);
            }

            return l_左;
        }

        /// <summary>
        /// 反復の中で、周期 1〜C_単純な周期の上限 のどれかで s[i] = s[i+周期] となる割合が C_単純な一致の百分率 以上か
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_始め">反復の始め</param>
        /// <param name="p_長さ">反復の長さ</param>
        /// <returns>単純な配列なら真</returns>
        private static bool Is単純な配列(string p_配列, int p_始め, int p_長さ)
        {
            for (var l_短い周期 = 1; l_短い周期 <= C_単純な周期の上限 && l_短い周期 < p_長さ; l_短い周期++)
            {
                var l_一致 = 0;
                for (var l_位置 = p_始め; l_位置 + l_短い周期 < p_始め + p_長さ; l_位置++)
                {
                    l_一致 += p_配列[l_位置] == p_配列[l_位置 + l_短い周期] ? 1 : 0;
                }

                if (l_一致 * C_百分率の分母 >= C_単純な一致の百分率 * (p_長さ - l_短い周期))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 配列の A・C・G・T でない文字の位置を集める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>位置 (昇順)</returns>
        private static List<int> Get_塩基でない位置群(string p_配列)
        {
            List<int> l_位置群 = [];
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                if (!Is塩基(p_配列[l_配列の位置]))
                {
                    l_位置群.Add(l_配列の位置);
                }
            }

            return l_位置群;
        }

        /// <summary>
        /// 反復の左の片の始め (手前の A・C・G・T でない文字の次か配列の先頭) と、右の片の終わり (次の A・C・G・T でない文字か配列の末尾) を求める
        /// </summary>
        /// <param name="p_塩基でない位置">配列の A・C・G・T でない文字の位置 (昇順)</param>
        /// <param name="p_配列長">配列の長さ</param>
        /// <param name="p_始め">反復の始め</param>
        /// <param name="p_終わり">反復の終わり (含まない)</param>
        /// <returns>左の片の始めと、右の片の終わり (含まない)</returns>
        private static (int A_左の片の始め, int A_右の片の終わり) Get_片の範囲(List<int> p_塩基でない位置, int p_配列長, int p_始め, int p_終わり)
        {
            var l_次 = p_塩基でない位置.BinarySearch(p_始め);
            l_次 = l_次 < 0 ? ~l_次 : l_次;
            var l_右 = p_塩基でない位置.BinarySearch(p_終わり);
            l_右 = l_右 < 0 ? ~l_右 : l_右;
            return (l_次 > 0 ? p_塩基でない位置[l_次 - 1] + 1 : 0, l_右 < p_塩基でない位置.Count ? p_塩基でない位置[l_右] : p_配列長);
        }

        /// <summary>
        /// 1 つの反復に足す写しの数を、足した形にしか無い窓のリードで決める。決め手の窓 (足した形の窓のうち、元の形の広い形に無く、全体に出ず、<br/>
        /// リードに C_支持数の下限 か所以上出るもの) を d = 1〜C_足す写しの上限 の形から集め、無ければ 0。あれば、決め手の窓をすべて広い形に含み、<br/>
        /// 元の形の窓のうちリードにあるものを広い形から落とさない、いちばん小さい d。そういう d が無ければ null
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_始め">反復の始め</param>
        /// <param name="p_終わり">反復の終わり (含まない)</param>
        /// <param name="p_周期">反復の周期</param>
        /// <param name="p_左の片の始め">左の片の始め</param>
        /// <param name="p_右の片の終わり">右の片の終わり (含まない)</param>
        /// <param name="p_リード長">代表リード長 (形の片の長さ)</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <param name="p_リード索引">リードの索引</param>
        /// <param name="p_全体">最終配列の両鎖を繋いだ配列</param>
        /// <param name="p_数の表">数えた窓の表</param>
        /// <param name="p_決め手の窓群">決め手の窓</param>
        /// <returns>足す写しの数、決まらなければ null</returns>
        private static int? Get_足す写しの数(string p_配列, int p_始め, int p_終わり, int p_周期, int p_左の片の始め, int p_右の片の終わり, int p_リード長, int p_窓長, ReadMinimizerIndex p_リード索引, string p_全体, Dictionary<string, int> p_数の表, out List<string> p_決め手の窓群)
        {
            var l_左の脇 = p_配列[Math.Max(p_左の片の始め, p_始め - p_リード長)..p_始め];
            var l_右の脇 = p_配列[p_終わり..Math.Min(p_右の片の終わり, p_終わり + p_リード長)];
            var l_左の広い脇 = p_配列[Math.Max(p_左の片の始め, p_始め - ReadWindowSelector.C_広い形の脇の長さ)..p_始め];
            var l_右の広い脇 = p_配列[p_終わり..Math.Min(p_右の片の終わり, p_終わり + ReadWindowSelector.C_広い形の脇の長さ)];
            var l_単位 = p_配列.Substring(p_始め, p_周期);
            var l_反復 = p_配列[p_始め..p_終わり];
            var l_形群 = Enumerable.Range(0, C_足す写しの上限 + 1).Select(x => string.Concat(Enumerable.Repeat(l_単位, x)) + l_反復).ToList();
            var l_広い形群 = l_形群.Select(x => l_左の広い脇 + x + l_右の広い脇).ToList();
            p_決め手の窓群 = [];
            HashSet<string> l_見た窓 = new(StringComparer.Ordinal);
            for (var l_足す数 = 1; l_足す数 <= C_足す写しの上限; l_足す数++)
            {
                foreach (var l_窓 in Get_窓群(l_左の脇 + l_形群[l_足す数] + l_右の脇, p_窓長))
                {
                    if (l_見た窓.Add(l_窓) && !l_広い形群[0].Contains(l_窓, StringComparison.Ordinal) && Get_出現数(l_窓, p_数の表, p_リード索引) >= C_支持数の下限 && !p_全体.Contains(l_窓, StringComparison.Ordinal))
                    {
                        p_決め手の窓群.Add(l_窓);
                    }
                }
            }

            if (p_決め手の窓群.Count == 0)
            {
                return 0;
            }

            var l_元の窓群 = Get_窓群(l_左の脇 + l_形群[0] + l_右の脇, p_窓長).ToList();
            var l_決め手の窓群 = p_決め手の窓群;
            for (var l_足す数 = 1; l_足す数 <= C_足す写しの上限; l_足す数++)
            {
                var l_広い形 = l_広い形群[l_足す数];
                if (l_決め手の窓群.All(x => l_広い形.Contains(x, StringComparison.Ordinal)) && !l_元の窓群.Any(x => !l_広い形.Contains(x, StringComparison.Ordinal) && Get_出現数(x, p_数の表, p_リード索引) >= C_支持数の下限))
                {
                    return l_足す数;
                }
            }

            return null;
        }

        /// <summary>
        /// 配列の長さ p_窓長 の窓を、先頭から 1 塩基ずつずらして並べる
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_窓長">窓の長さ</param>
        /// <returns>窓の配列</returns>
        private static IEnumerable<string> Get_窓群(string p_配列, int p_窓長)
        {
            for (var l_始め = 0; l_始め + p_窓長 <= p_配列.Length; l_始め++)
            {
                yield return p_配列.Substring(l_始め, p_窓長);
            }
        }

        /// <summary>
        /// 窓がリードかその逆相補に出てくる箇所の数を、C_支持数の下限 まで数える (表に覚えて、同じ窓は 1 回だけ問い合わせる)。A・C・G・T 以外を含む窓は 0
        /// </summary>
        /// <param name="p_窓">窓</param>
        /// <param name="p_数の表">数えた窓の表</param>
        /// <param name="p_索引">リードの索引</param>
        /// <returns>出てくる箇所の数 (C_支持数の下限 で頭打ち)</returns>
        private static int Get_出現数(string p_窓, Dictionary<string, int> p_数の表, ReadMinimizerIndex p_索引)
        {
            if (!p_数の表.TryGetValue(p_窓, out var l_数))
            {
                l_数 = p_窓.AsSpan().IndexOfAnyExcept(Consts.塩基文字) < 0 ? p_索引.Get_出現数(p_窓, C_支持数の下限) : 0;
                p_数の表[p_窓] = l_数;
            }

            return l_数;
        }

        /// <summary>
        /// A・C・G・T のどれかか
        /// </summary>
        /// <param name="p_文字">文字</param>
        /// <returns>A・C・G・T なら真</returns>
        private static bool Is塩基(char p_文字)
        {
            return p_文字 is Consts.塩基コード.A or Consts.塩基コード.C or Consts.塩基コード.G or Consts.塩基コード.T;
        }

        #endregion
    }
}
