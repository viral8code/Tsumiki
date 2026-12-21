using System.Text;
using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 複数の k のアセンブリを 1 つに統合する
    /// </summary>
    internal static class AssemblyMerger
    {
        #region 定数

        /// <summary>
        /// ログで閉じた環を並べるときの区切り
        /// </summary>
        private const string C_環の区切り = ", ";

        /// <summary>
        /// 骨格側の末端でアンカーを探す長さ
        /// </summary>
        private const int C_末端とみなす長さ = 2_000;

        /// <summary>
        /// 橋渡しとして認める最大の挟み込み長
        /// </summary>
        private const int C_橋渡し長の上限 = 50_000;

        /// <summary>
        /// 連結を認めるために必要な、独立に同じ隣接を主張した k の数
        /// </summary>
        private const int C_必要な独立支持数の既定値 = 2;

        /// <summary>
        /// アンカーから骨格の末端までの区間を跨いだ配列と照合するときに許す不一致率
        /// </summary>
        private const double C_末端照合の許容不一致率 = 0.01D;

        /// <summary>
        /// 隣接の証拠に使う当たりの塊に要求する、連続した当たりの数
        /// </summary>
        private const int C_塊とみなす当たり数 = 20;

        /// <summary>
        /// 接合の端点に使う骨格配列の最小長
        /// </summary>
        private const int C_端点に使う最小長 = 500;

        /// <summary>
        /// 繋ぎ目の k-mer のうち、骨格に既にあってよい割合
        /// </summary>
        private const double C_繋ぎ目に許す既知kmerの割合 = 0.05D;

        /// <summary>
        /// 骨格に既にある配列を含む繋ぎ目に許す、期待コピー数の中央値の上限
        /// </summary>
        private const int C_既知の繋ぎ目に許すコピー数 = 2;

        /// <summary>
        /// 同じ繋ぎ目とみなす、k ごとの繋ぎ長の差の上限
        /// </summary>
        private const int C_繋ぎ長の許容差 = 0;

        /// <summary>
        /// 畳まれた反復かを見る、骨格配列の末端の長さ
        /// </summary>
        private const int C_畳み込みを見る端の長さ = 500;

        /// <summary>
        /// 骨格配列の端の片を外すのに要る、ギャップの向こうの配列との重なりの、片の長さに対する割合
        /// </summary>
        private const double C_外す片に要る重なりの割合 = 0.5D;

        /// <summary>
        /// 読み誤りを探す、配列の端からの長さ (bp)。<br/>骨格配列の端の片では内側の端 (ギャップの側) から、短い配列では両端から数える
        /// </summary>
        private const int C_読み誤りを探す端の長さ = 40;

        /// <summary>
        /// 骨格配列の端の片で、読み誤りとみなす同じ塩基の連続の長さ (bp)
        /// </summary>
        private const int C_片で読み誤りとみなす同じ塩基の連続 = 17;

        /// <summary>
        /// 短い配列の端の、長い配列にある k-mer に覆われない部分で、読み誤りとみなす同じ塩基の連続の長さ (bp)
        /// </summary>
        private const int C_短い配列で読み誤りとみなす同じ塩基の連続 = 7;

        /// <summary>
        /// 長い配列と重複した短い配列とみなす、アンカー k-mer のうち長い配列にあるものの割合
        /// </summary>
        private const double C_含まれるとみなす割合 = 0.95D;

        /// <summary>
        /// 辺を確定するのに、確定の候補の少なくとも 1 本が両側の骨格配列の端へ届いていなければならない長さ (bp)
        /// </summary>
        private const int C_確定に要る届き = 170;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 骨格に対して他の候補を統合し、結果を p_出力パス へ書き出す
        /// </summary>
        /// <param name="p_骨格"></param>
        /// <param name="p_全候補"></param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_出力パス"></param>
        /// <param name="p_期待コピー数">配列とその位置のアンカー k-mer から、リードのカバレッジで見た期待コピー数を返す<br/>null なら骨格に既にある配列を含む繋ぎ目を使わない</param>
        /// <param name="p_必要な独立支持数"></param>
        /// <param name="p_見送る始点">確定しても使わない橋渡しの始点の頂点 (逆向きの橋渡しも見送る) 、無ければ null</param>
        /// <param name="p_橋渡しの場所">統合した配列の中の橋渡しした配列の場所を足す先、要らなければ null</param>
        /// <returns></returns>
        public static bool Is成功_統合(アセンブリ実行結果 p_骨格, IReadOnlyList<アセンブリ実行結果> p_全候補, int p_アンカーk長, string p_出力パス, Func<string, int, int>? p_期待コピー数 = null, int p_必要な独立支持数 = C_必要な独立支持数の既定値, IReadOnlySet<int>? p_見送る始点 = null, List<(string A_配列名, int A_開始, int A_終了, int A_始点)>? p_橋渡しの場所 = null)
        {
            var (l_骨格名一覧, l_元の骨格配列) = Get_配列一覧(p_骨格.A_最終パス);
            if (l_元の骨格配列.Count == 0)
            {
                return false;
            }

            var l_片を外した配列群 = l_元の骨格配列.Select(Get_端の片を外した配列).ToList();
            var l_骨格配列 = l_片を外した配列群.Select(x => x.A_残り).ToList();
            var l_外した片 = l_片を外した配列群.Select(x => (x.A_先頭の片, x.A_末尾の片)).ToList();
            var l_索引 = Get_骨格索引(l_骨格配列, p_アンカーk長);
            var l_骨格kmer = Get_骨格kmer集合(l_骨格配列, p_アンカーk長);
            var l_長い配列の出現数 = p_期待コピー数 is null ? null : Get_長い配列のkmer出現数(l_骨格配列, p_アンカーk長);
            var l_候補 = new List<橋渡し候補>();
            var l_競合だけの候補 = new List<橋渡し候補>();
            HashSet<(int, int)> l_反復を挟む辺 = [];
            var l_枠で棄却 = 0;
            var l_反復だけに錨を下ろした棄却 = 0;
            var l_端が合わない数 = 0;
            var l_通り抜けの数 = 0;
            foreach (var l_他 in p_全候補)
            {
                if (l_他.A_k長 == p_骨格.A_k長)
                {
                    continue;
                }

                foreach (var l_橋渡し in Get_橋渡し候補(l_他, l_索引, l_骨格配列, p_アンカーk長, p_期待コピー数, () => l_反復だけに錨を下ろした棄却++, () => l_端が合わない数++, () => l_通り抜けの数++))
                {
                    if (l_橋渡し.A_Is錨が反復だけ || l_橋渡し.A_Is端が合わない || l_橋渡し.A_Is通り抜け)
                    {
                        l_競合だけの候補.Add(l_橋渡し);
                        continue;
                    }

                    if (!Has既知の配列(l_橋渡し.A_橋渡し配列, l_骨格kmer, p_アンカーk長))
                    {
                        l_候補.Add(l_橋渡し);
                        continue;
                    }

                    if (p_期待コピー数 is null || l_長い配列の出現数 is null)
                    {
                        continue;
                    }

                    _ = l_反復を挟む辺.Add((l_橋渡し.A_始点, l_橋渡し.A_終点));
                    _ = l_反復を挟む辺.Add((l_橋渡し.A_終点 ^ 1, l_橋渡し.A_始点 ^ 1));
                    if (Has置ける枠(l_橋渡し.A_橋渡し配列, p_期待コピー数, l_長い配列の出現数, p_アンカーk長))
                    {
                        l_候補.Add(l_橋渡し);
                    }
                    else
                    {
                        l_枠で棄却++;
                    }
                }
            }

            if (l_反復だけに錨を下ろした棄却 > 0)
            {
                Logger.V_出力(メッセージID.反復だけに錨を下ろした橋渡しの棄却, l_反復だけに錨を下ろした棄却);
            }

            if (l_端が合わない数 > 0)
            {
                Logger.V_出力(メッセージID.端が合わない橋渡しを競合に数えた, l_端が合わない数);
            }

            if (l_通り抜けの数 > 0)
            {
                Logger.V_出力(メッセージID.通り抜ける配列を競合に数えた, l_通り抜けの数);
            }

            Func<int, bool>? l_畳まれた端か = p_期待コピー数 is null || l_長い配列の出現数 is null ? null : x => Is畳まれた端(Get_出口側の端(l_骨格配列, x), p_期待コピー数, l_長い配列の出現数, p_アンカーk長);
            var l_確定 = Get_相互一意な橋渡し(l_候補, l_競合だけの候補, l_骨格配列.Count, p_必要な独立支持数, l_反復を挟む辺, l_畳まれた端か, out var l_長さで棄却, out var l_端で棄却);
            if (l_反復を挟む辺.Count > 0)
            {
                Logger.V_出力(メッセージID.反復を挟む繋ぎ目の審査, l_反復を挟む辺.Count >> 1, l_枠で棄却, l_長さで棄却, l_端で棄却);
            }

            var l_届きで見送った数 = V_除去_届きの短い辺(l_確定, l_候補);
            if (l_届きで見送った数 > 0)
            {
                Logger.V_出力(メッセージID.端への届きが短い繋ぎ目を見送った, l_届きで見送った数, C_確定に要る届き);
            }

            foreach (var l_始点 in p_見送る始点 ?? new HashSet<int>())
            {
                if (l_確定.Remove(l_始点, out var l_見送る))
                {
                    _ = l_確定.Remove(l_見送る.A_終点 ^ 1);
                }
            }

            if (l_確定.Count == 0)
            {
                Logger.V_出力(メッセージID.統合できる接合点なし);
                return false;
            }

            var l_片を外して繋いだ数 = V_書き出し(p_出力パス, l_骨格名一覧, l_骨格配列, l_外した片, l_確定, p_橋渡しの場所);
            Logger.V_出力(メッセージID.統合した接合点数, l_確定.Count);
            if (l_片を外して繋いだ数 > 0)
            {
                Logger.V_出力(メッセージID.端の短い片を外して繋いだ, l_片を外して繋いだ数, C_端点に使う最小長);
            }

            return true;
        }

        /// <summary>
        /// 錨の塊に、推定コピー数が 1 以下の位置が 1 つでもあるか (反復の中だけに当たる塊を弾く)
        /// </summary>
        /// <param name="p_塊">同じ骨格配列の同じ対角線上に続く当たり</param>
        /// <param name="p_跨いだ配列">当たりの位置を持つ配列</param>
        /// <param name="p_期待コピー数">配列とその位置のアンカー k-mer の推定コピー数</param>
        /// <returns>1 以下の位置が 1 つ以上あれば true、塊が空でも false</returns>
        public static bool Has一意な錨(IReadOnlyList<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> p_塊, string p_跨いだ配列, Func<string, int, int> p_期待コピー数)
        {
            return p_塊.Any(x => p_期待コピー数(p_跨いだ配列, x.A_自分の位置) <= 1);
        }

        /// <summary>
        /// C_端点に使う最小長 未満の配列のうち、アンカー k-mer がほぼすべて長い配列にあり、長い配列だけでコピー数が足りている配列の番号を返す。<br/>両端の C_読み誤りを探す端の長さ までにある、長い配列に無い k-mer は、同じ塩基の長い連続を含めば読み誤りとみなして数えない
        /// </summary>
        /// <param name="p_配列群">統合した配列</param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_期待コピー数">配列とその位置のアンカー k-mer から、リードのカバレッジで見た期待コピー数を返す</param>
        /// <returns>長い配列と重複した短い配列の番号</returns>
        public static HashSet<int> Get_重複した短い配列(List<string> p_配列群, int p_アンカーk長, Func<string, int, int> p_期待コピー数)
        {
            var l_長い配列の出現数 = Get_長い配列のkmer出現数(p_配列群, p_アンカーk長);
            return [.. Enumerable.Range(0, p_配列群.Count).Where(x => p_配列群[x].Length < C_端点に使う最小長 && Is長い配列と重複(p_配列群[x], l_長い配列の出現数, p_アンカーk長, p_期待コピー数))];
        }

        /// <summary>
        /// 相互一意な橋渡しだけを残す
        /// </summary>
        /// <param name="p_候補"></param>
        /// <param name="p_競合だけの候補">片側の錨が反復だけに当たる橋渡し<br/>行き先の集計にだけ使い、確定・支持・繋ぎ長には使わない</param>
        /// <param name="p_骨格の本数"></param>
        /// <param name="p_必要な独立支持数"></param>
        /// <param name="p_反復を挟む辺">骨格に既にある配列を含む候補があった辺<br/>繋ぎ長の一致と端の畳み込みも見る</param>
        /// <param name="p_畳まれた端か">頂点から出ていく側の末端が畳まれた反復かを返す<br/>null なら見ない</param>
        /// <param name="p_長さで棄却">繋ぎ長が k の間で揃わず落とした辺の数</param>
        /// <param name="p_端で棄却">端が畳まれた反復で落とした辺の数</param>
        /// <returns></returns>
        public static Dictionary<int, 橋渡し候補> Get_相互一意な橋渡し(List<橋渡し候補> p_候補, IReadOnlyList<橋渡し候補> p_競合だけの候補, int p_骨格の本数, int p_必要な独立支持数, IReadOnlySet<(int, int)> p_反復を挟む辺, Func<int, bool>? p_畳まれた端か, out int p_長さで棄却, out int p_端で棄却)
        {
            Dictionary<(int, int), HashSet<int>> l_支持したk = [];
            Dictionary<(int, int), List<(int A_長さ, int A_k長)>> l_繋ぎ長 = [];
            foreach (var l_候補 in p_候補)
            {
                V_登録_k支持(l_支持したk, (l_候補.A_始点, l_候補.A_終点), l_候補.A_由来のk長);
                V_登録_k支持(l_支持したk, (l_候補.A_終点 ^ 1, l_候補.A_始点 ^ 1), l_候補.A_由来のk長);
                V_登録_繋ぎ長(l_繋ぎ長, (l_候補.A_始点, l_候補.A_終点), l_候補);
                V_登録_繋ぎ長(l_繋ぎ長, (l_候補.A_終点 ^ 1, l_候補.A_始点 ^ 1), l_候補);
            }

            var l_最多の繋ぎ長 = p_反復を挟む辺.Where(l_繋ぎ長.ContainsKey).ToDictionary(x => x, x => Get_最多の繋ぎ長(l_繋ぎ長[x]));
            Dictionary<int, HashSet<int>> l_行き先 = [];
            Dictionary<(int, int), 橋渡し候補> l_代表 = [];
            foreach (var l_候補 in p_候補)
            {
                if (l_最多の繋ぎ長.TryGetValue((l_候補.A_始点, l_候補.A_終点), out var l_最多) && Math.Abs(Get_繋ぎ長(l_候補) - l_最多.A_長さ) > C_繋ぎ長の許容差)
                {
                    V_登録_行き先(l_行き先, l_候補.A_始点, l_候補.A_終点);
                    V_登録_行き先(l_行き先, l_候補.A_終点 ^ 1, l_候補.A_始点 ^ 1);
                    continue;
                }

                V_登録(l_行き先, l_代表, l_候補);
                V_登録(l_行き先, l_代表, new 橋渡し候補(l_候補.A_終点 ^ 1, l_候補.A_始点 ^ 1, Util.V_逆相補_曖昧塩基あり(l_候補.A_橋渡し配列), l_候補.A_由来のk長, l_候補.A_重なり長));
            }

            foreach (var l_競合 in p_競合だけの候補)
            {
                V_登録_行き先(l_行き先, l_競合.A_始点, l_競合.A_終点);
                V_登録_行き先(l_行き先, l_競合.A_終点 ^ 1, l_競合.A_始点 ^ 1);
            }

            p_長さで棄却 = 0;
            p_端で棄却 = 0;
            Dictionary<int, 橋渡し候補> l_確定 = [];
            foreach (var (l_始点, l_集合) in l_行き先)
            {
                if (l_集合.Count != 1)
                {
                    continue;
                }

                var l_終点 = l_集合.First();
                if (!l_支持したk.TryGetValue((l_始点, l_終点), out var l_支持した) || l_支持した.Count < p_必要な独立支持数)
                {
                    continue;
                }

                if (!l_行き先.TryGetValue(l_終点 ^ 1, out var l_逆側) || l_逆側.Count != 1 || l_逆側.First() != (l_始点 ^ 1))
                {
                    continue;
                }

                if (l_始点 >> 1 >= p_骨格の本数 || l_終点 >> 1 >= p_骨格の本数)
                {
                    continue;
                }

                var l_一度だけ数える = l_始点 <= (l_終点 ^ 1);
                if (l_最多の繋ぎ長.TryGetValue((l_始点, l_終点), out var l_最多) && (l_最多.A_支持数 < p_必要な独立支持数 || l_最多.A_他の支持数 >= p_必要な独立支持数))
                {
                    p_長さで棄却 += l_一度だけ数える ? 1 : 0;
                    continue;
                }

                if (p_畳まれた端か is not null && p_反復を挟む辺.Contains((l_始点, l_終点)) && (p_畳まれた端か(l_始点) || p_畳まれた端か(l_終点 ^ 1)))
                {
                    p_端で棄却 += l_一度だけ数える ? 1 : 0;
                    continue;
                }

                if (l_代表.TryGetValue((l_始点, l_終点), out var l_代表の候補))
                {
                    l_確定[l_始点] = l_代表の候補;
                }
            }

            return l_確定;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 確定の候補のどれもが、両側の骨格配列の端へ C_確定に要る届き 以上届かない辺を、両向きとも確定から外す
        /// </summary>
        /// <param name="p_確定">始点の頂点から確定した橋渡しへの対応 (逆向きの辺も持つ)</param>
        /// <param name="p_候補">確定の候補にした橋渡し</param>
        /// <returns>外した辺の数 (逆向きは数えない)</returns>
        private static int V_除去_届きの短い辺(Dictionary<int, 橋渡し候補> p_確定, List<橋渡し候補> p_候補)
        {
            Dictionary<(int, int), int> l_最良の届き = [];
            foreach (var l_候補 in p_候補)
            {
                foreach (var l_辺 in new[] { (l_候補.A_始点, l_候補.A_終点), (l_候補.A_終点 ^ 1, l_候補.A_始点 ^ 1) })
                {
                    l_最良の届き[l_辺] = Math.Max(l_最良の届き.GetValueOrDefault(l_辺), l_候補.A_届き);
                }
            }

            var l_外す辺 = p_確定.Where(x => l_最良の届き.GetValueOrDefault((x.Key, x.Value.A_終点)) < C_確定に要る届き).ToList();
            foreach (var (l_始点, l_橋渡し) in l_外す辺)
            {
                _ = p_確定.Remove(l_始点);
                _ = p_確定.Remove(l_橋渡し.A_終点 ^ 1);
            }

            return l_外す辺.Count(x => x.Key <= (x.Value.A_終点 ^ 1));
        }

        /// <summary>
        /// FASTA から名前と配列の一覧を読み込む
        /// </summary>
        /// <param name="p_パス"></param>
        /// <returns></returns>
        private static (List<string> A_名前, List<string> A_配列) Get_配列一覧(string p_パス)
        {
            List<string> l_名前 = [];
            List<string> l_配列 = [];
            using var l_読み込み = new FastaReader(p_パス);
            while (l_読み込み.Has続き())
            {
                var l_項目 = l_読み込み.Get_次の配列();
                l_名前.Add(l_項目.A_ID);
                l_配列.Add(l_項目.A_配列);
            }

            return (l_名前, l_配列);
        }

        /// <summary>
        /// 骨格配列の両端から、端からギャップの文字までが C_端点に使う最小長 未満で、ギャップの向こうと片の長さの半分以上重なるか、内側の端に読み誤りの同じ塩基の連続がある片を、ギャップの文字ごと外す<br/>外したあとの端でも繰り返し、外すと残りが C_端点に使う最小長 未満になるときは外さない
        /// </summary>
        /// <param name="p_配列">骨格配列</param>
        /// <returns>外した残り、先頭から外した片、末尾から外した片 (外さなければ空)</returns>
        private static (string A_残り, string A_先頭の片, string A_末尾の片) Get_端の片を外した配列(string p_配列)
        {
            var l_開始 = 0;
            var l_終了 = p_配列.Length;
            while (Get_先頭の片の終わり(p_配列, l_開始, l_終了) is { } l_次の開始 && l_終了 - l_次の開始 >= C_端点に使う最小長)
            {
                l_開始 = l_次の開始;
            }

            while (Get_末尾の片の始まり(p_配列, l_開始, l_終了) is { } l_次の終了 && l_次の終了 - l_開始 >= C_端点に使う最小長)
            {
                l_終了 = l_次の終了;
            }

            return (p_配列[l_開始..l_終了], p_配列[..l_開始], p_配列[l_終了..]);
        }

        /// <summary>
        /// 区間の先頭から C_端点に使う最小長 未満の所にギャップの文字があり、その手前の片がギャップの向こうと半分以上重なるか、片の内側の端に読み誤りの同じ塩基の連続があれば、そのギャップの直後の位置を返す
        /// </summary>
        /// <param name="p_配列">骨格配列</param>
        /// <param name="p_開始">区間の始まり</param>
        /// <param name="p_終了">区間の終わり (含まない)</param>
        /// <returns>ギャップの直後の位置、外せる片が無ければ null</returns>
        private static int? Get_先頭の片の終わり(string p_配列, int p_開始, int p_終了)
        {
            var l_片の長さ = p_配列.AsSpan(p_開始, Math.Min(C_端点に使う最小長, p_終了 - p_開始)).IndexOfAny(Consts.塩基コード.N, Consts.未確認の繋ぎ目);
            if (l_片の長さ < 0)
            {
                return null;
            }

            var l_終わり = p_開始 + l_片の長さ;
            while (l_終わり < p_終了 && Util.Isギャップ文字(p_配列[l_終わり]))
            {
                l_終わり++;
            }

            var l_片 = p_配列.AsSpan(p_開始, l_片の長さ);
            return Is隣と重なる片(l_片, p_配列.AsSpan(l_終わり, Math.Min(l_片の長さ, p_終了 - l_終わり)), l_片の長さ) || Has読み誤りの連続(l_片[^Math.Min(C_読み誤りを探す端の長さ, l_片の長さ)..], C_片で読み誤りとみなす同じ塩基の連続) ? l_終わり : null;
        }

        /// <summary>
        /// 区間の末尾から C_端点に使う最小長 未満の所にギャップの文字があり、その後ろの片がギャップの向こうと半分以上重なるか、片の内側の端に読み誤りの同じ塩基の連続があれば、そのギャップの始まりの位置を返す
        /// </summary>
        /// <param name="p_配列">骨格配列</param>
        /// <param name="p_開始">区間の始まり</param>
        /// <param name="p_終了">区間の終わり (含まない)</param>
        /// <returns>ギャップの始まりの位置、外せる片が無ければ null</returns>
        private static int? Get_末尾の片の始まり(string p_配列, int p_開始, int p_終了)
        {
            var l_長さ = Math.Min(C_端点に使う最小長, p_終了 - p_開始);
            var l_位置 = p_配列.AsSpan(p_終了 - l_長さ, l_長さ).LastIndexOfAny(Consts.塩基コード.N, Consts.未確認の繋ぎ目);
            if (l_位置 < 0)
            {
                return null;
            }

            var l_片の開始 = p_終了 - l_長さ + l_位置 + 1;
            var l_始まり = l_片の開始 - 1;
            while (l_始まり > p_開始 && Util.Isギャップ文字(p_配列[l_始まり - 1]))
            {
                l_始まり--;
            }

            var l_片の長さ = p_終了 - l_片の開始;
            var l_手前の長さ = Math.Min(l_片の長さ, l_始まり - p_開始);
            return Is隣と重なる片(p_配列.AsSpan(l_始まり - l_手前の長さ, l_手前の長さ), p_配列.AsSpan(l_片の開始, l_片の長さ), l_片の長さ) || Has読み誤りの連続(p_配列.AsSpan(l_片の開始, Math.Min(C_読み誤りを探す端の長さ, l_片の長さ)), C_片で読み誤りとみなす同じ塩基の連続) ? l_始まり : null;
        }

        /// <summary>
        /// 配列の端に、同じ塩基が 読み誤りとみなす連続の長さ 以上続く所があるか
        /// </summary>
        /// <param name="p_端">片の内側の端 (ギャップの側) の C_読み誤りを探す端の長さ までの配列、または短い配列の端の、長い配列にある k-mer に覆われない部分</param>
        /// <param name="p_連続の長さ">読み誤りとみなす同じ塩基の連続の長さ (bp)</param>
        /// <returns>あれば true</returns>
        private static bool Has読み誤りの連続(ReadOnlySpan<char> p_端, int p_連続の長さ)
        {
            var l_連続 = 0;
            for (var l_端の位置 = 0; l_端の位置 < p_端.Length; l_端の位置++)
            {
                l_連続 = l_端の位置 > 0 && p_端[l_端の位置] == p_端[l_端の位置 - 1] ? l_連続 + 1 : 1;
                if (l_連続 >= p_連続の長さ)
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// ギャップの手前の配列の末尾とギャップの後ろの配列の先頭が一致する長さが、片の長さの C_外す片に要る重なりの割合 以上になるか
        /// </summary>
        /// <param name="p_手前">ギャップの手前の配列</param>
        /// <param name="p_後ろ">ギャップの後ろの配列</param>
        /// <param name="p_片の長さ">外すかを決める片の長さ</param>
        /// <returns>重なりが足りれば true、片の長さが 0 でも true</returns>
        private static bool Is隣と重なる片(ReadOnlySpan<char> p_手前, ReadOnlySpan<char> p_後ろ, int p_片の長さ)
        {
            var l_要る長さ = (int)Math.Ceiling(p_片の長さ * C_外す片に要る重なりの割合);
            if (l_要る長さ == 0)
            {
                return true;
            }

            for (var l_重なり = Math.Min(p_手前.Length, p_後ろ.Length); l_重なり >= l_要る長さ; l_重なり--)
            {
                if (p_手前[^l_重なり..].SequenceEqual(p_後ろ[..l_重なり]))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 頂点の向きで見た、骨格配列の入口側 (向き付き配列の先頭の側) から外した片
        /// </summary>
        /// <param name="p_外した片">骨格配列ごとの、先頭と末尾から外した片</param>
        /// <param name="p_頂点">頂点</param>
        /// <returns>向き付きの片、外していなければ空</returns>
        private static string Get_入口側の片(List<(string A_先頭の片, string A_末尾の片)> p_外した片, int p_頂点)
        {
            var (l_先頭の片, l_末尾の片) = p_外した片[p_頂点 >> 1];
            return (p_頂点 & 1) == 0 ? l_先頭の片 : Util.V_逆相補_曖昧塩基あり(l_末尾の片);
        }

        /// <summary>
        /// 頂点の向きで見た、骨格配列の出口側 (向き付き配列の末尾の側) から外した片
        /// </summary>
        /// <param name="p_外した片">骨格配列ごとの、先頭と末尾から外した片</param>
        /// <param name="p_頂点">頂点</param>
        /// <returns>向き付きの片、外していなければ空</returns>
        private static string Get_出口側の片(List<(string A_先頭の片, string A_末尾の片)> p_外した片, int p_頂点)
        {
            var (l_先頭の片, l_末尾の片) = p_外した片[p_頂点 >> 1];
            return (p_頂点 & 1) == 0 ? l_末尾の片 : Util.V_逆相補_曖昧塩基あり(l_先頭の片);
        }

        /// <summary>
        /// 骨格の各配列の両端について、アンカー k-mer から (配列番号, その k-mer の開始位置, 順鎖で一致したか) を引ける索引を作る
        /// </summary>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static Dictionary<UInt128, (int A_配列番号, int A_位置, bool A_Is順鎖)> Get_骨格索引(List<string> p_骨格配列, int p_アンカーk長)
        {
            Dictionary<UInt128, (int, int, bool)> l_索引 = [];
            HashSet<UInt128> l_重複 = [];
            for (var l_番号 = 0; l_番号 < p_骨格配列.Count; l_番号++)
            {
                var l_配列 = p_骨格配列[l_番号];
                if (l_配列.Length < C_端点に使う最小長)
                {
                    continue;
                }

                foreach (var l_位置 in Get_末端位置範囲(l_配列.Length, p_アンカーk長))
                {
                    if (!KmerPacking.Is成功_正規化パック(l_配列, l_位置, p_アンカーk長, out var l_鍵))
                    {
                        continue;
                    }

                    if (l_重複.Contains(l_鍵))
                    {
                        continue;
                    }

                    if (l_索引.ContainsKey(l_鍵))
                    {
                        _ = l_索引.Remove(l_鍵);
                        _ = l_重複.Add(l_鍵);
                        continue;
                    }

                    l_索引[l_鍵] = (l_番号, l_位置, Is順鎖(l_配列, l_位置, p_アンカーk長));
                }
            }

            return l_索引;
        }

        /// <summary>
        /// 骨格配列に現れる全 k-mer の正規形
        /// </summary>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static HashSet<UInt128> Get_骨格kmer集合(List<string> p_骨格配列, int p_アンカーk長)
        {
            HashSet<UInt128> l_集合 = [];
            foreach (var l_配列 in p_骨格配列)
            {
                for (var l_配列の位置 = 0; l_配列の位置 + p_アンカーk長 <= l_配列.Length; l_配列の位置++)
                {
                    if (KmerPacking.Is成功_正規化パック(l_配列, l_配列の位置, p_アンカーk長, out var l_鍵))
                    {
                        _ = l_集合.Add(l_鍵);
                    }
                }
            }

            return l_集合;
        }

        /// <summary>
        /// 繋ぎ目が、骨格に既にある配列を許容量を超えて含むか
        /// </summary>
        /// <param name="p_橋渡し配列"></param>
        /// <param name="p_骨格kmer"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static bool Has既知の配列(string p_橋渡し配列, HashSet<UInt128> p_骨格kmer, int p_アンカーk長)
        {
            var l_件数 = 0;
            var l_既知 = 0;
            for (var l_橋渡し配列の位置 = 0; l_橋渡し配列の位置 + p_アンカーk長 <= p_橋渡し配列.Length; l_橋渡し配列の位置++)
            {
                if (!KmerPacking.Is成功_正規化パック(p_橋渡し配列, l_橋渡し配列の位置, p_アンカーk長, out var l_鍵))
                {
                    continue;
                }

                l_件数++;
                if (p_骨格kmer.Contains(l_鍵))
                {
                    l_既知++;
                }
            }

            return l_既知 > p_アンカーk長 && l_既知 > l_件数 * C_繋ぎ目に許す既知kmerの割合;
        }

        /// <summary>
        /// 端点に使える長さの骨格配列について、各 k-mer の正規形が何回現れるかを数える
        /// </summary>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static Dictionary<UInt128, int> Get_長い配列のkmer出現数(List<string> p_骨格配列, int p_アンカーk長)
        {
            Dictionary<UInt128, int> l_出現数 = [];
            foreach (var l_配列 in p_骨格配列.Where(x => x.Length >= C_端点に使う最小長))
            {
                for (var l_配列の位置 = 0; l_配列の位置 + p_アンカーk長 <= l_配列.Length; l_配列の位置++)
                {
                    if (KmerPacking.Is成功_正規化パック(l_配列, l_配列の位置, p_アンカーk長, out var l_鍵))
                    {
                        l_出現数[l_鍵] = l_出現数.GetValueOrDefault(l_鍵) + 1;
                    }
                }
            }

            return l_出現数;
        }

        /// <summary>
        /// 骨格に既にある配列を含む繋ぎ目を、もう 1 か所に置けるだけのコピー数があるか
        /// </summary>
        /// <param name="p_橋渡し配列"></param>
        /// <param name="p_期待コピー数"></param>
        /// <param name="p_長い配列の出現数"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static bool Has置ける枠(string p_橋渡し配列, Func<string, int, int> p_期待コピー数, Dictionary<UInt128, int> p_長い配列の出現数, int p_アンカーk長)
        {
            List<double> l_期待 = [];
            List<double> l_残り = [];
            for (var l_橋渡し配列の位置 = 0; l_橋渡し配列の位置 + p_アンカーk長 <= p_橋渡し配列.Length; l_橋渡し配列の位置++)
            {
                if (!KmerPacking.Is成功_正規化パック(p_橋渡し配列, l_橋渡し配列の位置, p_アンカーk長, out var l_鍵))
                {
                    continue;
                }

                var l_コピー数 = p_期待コピー数(p_橋渡し配列, l_橋渡し配列の位置);
                l_期待.Add(l_コピー数);
                l_残り.Add(l_コピー数 - p_長い配列の出現数.GetValueOrDefault(l_鍵));
            }

            return l_期待.Count == 0 || (StatsUtil.Get_中央値(l_期待) <= C_既知の繋ぎ目に許すコピー数 && StatsUtil.Get_中央値(l_残り) >= 1D);
        }

        /// <summary>
        /// 配列のアンカー k-mer の C_含まれるとみなす割合 以上が長い配列にあり、期待コピー数から長い配列での出現数を引いた残りの中央値が 0 以下か。<br/>長い配列に無い k-mer が端から続き、長い配列にある最初 (最後) の k-mer までが C_読み誤りを探す端の長さ 以下で、そこまでに同じ塩基が C_短い配列で読み誤りとみなす同じ塩基の連続 以上続けば、その端の k-mer は数えない
        /// </summary>
        /// <param name="p_配列">短い配列</param>
        /// <param name="p_長い配列の出現数">C_端点に使う最小長 以上の配列での、k-mer の正規形の出現数</param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_期待コピー数"></param>
        /// <returns>長い配列だけでコピー数が足りていれば true、長い配列にあるアンカー k-mer が無ければ false</returns>
        private static bool Is長い配列と重複(string p_配列, Dictionary<UInt128, int> p_長い配列の出現数, int p_アンカーk長, Func<string, int, int> p_期待コピー数)
        {
            List<(int A_位置, int A_出現数)> l_kmer群 = [];
            for (var l_配列の位置 = 0; l_配列の位置 + p_アンカーk長 <= p_配列.Length; l_配列の位置++)
            {
                if (KmerPacking.Is成功_正規化パック(p_配列, l_配列の位置, p_アンカーk長, out var l_鍵))
                {
                    l_kmer群.Add((l_配列の位置, p_長い配列の出現数.GetValueOrDefault(l_鍵)));
                }
            }

            var l_最初 = l_kmer群.FindIndex(x => x.A_出現数 > 0);
            if (l_最初 < 0)
            {
                return false;
            }

            var l_最後 = l_kmer群.FindLastIndex(x => x.A_出現数 > 0);
            var l_先頭の長さ = l_kmer群[l_最初].A_位置;
            var l_末尾の開始 = l_kmer群[l_最後].A_位置 + p_アンカーk長;
            var l_始め = l_先頭の長さ <= C_読み誤りを探す端の長さ && Has読み誤りの連続(p_配列.AsSpan(0, l_先頭の長さ), C_短い配列で読み誤りとみなす同じ塩基の連続) ? l_最初 : 0;
            var l_終わり = p_配列.Length - l_末尾の開始 <= C_読み誤りを探す端の長さ && Has読み誤りの連続(p_配列.AsSpan(l_末尾の開始), C_短い配列で読み誤りとみなす同じ塩基の連続) ? l_最後 : l_kmer群.Count - 1;
            var l_数える = l_kmer群[l_始め..(l_終わり + 1)];
            return l_数える.Count(x => x.A_出現数 > 0) >= l_数える.Count * C_含まれるとみなす割合 && StatsUtil.Get_中央値([.. l_数える.Select(x => (double)(p_期待コピー数(p_配列, x.A_位置) - x.A_出現数))]) <= 0D;
        }

        /// <summary>
        /// その頂点から出ていく側の、骨格配列の末端
        /// </summary>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_頂点"></param>
        /// <returns></returns>
        private static string Get_出口側の端(List<string> p_骨格配列, int p_頂点)
        {
            var l_配列 = p_骨格配列[p_頂点 >> 1];
            var l_長さ = Math.Min(C_畳み込みを見る端の長さ, l_配列.Length);
            return (p_頂点 & 1) == 0 ? l_配列[^l_長さ..] : l_配列[..l_長さ];
        }

        /// <summary>
        /// 骨格配列の末端が、ゲノム中のコピー数より少なくしか骨格に置かれていない反復か
        /// </summary>
        /// <param name="p_端"></param>
        /// <param name="p_期待コピー数"></param>
        /// <param name="p_長い配列の出現数"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static bool Is畳まれた端(string p_端, Func<string, int, int> p_期待コピー数, Dictionary<UInt128, int> p_長い配列の出現数, int p_アンカーk長)
        {
            List<double> l_期待 = [];
            List<double> l_出現 = [];
            for (var l_端の位置 = 0; l_端の位置 + p_アンカーk長 <= p_端.Length; l_端の位置++)
            {
                if (KmerPacking.Is成功_正規化パック(p_端, l_端の位置, p_アンカーk長, out var l_鍵))
                {
                    l_期待.Add(p_期待コピー数(p_端, l_端の位置));
                    l_出現.Add(p_長い配列の出現数.GetValueOrDefault(l_鍵));
                }
            }

            return l_期待.Count > 0 && StatsUtil.Get_中央値(l_期待) > StatsUtil.Get_中央値(l_出現);
        }

        /// <summary>
        /// 繋ぎ長を許容差でまとめ、最も多くの k が支持する長さと、その支持数、それ以外の長さの最大支持数を返す
        /// </summary>
        /// <param name="p_繋ぎ長一覧"></param>
        /// <returns></returns>
        private static (int A_長さ, int A_支持数, int A_他の支持数) Get_最多の繋ぎ長(List<(int A_長さ, int A_k長)> p_繋ぎ長一覧)
        {
            var l_最多 = p_繋ぎ長一覧.Select(x => x.A_長さ).Distinct().OrderByDescending(x => Get_支持数(p_繋ぎ長一覧, x)).ThenBy(x => x).First();
            var l_他の支持数 = p_繋ぎ長一覧.Select(x => x.A_長さ).Where(x => Math.Abs(x - l_最多) > C_繋ぎ長の許容差).Select(x => Get_支持数(p_繋ぎ長一覧, x)).DefaultIfEmpty(0).Max();
            return (l_最多, Get_支持数(p_繋ぎ長一覧, l_最多), l_他の支持数);
        }

        /// <summary>
        /// 許容差内の繋ぎ長を支持する独立した k の数
        /// </summary>
        /// <param name="p_繋ぎ長一覧"></param>
        /// <param name="p_長さ"></param>
        /// <returns></returns>
        private static int Get_支持数(List<(int A_長さ, int A_k長)> p_繋ぎ長一覧, int p_長さ)
        {
            return p_繋ぎ長一覧.Where(x => Math.Abs(x.A_長さ - p_長さ) <= C_繋ぎ長の許容差).Select(x => x.A_k長).Distinct().Count();
        }

        /// <summary>
        /// 配列の両端で、アンカーを取る位置を返す
        /// </summary>
        /// <param name="p_配列長">配列の長さ</param>
        /// <param name="p_アンカーk長">アンカーの k 長</param>
        /// <returns>アンカーを取る位置</returns>
        private static IEnumerable<int> Get_末端位置範囲(int p_配列長, int p_アンカーk長)
        {
            var l_最終位置 = p_配列長 - p_アンカーk長;
            if (l_最終位置 < 0)
            {
                yield break;
            }

            var l_先頭の終わり = Math.Min(l_最終位置, C_末端とみなす長さ);
            for (var l_インデックス = 0; l_インデックス <= l_先頭の終わり; l_インデックス++)
            {
                yield return l_インデックス;
            }

            var l_末尾の始まり = Math.Max(l_先頭の終わり + 1, l_最終位置 - C_末端とみなす長さ);
            for (var l_インデックス = l_末尾の始まり; l_インデックス <= l_最終位置; l_インデックス++)
            {
                yield return l_インデックス;
            }
        }

        /// <summary>
        /// その位置の k-mer が順鎖のまま正規形になるか
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_位置">k-mer の開始位置</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>順鎖なら true</returns>
        private static bool Is順鎖(string p_配列, int p_位置, int p_k長)
        {
            _ = KmerPacking.Is成功_正規化パック(p_配列, p_位置, p_k長, out var l_正規形);
            UInt128 l_順鎖 = 0;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                l_順鎖 = (l_順鎖 << 2) | (UInt128)(Util.Get_塩基ID(p_配列[p_位置 + l_位置]) - 1);
            }

            return l_順鎖 == l_正規形;
        }

        /// <summary>
        /// 他の k の配列を走査し、骨格の異なる 2 本の末端を順に跨いでいるものを隣接の証拠として拾う
        /// </summary>
        /// <param name="p_他"></param>
        /// <param name="p_索引"></param>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_期待コピー数">アンカーの期待コピー数、null なら片側の錨が反復の中だけかを見ない</param>
        /// <param name="p_棄却時">反復だけに錨を下ろした橋渡しを見つけるたびに呼ぶ (その候補は A_Is錨が反復だけ を true にして返す) 、要らなければ null</param>
        /// <param name="p_端が合わない時">骨格の端までの配列と合わない橋渡しを見つけるたびに呼ぶ (その候補は A_Is端が合わない を true にして返す) 、要らなければ null</param>
        /// <param name="p_通り抜け時">骨格配列に短く触れて通り抜けた先への橋渡しを見つけるたびに呼ぶ (その候補は A_Is通り抜け を true にして返す) 、要らなければ null</param>
        /// <returns></returns>
        private static List<橋渡し候補> Get_橋渡し候補(アセンブリ実行結果 p_他, Dictionary<UInt128, (int A_配列番号, int A_位置, bool A_Is順鎖)> p_索引, List<string> p_骨格配列, int p_アンカーk長, Func<string, int, int>? p_期待コピー数 = null, Action? p_棄却時 = null, Action? p_端が合わない時 = null, Action? p_通り抜け時 = null)
        {
            List<橋渡し候補> l_結果 = [];
            var (_, l_他の配列) = Get_配列一覧(p_他.A_最終パス);
            foreach (var l_配列 in l_他の配列)
            {
                List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> l_当たり = [];
                for (var l_配列の位置 = 0; l_配列の位置 + p_アンカーk長 <= l_配列.Length; l_配列の位置++)
                {
                    if (!KmerPacking.Is成功_正規化パック(l_配列, l_配列の位置, p_アンカーk長, out var l_鍵) || !p_索引.TryGetValue(l_鍵, out var l_骨格側))
                    {
                        continue;
                    }

                    l_当たり.Add((l_配列の位置, l_骨格側.A_配列番号, l_骨格側.A_位置, Is順鎖(l_配列, l_配列の位置, p_アンカーk長) == l_骨格側.A_Is順鎖));
                }

                var l_続く当たり = Get_塊として続く当たり(l_当たり);
                l_結果.AddRange(Get_連続2本跨ぎ(l_続く当たり, l_配列, p_骨格配列, p_アンカーk長, p_他.A_k長, p_期待コピー数, p_棄却時, p_端が合わない時));
                foreach (var l_通り抜け in Get_通り抜けの候補(l_続く当たり, l_配列, p_骨格配列, p_アンカーk長, p_他.A_k長))
                {
                    p_通り抜け時?.Invoke();
                    l_結果.Add(l_通り抜け);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 同じ骨格配列の同じ対角線上に一定数以上続く当たりだけを残す
        /// </summary>
        /// <param name="p_当たり">跨いだ配列の位置順に並んだ当たり</param>
        /// <returns></returns>
        private static List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> Get_塊として続く当たり(List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> p_当たり)
        {
            List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> l_結果 = [];
            var l_塊の開始 = 0;
            for (var l_当たりの番号 = 1; l_当たりの番号 <= p_当たり.Count; l_当たりの番号++)
            {
                if (l_当たりの番号 < p_当たり.Count && Is同じ塊(p_当たり[l_当たりの番号 - 1], p_当たり[l_当たりの番号]))
                {
                    continue;
                }

                if (l_当たりの番号 - l_塊の開始 >= C_塊とみなす当たり数)
                {
                    l_結果.AddRange(p_当たり.Skip(l_塊の開始).Take(l_当たりの番号 - l_塊の開始));
                }

                l_塊の開始 = l_当たりの番号;
            }

            return l_結果;
        }

        /// <summary>
        /// 2 つの当たりが、同じ骨格配列の同じ向き・同じ対角線上にあるか
        /// </summary>
        /// <param name="p_前"></param>
        /// <param name="p_後"></param>
        /// <returns></returns>
        private static bool Is同じ塊((int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_前, (int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_後)
        {
            return p_前.A_配列番号 == p_後.A_配列番号 && p_前.A_Is同方向 == p_後.A_Is同方向 && (p_前.A_Is同方向 ? p_前.A_自分の位置 - p_前.A_位置 == p_後.A_自分の位置 - p_後.A_位置 : p_前.A_自分の位置 + p_前.A_位置 == p_後.A_自分の位置 + p_後.A_位置);
        }

        /// <summary>
        /// 当たりの列を走査し、骨格配列が切り替わる箇所ごとに橋渡し候補を作る
        /// </summary>
        /// <param name="p_当たり"></param>
        /// <param name="p_跨いだ配列"></param>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_由来のk長"></param>
        /// <param name="p_期待コピー数">アンカーの期待コピー数、null なら両側の錨を見ない</param>
        /// <param name="p_棄却時">反復だけに錨を下ろした橋渡しを棄却するたびに呼ぶ、要らなければ null</param>
        /// <param name="p_端が合わない時">骨格の端までの配列と合わない橋渡しを返すたびに呼ぶ、要らなければ null</param>
        /// <returns></returns>
        private static IEnumerable<橋渡し候補> Get_連続2本跨ぎ(List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> p_当たり, string p_跨いだ配列, List<string> p_骨格配列, int p_アンカーk長, int p_由来のk長, Func<string, int, int>? p_期待コピー数 = null, Action? p_棄却時 = null, Action? p_端が合わない時 = null)
        {
            for (var l_当たりの番号 = 1; l_当たりの番号 < p_当たり.Count; l_当たりの番号++)
            {
                var l_前 = p_当たり[l_当たりの番号 - 1];
                var l_後 = p_当たり[l_当たりの番号];
                if (l_前.A_配列番号 == l_後.A_配列番号)
                {
                    continue;
                }

                var l_前の頂点 = Get_出口頂点(l_前, p_骨格配列, p_アンカーk長);
                var l_後の頂点 = Get_入口頂点(l_後, p_骨格配列, p_アンカーk長);
                if (l_前の頂点 is not { } l_始点 || l_後の頂点 is not { } l_終点)
                {
                    continue;
                }

                var l_前配列 = Get_向き付き配列(p_骨格配列, l_始点);
                var l_後配列 = Get_向き付き配列(p_骨格配列, l_終点);
                var l_前の残り = l_前.A_Is同方向 ? l_前配列.Length - p_アンカーk長 - l_前.A_位置 : l_前.A_位置;
                var l_後の手前 = l_後.A_Is同方向 ? l_後.A_位置 : l_後配列.Length - p_アンカーk長 - l_後.A_位置;
                var l_開始 = l_前.A_自分の位置 + p_アンカーk長 + l_前の残り;
                var l_終了 = l_後.A_自分の位置 - l_後の手前;
                var l_Is前が合う = Is一致(p_跨いだ配列, l_前.A_自分の位置, l_前配列, l_前配列.Length - p_アンカーk長 - l_前の残り, p_アンカーk長 + l_前の残り);
                var l_Is後が合う = Is一致(p_跨いだ配列, l_終了, l_後配列, 0, l_後の手前 + p_アンカーk長);
                if (l_開始 > p_跨いだ配列.Length || l_終了 < 0 || !l_Is前が合う || !l_Is後が合う)
                {
                    if (l_Is前が合う != l_Is後が合う)
                    {
                        p_端が合わない時?.Invoke();
                        yield return new 橋渡し候補(l_始点, l_終点, string.Empty, p_由来のk長, 0, false, true);
                    }

                    continue;
                }

                var l_長さ = l_終了 - l_開始;
                if (l_長さ > C_橋渡し長の上限)
                {
                    continue;
                }

                var l_重なり長 = -l_長さ;
                if (l_長さ < 0 && (l_重なり長 >= l_前配列.Length || l_重なり長 >= l_後配列.Length))
                {
                    continue;
                }

                var l_反復だけに錨を下ろした = !Is両側に一意な錨(p_当たり, l_当たりの番号, p_跨いだ配列, p_期待コピー数);
                if (l_反復だけに錨を下ろした)
                {
                    p_棄却時?.Invoke();
                }

                var l_届き = Math.Min(Math.Min(l_開始, l_前配列.Length), Math.Min(p_跨いだ配列.Length - l_終了, l_後配列.Length));
                if (l_長さ >= 0)
                {
                    yield return new 橋渡し候補(l_始点, l_終点, p_跨いだ配列.Substring(l_開始, l_長さ), p_由来のk長, 0, l_反復だけに錨を下ろした, A_届き: l_届き);
                    continue;
                }

                yield return new 橋渡し候補(l_始点, l_終点, string.Empty, p_由来のk長, l_重なり長, l_反復だけに錨を下ろした, A_届き: l_届き);
            }
        }

        /// <summary>
        /// 当たりの列を走査し、跨いだ配列が間の骨格配列に短く触れて通り抜けた所ごとに、手前の骨格配列から先の骨格配列への候補を作る
        /// </summary>
        /// <param name="p_当たり">跨いだ配列の位置順に並んだ当たり</param>
        /// <param name="p_跨いだ配列"></param>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <param name="p_由来のk長"></param>
        /// <returns>A_Is通り抜け が true の候補</returns>
        private static IEnumerable<橋渡し候補> Get_通り抜けの候補(List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> p_当たり, string p_跨いだ配列, List<string> p_骨格配列, int p_アンカーk長, int p_由来のk長)
        {
            var l_区間の開始 = 0;
            for (var l_当たりの番号 = 1; l_当たりの番号 <= p_当たり.Count; l_当たりの番号++)
            {
                if (l_当たりの番号 < p_当たり.Count && p_当たり[l_当たりの番号].A_配列番号 == p_当たり[l_当たりの番号 - 1].A_配列番号)
                {
                    continue;
                }

                var l_最初 = l_区間の開始;
                l_区間の開始 = l_当たりの番号;
                if (l_最初 == 0 || l_当たりの番号 == p_当たり.Count)
                {
                    continue;
                }

                var l_前 = p_当たり[l_最初 - 1];
                var l_後 = p_当たり[l_当たりの番号];
                if (l_前.A_配列番号 == l_後.A_配列番号 || Get_出口頂点(l_前, p_骨格配列, p_アンカーk長) is not { } l_始点 || Get_入口頂点(l_後, p_骨格配列, p_アンカーk長) is not { } l_終点)
                {
                    continue;
                }

                if (Is通り抜け(p_当たり[l_最初], p_当たり[l_当たりの番号 - 1], p_跨いだ配列, p_骨格配列, p_アンカーk長))
                {
                    yield return new 橋渡し候補(l_始点, l_終点, string.Empty, p_由来のk長, 0, false, false, true);
                }
            }
        }

        /// <summary>
        /// 跨いだ配列が、骨格配列に短く触れただけで、端から入って続きと合わないまま途中から出たか、途中から入って手前と合わないまま端から出たか
        /// </summary>
        /// <param name="p_最初">その骨格配列に続けて当たる区間の最初の当たり</param>
        /// <param name="p_最後">その区間の最後の当たり</param>
        /// <param name="p_跨いだ配列"></param>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static bool Is通り抜け((int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_最初, (int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_最後, string p_跨いだ配列, List<string> p_骨格配列, int p_アンカーk長)
        {
            if (p_最初.A_Is同方向 != p_最後.A_Is同方向)
            {
                return false;
            }

            var l_最終位置 = p_骨格配列[p_最初.A_配列番号].Length - p_アンカーk長;
            var l_入った位置 = p_最初.A_Is同方向 ? p_最初.A_位置 : l_最終位置 - p_最初.A_位置;
            var l_出た位置 = p_最後.A_Is同方向 ? p_最後.A_位置 : l_最終位置 - p_最後.A_位置;
            var l_触れた長さ = l_出た位置 - l_入った位置 + p_アンカーk長;
            var l_残り = l_最終位置 - l_出た位置;
            var l_Is途中から出た = Get_入口頂点(p_最初, p_骨格配列, p_アンカーk長) is not null && l_残り > l_触れた長さ;
            var l_Is途中から入った = Get_出口頂点(p_最後, p_骨格配列, p_アンカーk長) is not null && l_入った位置 > l_触れた長さ;
            if (l_出た位置 < l_入った位置 || l_触れた長さ >= C_端点に使う最小長 || (!l_Is途中から出た && !l_Is途中から入った))
            {
                return false;
            }

            var l_向き付き = Get_向き付き配列(p_骨格配列, (p_最初.A_配列番号 << 1) | (p_最初.A_Is同方向 ? 0 : 1));
            var l_後ろの長さ = Math.Min(l_残り, p_跨いだ配列.Length - p_最後.A_自分の位置 - p_アンカーk長);
            var l_手前の長さ = Math.Min(l_入った位置, p_最初.A_自分の位置);
            return (l_Is途中から出た && l_後ろの長さ > 0 && !Is一致(p_跨いだ配列, p_最後.A_自分の位置 + p_アンカーk長, l_向き付き, l_出た位置 + p_アンカーk長, l_後ろの長さ))
                || (l_Is途中から入った && l_手前の長さ > 0 && !Is一致(p_跨いだ配列, p_最初.A_自分の位置 - l_手前の長さ, l_向き付き, l_入った位置 - l_手前の長さ, l_手前の長さ));
        }

        /// <summary>
        /// 骨格配列が切り替わる箇所 i の橋渡しについて、出口側と入口側の錨の塊のそれぞれに、推定コピー数が 1 以下の当たりがあるか
        /// </summary>
        /// <param name="p_当たり">跨いだ配列の位置順に並んだ当たり</param>
        /// <param name="p_i">骨格配列が切り替わる箇所 (p_当たり[i - 1] が出口側、p_当たり[i] が入口側)</param>
        /// <param name="p_跨いだ配列"></param>
        /// <param name="p_期待コピー数">null なら判定せず true を返す</param>
        /// <returns></returns>
        private static bool Is両側に一意な錨(List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> p_当たり, int p_i, string p_跨いだ配列, Func<string, int, int>? p_期待コピー数)
        {
            if (p_期待コピー数 is null)
            {
                return true;
            }

            var l_前 = p_当たり[p_i - 1];
            var l_後 = p_当たり[p_i];
            List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> l_出口側 = [];
            for (var l_インデックス = p_i - 1; l_インデックス >= 0 && Is同じ塊(p_当たり[l_インデックス], l_前); l_インデックス--)
            {
                l_出口側.Add(p_当たり[l_インデックス]);
            }

            List<(int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向)> l_入口側 = [];
            for (var l_当たりの番号 = p_i; l_当たりの番号 < p_当たり.Count && Is同じ塊(p_当たり[l_当たりの番号], l_後); l_当たりの番号++)
            {
                l_入口側.Add(p_当たり[l_当たりの番号]);
            }

            return Has一意な錨(l_出口側, p_跨いだ配列, p_期待コピー数) && Has一意な錨(l_入口側, p_跨いだ配列, p_期待コピー数);
        }

        /// <summary>
        /// 頂点の向きで見た骨格配列
        /// </summary>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_頂点"></param>
        /// <returns></returns>
        private static string Get_向き付き配列(List<string> p_骨格配列, int p_頂点)
        {
            var l_配列 = p_骨格配列[p_頂点 >> 1];
            return (p_頂点 & 1) == 0 ? l_配列 : Util.V_逆相補_曖昧塩基あり(l_配列);
        }

        /// <summary>
        /// 跨いだ配列の区間が、骨格配列の区間と許容範囲内で一致するか
        /// </summary>
        /// <param name="p_跨いだ配列"></param>
        /// <param name="p_跨いだ側の開始"></param>
        /// <param name="p_骨格側配列"></param>
        /// <param name="p_骨格側の開始"></param>
        /// <param name="p_長さ"></param>
        /// <returns></returns>
        private static bool Is一致(string p_跨いだ配列, int p_跨いだ側の開始, string p_骨格側配列, int p_骨格側の開始, int p_長さ)
        {
            if (p_跨いだ側の開始 < 0 || p_骨格側の開始 < 0 || p_跨いだ側の開始 + p_長さ > p_跨いだ配列.Length || p_骨格側の開始 + p_長さ > p_骨格側配列.Length)
            {
                return false;
            }

            var l_許容不一致数 = (int)(p_長さ * C_末端照合の許容不一致率);
            var l_不一致数 = 0;
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                if (p_跨いだ配列[p_跨いだ側の開始 + l_位置] != p_骨格側配列[p_骨格側の開始 + l_位置] && ++l_不一致数 > l_許容不一致数)
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// その当たりが骨格配列の出口側末端かを判定し、対応する頂点を返す
        /// </summary>
        /// <param name="p_当たり"></param>
        /// <param name="p_骨格配列"></param>
        /// <param name="p_アンカーk長"></param>
        /// <returns></returns>
        private static int? Get_出口頂点((int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_当たり, List<string> p_骨格配列, int p_アンカーk長)
        {
            var l_配列長 = p_骨格配列[p_当たり.A_配列番号].Length;
            var l_末尾からの距離 = l_配列長 - p_アンカーk長 - p_当たり.A_位置;
            return p_当たり.A_Is同方向 ? l_末尾からの距離 <= C_末端とみなす長さ ? p_当たり.A_配列番号 << 1 : null : p_当たり.A_位置 <= C_末端とみなす長さ ? (p_当たり.A_配列番号 << 1) | 1 : null;
        }

        /// <summary>
        /// アンカーの当たりから、骨格側で入っていく頂点を返す
        /// </summary>
        /// <param name="p_当たり">アンカーが当たった位置と向き</param>
        /// <param name="p_骨格配列">骨格の配列</param>
        /// <param name="p_アンカーk長">アンカーの k 長</param>
        /// <returns>入口の頂点、決められなければ null</returns>
        private static int? Get_入口頂点((int A_自分の位置, int A_配列番号, int A_位置, bool A_Is同方向) p_当たり, List<string> p_骨格配列, int p_アンカーk長)
        {
            var l_配列長 = p_骨格配列[p_当たり.A_配列番号].Length;
            var l_末尾からの距離 = l_配列長 - p_アンカーk長 - p_当たり.A_位置;
            return p_当たり.A_Is同方向 ? p_当たり.A_位置 <= C_末端とみなす長さ ? p_当たり.A_配列番号 << 1 : null : l_末尾からの距離 <= C_末端とみなす長さ ? (p_当たり.A_配列番号 << 1) | 1 : null;
        }

        /// <summary>
        /// 候補の繋ぎ長 (重なりなら負)
        /// </summary>
        /// <param name="p_候補"></param>
        /// <returns></returns>
        private static int Get_繋ぎ長(橋渡し候補 p_候補)
        {
            return p_候補.A_橋渡し配列.Length - p_候補.A_重なり長;
        }

        /// <summary>
        /// 辺ごとに、候補の繋ぎ長と由来の k を書き留める
        /// </summary>
        /// <param name="p_繋ぎ長"></param>
        /// <param name="p_辺"></param>
        /// <param name="p_候補"></param>
        private static void V_登録_繋ぎ長(Dictionary<(int, int), List<(int A_長さ, int A_k長)>> p_繋ぎ長, (int, int) p_辺, 橋渡し候補 p_候補)
        {
            if (!p_繋ぎ長.TryGetValue(p_辺, out var l_一覧))
            {
                l_一覧 = [];
                p_繋ぎ長[p_辺] = l_一覧;
            }

            l_一覧.Add((Get_繋ぎ長(p_候補), p_候補.A_由来のk長));
        }

        /// <summary>
        /// 頂点の行き先だけを書き留める
        /// </summary>
        /// <param name="p_行き先"></param>
        /// <param name="p_始点"></param>
        /// <param name="p_終点"></param>
        private static void V_登録_行き先(Dictionary<int, HashSet<int>> p_行き先, int p_始点, int p_終点)
        {
            if (!p_行き先.TryGetValue(p_始点, out var l_集合))
            {
                l_集合 = [];
                p_行き先[p_始点] = l_集合;
            }

            _ = l_集合.Add(p_終点);
        }

        /// <summary>
        /// 辺を支持した k を書き留める
        /// </summary>
        /// <param name="p_支持したk">辺ごとに支持した k</param>
        /// <param name="p_辺">支持された辺</param>
        /// <param name="p_k長">支持した k</param>
        private static void V_登録_k支持(Dictionary<(int, int), HashSet<int>> p_支持したk, (int, int) p_辺, int p_k長)
        {
            if (!p_支持したk.TryGetValue(p_辺, out var l_集合))
            {
                l_集合 = [];
                p_支持したk[p_辺] = l_集合;
            }

            _ = l_集合.Add(p_k長);
        }

        /// <summary>
        /// 橋渡しの候補を、行き先と代表の両方へ書き留める
        /// </summary>
        /// <param name="p_行き先">頂点ごとの行き先</param>
        /// <param name="p_代表">辺ごとの代表となる候補</param>
        /// <param name="p_候補">書き留める候補</param>
        private static void V_登録(Dictionary<int, HashSet<int>> p_行き先, Dictionary<(int, int), 橋渡し候補> p_代表, 橋渡し候補 p_候補)
        {
            if (!p_行き先.TryGetValue(p_候補.A_始点, out var l_集合))
            {
                l_集合 = [];
                p_行き先[p_候補.A_始点] = l_集合;
            }

            _ = l_集合.Add(p_候補.A_終点);
            _ = p_代表.TryAdd((p_候補.A_始点, p_候補.A_終点), p_候補);
        }

        /// <summary>
        /// 確定した橋渡しに沿って骨格配列を連結し、書き出す<br/>鎖は、順鎖の頂点が先頭になる配列、逆鎖の頂点が先頭になる配列、残り (輪) の順に辿り始める
        /// </summary>
        /// <param name="p_出力パス"></param>
        /// <param name="p_骨格名一覧"></param>
        /// <param name="p_骨格配列">端の短い片を外した骨格配列</param>
        /// <param name="p_外した片">骨格配列ごとの、先頭と末尾から外した片 (繋がなかった端に戻す)</param>
        /// <param name="p_確定"></param>
        /// <param name="p_橋渡しの場所">橋渡しした配列の場所 (配列名, 始まり, 終わり, 始点の頂点) を足す先、要らなければ null</param>
        /// <returns>片を外したまま繋いだ端の数</returns>
        private static int V_書き出し(string p_出力パス, List<string> p_骨格名一覧, List<string> p_骨格配列, List<(string A_先頭の片, string A_末尾の片)> p_外した片, Dictionary<int, 橋渡し候補> p_確定, List<(string A_配列名, int A_開始, int A_終了, int A_始点)>? p_橋渡しの場所)
        {
            var l_使用済み = new bool[p_骨格配列.Count];
            var l_ID = 1;
            var l_片を外して繋いだ数 = 0;
            List<string> l_閉じた環 = [];
            using var l_書き込み = new FastaWriter(p_出力パス);
            List<(int A_開始, int A_終了, int A_始点)> l_場所 = [];
            foreach (var l_開始頂点を選ぶ in new Func<int, int?>[] { x => Has来訪元(p_確定, x << 1) ? null : x << 1, x => Has来訪元(p_確定, (x << 1) | 1) ? null : (x << 1) | 1, x => x << 1, })
            {
                for (var l_番号 = 0; l_番号 < p_骨格配列.Count; l_番号++)
                {
                    if (l_使用済み[l_番号] || l_開始頂点を選ぶ(l_番号) is not { } l_開始頂点)
                    {
                        continue;
                    }

                    var l_名前 = Get_名前(p_骨格名一覧, l_番号, l_ID++);
                    l_場所.Clear();
                    var (l_配列, l_繋いだ数, l_Is環) = Get_連結配列(l_開始頂点, p_骨格配列, p_外した片, p_確定, l_使用済み, l_場所);
                    if (l_Is環 && !Util.Is環状の名前(l_名前))
                    {
                        l_名前 = Get_環の名前(l_名前);
                        l_閉じた環.Add($"{l_名前} {l_配列.Length}bp");
                    }

                    l_書き込み.V_書き込み(l_名前, l_配列);
                    l_片を外して繋いだ数 += l_繋いだ数;
                    p_橋渡しの場所?.AddRange(l_場所.Select(x => (l_名前, x.A_開始, x.A_終了, x.A_始点)));
                }
            }

            if (l_閉じた環.Count > 0)
            {
                Logger.V_出力(メッセージID.まとめで輪になった配列を閉じた, l_閉じた環.Count, string.Join(C_環の区切り, l_閉じた環));
            }

            return l_片を外して繋いだ数;
        }

        /// <summary>
        /// 名前 (説明があればその手前) に環状の目印を付ける
        /// </summary>
        /// <param name="p_名前">配列の名前</param>
        /// <returns>環状の目印を付けた名前</returns>
        internal static string Get_環の名前(string p_名前)
        {
            var l_区切り = p_名前.IndexOf(' ', StringComparison.Ordinal);
            return l_区切り < 0 ? $"{p_名前}_{Consts.環状の目印}" : $"{p_名前[..l_区切り]}_{Consts.環状の目印}{p_名前[l_区切り..]}";
        }

        /// <summary>
        /// 統合後の配列に付ける名前を返す
        /// </summary>
        /// <param name="p_骨格名一覧">骨格側の名前</param>
        /// <param name="p_番号">骨格の番号</param>
        /// <param name="p_ID">通し番号</param>
        /// <returns>付ける名前</returns>
        private static string Get_名前(List<string> p_骨格名一覧, int p_番号, int p_ID)
        {
            return p_番号 < p_骨格名一覧.Count ? p_骨格名一覧[p_番号] : $"MERGED{p_ID}";
        }

        /// <summary>
        /// その頂点へ入ってくる確定辺があるか
        /// </summary>
        /// <param name="p_確定">頂点ごとに確定した橋渡し</param>
        /// <param name="p_頂点">頂点</param>
        /// <returns>入ってくる確定辺があれば true</returns>
        private static bool Has来訪元(Dictionary<int, 橋渡し候補> p_確定, int p_頂点)
        {
            return p_確定.ContainsKey(p_頂点 ^ 1);
        }

        /// <summary>
        /// 確定した橋渡しを辿って、繋がった 1 本の配列を返す<br/>繋がなかった両端には、外した片を戻す<br/>
        /// 辿った橋渡しが始まりの頂点へ同じ向きで戻って輪になったら、最後の橋渡しの重なりの分だけ始まりの配列の先頭を削り、環として返す
        /// </summary>
        /// <param name="p_開始頂点">辿り始める頂点</param>
        /// <param name="p_骨格配列">端の短い片を外した骨格配列</param>
        /// <param name="p_外した片">骨格配列ごとの、先頭と末尾から外した片</param>
        /// <param name="p_確定">頂点ごとに確定した橋渡し</param>
        /// <param name="p_使用済み">既に使った配列</param>
        /// <param name="p_橋渡しの場所">繋がった配列の中の、橋渡しした配列の場所 (始まり, 終わり, 始点の頂点) を足す先</param>
        /// <returns>繋がった配列と、片を外したまま繋いだ端の数と、輪になって環に閉じたか</returns>
        internal static (string A_配列, int A_片を外して繋いだ数, bool A_Is環) Get_連結配列(int p_開始頂点, List<string> p_骨格配列, List<(string A_先頭の片, string A_末尾の片)> p_外した片, Dictionary<int, 橋渡し候補> p_確定, bool[] p_使用済み, List<(int A_開始, int A_終了, int A_始点)> p_橋渡しの場所)
        {
            var l_結果 = new StringBuilder();
            var l_片を外して繋いだ数 = 0;
            if (!Has来訪元(p_確定, p_開始頂点))
            {
                _ = l_結果.Append(Get_入口側の片(p_外した片, p_開始頂点));
            }

            var l_頂点 = p_開始頂点;
            var l_削る長さ = 0;
            while (true)
            {
                var l_番号 = l_頂点 >> 1;
                if (p_使用済み[l_番号])
                {
                    break;
                }

                p_使用済み[l_番号] = true;
                var l_配列 = Get_向き付き配列(p_骨格配列, l_頂点);
                _ = l_結果.Append(l_配列, Math.Min(l_削る長さ, l_配列.Length), l_配列.Length - Math.Min(l_削る長さ, l_配列.Length));
                if (!p_確定.TryGetValue(l_頂点, out var l_橋渡し))
                {
                    _ = l_結果.Append(Get_出口側の片(p_外した片, l_頂点));
                    break;
                }

                l_片を外して繋いだ数 += (Get_出口側の片(p_外した片, l_頂点).Length > 0 ? 1 : 0) + (Get_入口側の片(p_外した片, l_橋渡し.A_終点).Length > 0 ? 1 : 0);
                p_橋渡しの場所.Add((l_結果.Length, l_結果.Length + l_橋渡し.A_橋渡し配列.Length, l_頂点));
                _ = l_結果.Append(l_橋渡し.A_橋渡し配列);
                l_削る長さ = l_橋渡し.A_重なり長;
                l_頂点 = l_橋渡し.A_終点;
            }

            if (l_頂点 != p_開始頂点 || p_橋渡しの場所.Count == 0)
            {
                return (l_結果.ToString(), l_片を外して繋いだ数, false);
            }

            var l_先頭を削る長さ = Math.Min(l_削る長さ, Get_向き付き配列(p_骨格配列, p_開始頂点).Length);
            _ = l_結果.Remove(0, l_先頭を削る長さ);
            for (var l_場所の番号 = 0; l_場所の番号 < p_橋渡しの場所.Count; l_場所の番号++)
            {
                var (l_開始, l_終了, l_始点) = p_橋渡しの場所[l_場所の番号];
                p_橋渡しの場所[l_場所の番号] = (l_開始 - l_先頭を削る長さ, l_終了 - l_先頭を削る長さ, l_始点);
            }

            return (l_結果.ToString(), l_片を外して繋いだ数, true);
        }

        #endregion
    }
}
