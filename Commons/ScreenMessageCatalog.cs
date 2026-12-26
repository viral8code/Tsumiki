using System.Globalization;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Commons
{
    /// <summary>
    /// 標準の画面に出す文言を、全量の文言から絞る
    /// </summary>
    internal static class ScreenMessageCatalog
    {
        #region 定数

        /// <summary>
        /// 標準の画面には出さない文言
        /// </summary>
        private static readonly HashSet<メッセージID> C_詳細だけのID群 =
        [
            メッセージID.GFA出力完了,
            メッセージID.環状Contigなし,
            メッセージID.確定辺標本数,
            メッセージID.確定辺標本の中央値,
            メッセージID.ペア隣接候補数,
            メッセージID.同一unitigのペア向き集計,
            メッセージID.同一unitigの断片長分布,
            メッセージID.同一unitigの断片長中央値,
            メッセージID.統合できる接合点なし,
            メッセージID.反復を挟む繋ぎ目の審査,
            メッセージID.統計,
            メッセージID.統計_長さで絞り込み,
            メッセージID.kmerインデックス構築開始,
            メッセージID.kmerカットオフ適用,
            メッセージID.引き継ぎで追加したkmer数,
            メッセージID.tip除去開始,
            メッセージID.Unitig構築開始,
            メッセージID.リードのマッピング開始,
            メッセージID.Unitig結合開始,
            メッセージID.rMer検証の見送り,
            メッセージID.アンカーkmer集合の構築,
            メッセージID.内部を指したペア候補,
            メッセージID.未配置を指したペア候補,
            メッセージID.閾値後のscaffold辺,
            メッセージID.Scaffold候補辺数,
            メッセージID.Scaffold生の支持数で判定,
            メッセージID.Scaffold出力完了,
            メッセージID.Scaffold繋ぎ目の判定,
            メッセージID.多コピーのcontigを通り抜ける辺を外した,
            メッセージID.多コピーのcontigの片側を直のペアで繋いだ,
            メッセージID.インサートサイズ推定_同一unitig,
            メッセージID.インサートサイズ推定_確定辺,
            メッセージID.完全性の未達理由,
            メッセージID.単一コピー基準値,
            メッセージID.コピー数の要約,
            メッセージID.反復配列の割合,
            メッセージID.グラフ単純化の反復,
            メッセージID.タイムスタンプ,
            メッセージID.kmerヒストグラム,
            メッセージID.kmerカットオフ_谷が不明,
            メッセージID.スペクトルの谷が不明,
            メッセージID.スペクトルの谷とピーク,
            メッセージID.支持検査の開始,
            メッセージID.リード2の読込開始,
            メッセージID.リード1の読込開始,
            メッセージID.単一リードの読込開始,
            メッセージID.リードファイルのパス,
            メッセージID.リード読込完了,
            メッセージID.Contig総延長,
            メッセージID.エラー訂正_スペクトル構築,
            メッセージID.エラー訂正_訂正開始,
            メッセージID.統合前の評価,
            メッセージID.統合後の評価,
            メッセージID.補完後の評価,
            メッセージID.反復だけに錨を下ろした橋渡しの棄却,
            メッセージID.端が合わない橋渡しを競合に数えた,
            メッセージID.通り抜ける配列を競合に数えた,
            メッセージID.端の短い片を外して繋いだ,
            メッセージID.端への届きが短い繋ぎ目を見送った,
            メッセージID.継ぎ目の審査で重複した短い配列を除いた,
            メッセージID.採用結果から重複した短い配列を除いた,
            メッセージID.中間リードを削除,
            メッセージID.引き継ぎの統合開始,
            メッセージID.引き継ぎの統合進捗,
            メッセージID.引き継ぎの準備開始,
            メッセージID.引き継ぎの準備完了,
            メッセージID.SuperRead橋渡し進捗,
            メッセージID.SuperRead統計_重なり,
            メッセージID.SuperRead統計_曖昧,
            メッセージID.合成リードを再利用,
            メッセージID.救済kmerの開始,
            メッセージID.救済したkmer数,
            メッセージID.低カバレッジ架橋開始,
            メッセージID.低カバレッジ架橋結果,
            メッセージID.行き止まりの合流結果,
            メッセージID.行き止まりの延長結果,
            メッセージID.曖昧な一本道の除去,
            メッセージID.ポリッシュの索引構築,
            メッセージID.ポリッシュのマッピング開始,
            メッセージID.ポリッシュの深度中央値,
            メッセージID.ポリッシュのマッピング結果,
            メッセージID.ポリッシュの深度不足,
            メッセージID.ポリッシュで別の写しとみて止めた数,
            メッセージID.ポリッシュで票の割れた候補を書き換えた数,
        ];

        /// <summary>
        /// 0 件なら行ごと出さないだけで、文言は短くしないものと、その引数の番号
        /// </summary>
        private static readonly Dictionary<メッセージID, int> C_0件なら出さないID群 = new()
        {
            [メッセージID.端をリードで伸ばした] = 0,
            [メッセージID.端を余ったリードで伸ばした] = 0,
            [メッセージID.読み誤りの断片を除いた] = 0,
            [メッセージID.長さ不明のギャップへ置換] = 0,
            [メッセージID.消去法で繋いだ] = 1,
            [メッセージID.縦列反復の端を繋いだ] = 2,
            [メッセージID.両端が同じ反復の配列を繋いだ] = 1,
            [メッセージID.統合した接合点数] = 0,
            [メッセージID.補完した配列] = 0,
            [メッセージID.継ぎ目で切った配列を書き出した] = 0,
        };

        /// <summary>
        /// 短くした文言 (日本語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_日本語 = new()
        {
            [メッセージID.ペアで橋渡しした] = new("[PairBridge] ペアで端を繋いだ: 配列 {5} 本 → {6} 本 (挿入長 {0}、ペアで結ばれた端 {1} 組)", [], [(2, "局所組み立てで埋めた {2} 組"), (7, "N で繋いだ {7} 組"), (9, "重なりで畳んだ {9} 組")]),
            [メッセージID.票の少ない辺をペアで橋渡しした] = new("[PairBridge] 票の少ない辺も繋いだ: 配列 {6} 本 → {7} 本", [1, 2, 3], [(1, "局所組み立てで埋めた {1} 組"), (2, "重なりで畳んだ {2} 組"), (3, "N で繋いだ {3} 組")]),
            [メッセージID.リードを辿って端を繋いだ] = new("[ReadWalk] リードを辿って端を {2} 組繋いだ: 配列 {11} 本 → {12} 本", [2], [(3, "N にした {3} 塩基")]),
            [メッセージID.ロングリードの橋を決めた] = new("[LongBridge] ロングリード {0:N0} 本から端の組 {5} 組を決めた (候補 {4} 組)", [5], []),
            [メッセージID.ロングリードの橋で繋いだ] = new("[LongBridge] ロングリードの橋で繋いだ: 配列 {4} 本 → {5} 本", [], [(0, "重なり {0} 組"), (1, "グラフの経路 {1} 組"), (2, "ロングリードで選んだ道 {2} 組"), (3, "未決定 {3} 組"), (7, "環状 {7} 本")]),
            [メッセージID.継ぎ目をリードの合意で埋めた] = new("[Info] 継ぎ目 {0} 箇所をリードの合意で処理した", [1, 9], [(1, "配列で埋めた {1} 箇所"), (9, "N の列にした {9} 箇所")]),
            [メッセージID.ほかのkでNの列を埋めた] = new("[Info] N の列 {0} か所のうち {1} か所を、ほかの k の配列で埋めた", [1], []),
            [メッセージID.重なりでNの列を畳んだ] = new("[Info] N の列 {0} か所のうち {1} か所を、両脇の重なりで畳んだ", [1], []),
            [メッセージID.深い錨でNの列を繋いだ] = new("[Info] N の列 {0} か所のうち {1} か所を、深い錨とほかの k の配列で繋いだ", [1], []),
            [メッセージID.リードの道でNの列を埋めた] = new("[Info] N の列 {1} か所のうち {2} か所を、リードの k-mer の道で埋めた", [2], []),
            [メッセージID.ほかのkで差し替えた] = new("[Info] ほかの k と食い違う区間 {0} か所のうち {1} か所を差し替えた", [1], []),
            [メッセージID.縦の反復に写しを足した] = new("[Info] 縦の反復 {1} か所に写しを足した (計 {2} bp)", [1], []),
            [メッセージID.端のリードに無い形を削った] = new("[Info] 端 {1} か所でリードに無い形を削った (計 {2} bp)", [1], []),
            [メッセージID.端の重なりで繋いだ] = new("[Info] 端の重なりで {1} 組を繋いだ: 配列 {4} 本 → {5} 本", [1], []),
            [メッセージID.未確認の繋ぎ目をリードで畳んだ] = new("[Info] 未確認の繋ぎ目 {0} 箇所をリードで確かめた", [1, 2, 3], [(1, "重なりで畳んだ {1} 箇所"), (2, "リードで埋めた {2} 箇所"), (3, "長い一致で畳んだ {3} 箇所")]),
            [メッセージID.ギャップ充填統計] = new("[Info] ギャップ充填: {1} 箇所中 {0} 箇所を埋めた ({2:N0} bp)", [0], []),
            [メッセージID.局所アセンブリ統計] = new("[Info] 局所アセンブリ: 残り {1} 箇所中 {0} 箇所を埋めた ({2:N0} bp)", [0], []),
            [メッセージID.余ったリードで端を繋いだ] = new("[ReadJoin] 余ったリードも使って {2} 組を繋いだ: 配列 {3} 本 → {4} 本", [2], []),
            [メッセージID.リードで端を繋いだ] = new("[ReadJoin] リードで端を {1} 組繋いだ: 配列 {2} 本 → {3} 本", [1], []),
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer カットオフ: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer カットオフ: {0}", [], []),
        };

        /// <summary>
        /// 短くした文言 (英語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_英語 = new()
        {
            [メッセージID.ペアで橋渡しした] = new("[PairBridge] Joined ends by read pairs: {5} → {6} sequences (insert size {0}, {1} linked end pair(s))", [], [(2, "{2} filled by local assembly"), (7, "{7} joined with N"), (9, "{9} folded by overlap")]),
            [メッセージID.票の少ない辺をペアで橋渡しした] = new("[PairBridge] Also joined low-vote pairs: {6} → {7} sequences", [1, 2, 3], [(1, "{1} filled by local assembly"), (2, "{2} folded by overlap"), (3, "{3} joined with N")]),
            [メッセージID.リードを辿って端を繋いだ] = new("[ReadWalk] Joined {2} end pair(s) by walking reads: {11} → {12} sequences", [2], [(3, "{3} base(s) written as N")]),
            [メッセージID.ロングリードの橋を決めた] = new("[LongBridge] Decided {5} end pair(s) from {0:N0} long read(s) ({4} candidate(s))", [5], []),
            [メッセージID.ロングリードの橋で繋いだ] = new("[LongBridge] Joined by long-read bridges: {4} → {5} sequences", [], [(0, "{0} by overlap"), (1, "{1} by graph path"), (2, "{2} by long-read path"), (3, "{3} unresolved"), (7, "{7} circular")]),
            [メッセージID.継ぎ目をリードの合意で埋めた] = new("[Info] Processed {0} gap(s) by read consensus", [1, 9], [(1, "{1} filled"), (9, "{9} set to N runs")]),
            [メッセージID.ほかのkでNの列を埋めた] = new("[Info] Filled {1} of {0} N run(s) with sequences from other k", [1], []),
            [メッセージID.重なりでNの列を畳んだ] = new("[Info] Closed {1} of {0} N run(s) by overlapping flanks", [1], []),
            [メッセージID.深い錨でNの列を繋いだ] = new("[Info] Joined {1} of {0} N run(s) with deep anchors and other-k sequences", [1], []),
            [メッセージID.リードの道でNの列を埋めた] = new("[Info] Filled {2} of {1} N run(s) along read k-mer paths", [2], []),
            [メッセージID.ほかのkで差し替えた] = new("[Info] Replaced {1} of {0} region(s) that disagreed with other k", [1], []),
            [メッセージID.縦の反復に写しを足した] = new("[Info] Added copies to {1} tandem repeat(s) ({2} bp)", [1], []),
            [メッセージID.端のリードに無い形を削った] = new("[Info] Trimmed unsupported sequence at {1} end(s) ({2} bp)", [1], []),
            [メッセージID.端の重なりで繋いだ] = new("[Info] Joined {1} pair(s) by end overlaps: {4} → {5} sequences", [1], []),
            [メッセージID.未確認の繋ぎ目をリードで畳んだ] = new("[Info] Checked {0} unconfirmed junction(s) against reads", [1, 2, 3], [(1, "{1} folded by overlap"), (2, "{2} filled by reads"), (3, "{3} folded by a long match")]),
            [メッセージID.ギャップ充填統計] = new("[Info] Gap filling: filled {0} of {1} gap(s) ({2:N0} bp)", [0], []),
            [メッセージID.局所アセンブリ統計] = new("[Info] Local assembly: filled {0} of {1} remaining gap(s) ({2:N0} bp)", [0], []),
            [メッセージID.余ったリードで端を繋いだ] = new("[ReadJoin] Joined {2} pair(s) using leftover reads too: {3} → {4} sequences", [2], []),
            [メッセージID.リードで端を繋いだ] = new("[ReadJoin] Joined {1} end pair(s) with reads: {2} → {3} sequences", [1], []),
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer cutoff: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer cutoff: {0}", [], []),
        };

        /// <summary>
        /// 短くした文言 (中国語)
        /// </summary>
        private static readonly Dictionary<メッセージID, 画面の文言> C_辞書_中国語 = new()
        {
            [メッセージID.ペアで橋渡しした] = new("[PairBridge] 用读对连接端点: 序列 {5} 条 → {6} 条 (插入片段长度 {0}，读对相连的端对 {1} 组)", [], [(2, "局部组装填补 {2} 组"), (7, "用 N 连接 {7} 组"), (9, "按重叠折叠 {9} 组")]),
            [メッセージID.票の少ない辺をペアで橋渡しした] = new("[PairBridge] 另外连接了低票端对: 序列 {6} 条 → {7} 条", [1, 2, 3], [(1, "局部组装填补 {1} 组"), (2, "按重叠折叠 {2} 组"), (3, "用 N 连接 {3} 组")]),
            [メッセージID.リードを辿って端を繋いだ] = new("[ReadWalk] 沿读段连接端点 {2} 组: 序列 {11} 条 → {12} 条", [2], [(3, "记为 N 的碱基 {3} 个")]),
            [メッセージID.ロングリードの橋を決めた] = new("[LongBridge] 由 {0:N0} 条长读段确定端对 {5} 组 (候选 {4} 组)", [5], []),
            [メッセージID.ロングリードの橋で繋いだ] = new("[LongBridge] 用长读段桥连接: 序列 {4} 条 → {5} 条", [], [(0, "按重叠 {0} 组"), (1, "图中路径 {1} 组"), (2, "长读段选择的路径 {2} 组"), (3, "未确定 {3} 组"), (7, "环状 {7} 条")]),
            [メッセージID.継ぎ目をリードの合意で埋めた] = new("[Info] 按读段共识处理了 {0} 处接缝", [1, 9], [(1, "填补 {1} 处"), (9, "记为 N 串 {9} 处")]),
            [メッセージID.ほかのkでNの列を埋めた] = new("[Info] 用其他 k 的序列填补了 {0} 处 N 串中的 {1} 处", [1], []),
            [メッセージID.重なりでNの列を畳んだ] = new("[Info] 按两侧重叠消除了 {0} 处 N 串中的 {1} 处", [1], []),
            [メッセージID.深い錨でNの列を繋いだ] = new("[Info] 用高深度锚点和其他 k 的序列连接了 {0} 处 N 串中的 {1} 处", [1], []),
            [メッセージID.リードの道でNの列を埋めた] = new("[Info] 沿读段 k-mer 路径填补了 {1} 处 N 串中的 {2} 处", [2], []),
            [メッセージID.ほかのkで差し替えた] = new("[Info] 与其他 k 不一致的区间 {0} 处中替换了 {1} 处", [1], []),
            [メッセージID.縦の反復に写しを足した] = new("[Info] 为 {1} 处串联重复补充了拷贝 (共 {2} bp)", [1], []),
            [メッセージID.端のリードに無い形を削った] = new("[Info] 在 {1} 个端点删去读段中没有的序列 (共 {2} bp)", [1], []),
            [メッセージID.端の重なりで繋いだ] = new("[Info] 按端点重叠连接 {1} 组: 序列 {4} 条 → {5} 条", [1], []),
            [メッセージID.未確認の繋ぎ目をリードで畳んだ] = new("[Info] 用读段核对了 {0} 处未确认接缝", [1, 2, 3], [(1, "按重叠折叠 {1} 处"), (2, "用读段填补 {2} 处"), (3, "按长匹配折叠 {3} 处")]),
            [メッセージID.ギャップ充填統計] = new("[Info] 缺口填补: {1} 处中填补 {0} 处 ({2:N0} bp)", [0], []),
            [メッセージID.局所アセンブリ統計] = new("[Info] 局部组装: 剩余 {1} 处中填补 {0} 处 ({2:N0} bp)", [0], []),
            [メッセージID.余ったリードで端を繋いだ] = new("[ReadJoin] 加用剩余读段连接 {2} 组: 序列 {3} 条 → {4} 条", [2], []),
            [メッセージID.リードで端を繋いだ] = new("[ReadJoin] 用读段连接端点 {1} 组: 序列 {2} 条 → {3} 条", [1], []),
            [メッセージID.kmerカットオフ_混合モデル] = new("[Info] k-mer 截断值: {0}", [], []),
            [メッセージID.kmerカットオフ_スペクトル] = new("[Info] k-mer 截断值: {0}", [], []),
        };

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 標準の画面に出す文を返す
        /// </summary>
        /// <param name="p_言語"></param>
        /// <param name="p_ID"></param>
        /// <param name="p_引数">全量の文言に差し込んだ引数</param>
        /// <param name="p_全文">全量の文言</param>
        /// <returns>画面に出さないなら null</returns>
        public static string? Get_画面の文(言語 p_言語, メッセージID p_ID, object?[] p_引数, string p_全文)
        {
            if (C_詳細だけのID群.Contains(p_ID))
            {
                return null;
            }

            if (C_0件なら出さないID群.TryGetValue(p_ID, out var l_番号))
            {
                return Is零(p_引数[l_番号]) ? null : p_全文;
            }

            var l_辞書 = p_言語 switch
            {
                言語.英語 => C_辞書_英語,
                言語.中国語 => C_辞書_中国語,
                _ => C_辞書_日本語,
            };
            if (!l_辞書.TryGetValue(p_ID, out var l_文言))
            {
                return p_全文;
            }

            if (l_文言.A_主な引数群.Length > 0 && l_文言.A_主な引数群.All(x => Is零(p_引数[x])))
            {
                return null;
            }

            var l_見出し = string.Format(CultureInfo.InvariantCulture, l_文言.A_見出し, p_引数);
            var l_内訳 = l_文言.A_内訳群
                .Where(x => !Is零(p_引数[x.A_引数]))
                .Select(x => string.Format(CultureInfo.InvariantCulture, x.A_書式, p_引数))
                .ToList();
            var l_区切り = p_言語 switch
            {
                言語.英語 => Consts.画面の内訳の区切り.英語,
                言語.中国語 => Consts.画面の内訳の区切り.中国語,
                _ => Consts.画面の内訳の区切り.日本語,
            };
            return l_内訳.Count == 0 ? l_見出し : l_見出し + Environment.NewLine + Consts.画面の内訳の字下げ + string.Join(l_区切り, l_内訳);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 件数の引数が 0 か
        /// </summary>
        /// <param name="p_引数"></param>
        /// <returns></returns>
        private static bool Is零(object? p_引数)
        {
            return Convert.ToString(p_引数, CultureInfo.InvariantCulture) == "0";
        }

        #endregion
    }
}
