using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Cores.Evidence;
using Tsumiki.Cores.Output;
using Tsumiki.Cores.UnitigBuilding;
using Tsumiki.IO;
using Tsumiki.Models.ContigBuilding;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Reporting;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Core
{
    /// <summary>
    /// unitig を辺で結合して contig を組み立てる
    /// </summary>
    internal partial class ContigMaker
    {
        #region 定数

        /// <summary>
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

        /// <summary>
        /// 簡略化ラウンド上限
        /// </summary>
        private const int C_ラウンド数上限 = 5;

        /// <summary>
        /// 短い反復を解く対象にする unitig 長を決める、断片長分布の分位
        /// </summary>
        private const double C_解ける反復長の分位 = 0.9D;

        /// <summary>
        /// 分岐元から単一コピーの頂点を探して遡る最大頂点数
        /// </summary>
        private const int C_上流を遡る最大頂点数 = 8;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// unitig グラフから辺を選び結合を確定して、contig を FASTA へ書き出す
        /// </summary>
        /// <param name="p_contigパス">出力先の FASTA パス</param>
        /// <param name="p_優勢閾値">分岐選択で優勢とみなす正規化支持の割合</param>
        /// <param name="p_最小証拠数">分岐選択に必要な最小の証拠数</param>
        /// <param name="p_コピー数">unitig ID -&gt; 推定コピー数<br/> 先読み探索で「この unitig を何回まで通ってよいか」の予算に使う<br/> 渡さない場合はすべて 1 コピーとして扱い、先読み探索も控えめになる</param>
        /// <param name="p_バブル敗者への引き継ぎ先">渡すと、バブル除去で外れた側の経路の配列 (careful_bubble) をここへ集める<br/> 呼び出し側がマルチ k の次の k への引き継ぎに足すことを想定している</param>
        /// <param name="p_リード長">分岐選択・先読みスコアを生カウントではなく期待本数との比で測るための較正器の構築に使う<br/> 渡さない場合は生カウント方式になる</param>
        /// <param name="p_r_mer検証器">渡すと、短い反復解決の対応付けを r-mer で検証する拒否権 (ABySS RResolver 型) を課す<br/> 詳細は <see cref="UnitigGraph.V_解決_短い反復"/> を参照</param>
        /// <param name="p_GFAパス">渡すと、バブル除去・反復解決を終えたあとの unitig グラフを GFA1 形式でこのパスへ書き出す (Bandage 等のビューア向け)</param>
        /// <param name="p_引き継ぎ経路群">前段 k で確定した scaffold/contig 全体の配列 (P2: 経路の持ち越し)<br/> この k 自身の read/pair 支持だけでは分岐を決められない場合に限り、追加の判断材料として使う<br/> 全 k-mer が既にこの k に存在していて集合の持ち越しだけでは何も変わらない場合でも、 この経路投影が分岐の対応を決める効果を持つことがある</param>
        /// <param name="p_コピー数区間">観測された分散を踏まえたコピー数の妥当な範囲 (P1c)<br/> 先読み探索 (<see cref="BeamSearchExtender"/>) の反復通行予算と、短い反復の解決 (<see cref="UnitigGraph.V_解決_短い反復"/>) の 3 コピー以上の判定に使い、分岐選択の保守的な判定は引き続き点推定を使う</param>
        public void V_結合_Contig(string p_contigパス, decimal p_優勢閾値, ulong p_最小証拠数, IReadOnlyDictionary<int, int>? p_コピー数 = null, List<string>? p_バブル敗者への引き継ぎ先 = null, int? p_リード長 = null, RepeatRMerVerifier? p_r_mer検証器 = null, string? p_GFAパス = null, IReadOnlyList<string>? p_引き継ぎ経路群 = null, IReadOnlyDictionary<int, コピー数区間>? p_コピー数区間 = null)
        {
            var l_k長 = ConfigurationManager.A_実行時引数.A_k長;
            var l_重なり長 = l_k長 - 1;
            var l_unitig配列 = this._unitig配列;
            if (p_引き継ぎ経路群 is { Count: > 0 })
            {
                this.V_マッピング_引き継ぎ経路(p_引き継ぎ経路群);
            }

            var l_グラフ = UnitigGraph.Get_グラフ(l_unitig配列, this._kmer辞書, l_k長, C_曖昧kmerの番兵);
            var l_辺数 = 0;
            var l_分岐頂点数 = 0;
            for (var l_頂点 = 2; l_頂点 < l_グラフ.A_出辺.Count; l_頂点++)
            {
                l_辺数 += l_グラフ.A_出辺[l_頂点].Count;
                if (l_グラフ.A_出辺[l_頂点].Count > 1)
                {
                    l_分岐頂点数++;
                }
            }

            Logger.V_出力(メッセージID.deBruijnグラフの要約, l_辺数, l_分岐頂点数, l_グラフ.A_出辺.Count - 2);
            var (l_支持, l_ペア連結) = this.Get_辺重み(l_グラフ);
            var l_経路索引 = this.Get_経路索引();
            var l_引き継ぎ経路索引 = this._引き継ぎ経路集計.Count > 0 ? ReadPathIndex.Get_索引(this._引き継ぎ経路集計) : null;
            Logger.V_出力(メッセージID.リード経路索引の件数, l_経路索引.A_経路数, l_引き継ぎ経路索引?.A_経路数 ?? 0);
            var l_反復長の上限 = this.A_同一unitig標本.Count > 0 ? StatsUtil.Get_中央値(this.A_同一unitig標本) : l_k長 * 4;
            var l_解ける反復長の上限 = this.A_同一unitig標本.Count > 0 ? StatsUtil.Get_分位点([.. this.A_同一unitig標本.Order()], C_解ける反復長の分位) : l_k長 * 4;
            var l_基準長 = p_リード長 is { } l_リード長 ? Math.Min(l_k長, l_リード長 / 2) : l_k長;
            var l_枝長の上限 = Math.Max(10 * l_基準長, p_リード長 ?? 0);
            V_簡略化ラウンド(l_グラフ, l_unitig配列, l_支持, l_ペア連結, l_解ける反復長の上限, l_枝長の上限, p_優勢閾値, p_最小証拠数, p_r_mer検証器, p_バブル敗者への引き継ぎ先, l_経路索引, l_引き継ぎ経路索引, p_コピー数, p_コピー数区間);
            var l_リード長群 = ConfigurationManager.A_実行時引数.A_ライブラリのリード長;
            var l_較正用リード長 = l_リード長群.Count > 1 && l_リード長群.All(x => x > 0) ? l_リード長群.Min() : p_リード長;
            var l_較正器 = 証拠較正器.Get_較正器(this.A_同一unitig標本, l_較正用リード長, this._unitig長.Values.Select(x => (long)x));
            HashSet<int> l_経路で通す頂点 = [];
            var l_選択 = this.Get_辺選択(l_グラフ, l_支持, l_較正器, p_コピー数, p_優勢閾値, p_最小証拠数, Get_頂点番号キーへ変換(this._経路引き継ぎ隣接), l_経路索引, l_引き継ぎ経路索引, l_経路で通す頂点, l_反復長の上限);
            var l_結合 = Get_結合確定(l_グラフ, l_選択, p_コピー数, l_unitig配列, l_経路で通す頂点);
            var l_先読みで解決した数 = BeamSearchExtender.V_延長_先読み(l_グラフ, l_unitig配列, l_結合, l_ペア連結, p_コピー数 ?? new Dictionary<int, int>(), l_反復長の上限, p_優勢閾値, p_最小証拠数, l_較正器, p_コピー数区間, l_経路索引);
            if (l_先読みで解決した数 > 0)
            {
                Logger.V_出力(メッセージID.先読みで解決した分岐数, l_先読みで解決した数 >> 1);
            }

            if (p_GFAパス is not null)
            {
                GfaWriter.V_出力(p_GFAパス, l_unitig配列, l_グラフ, l_k長, p_コピー数);
                Logger.V_出力(メッセージID.GFA出力完了, p_GFAパス);
            }

            this.V_収集_確定辺標本(l_結合);
            this.V_walk実行してFASTA書き出し(l_グラフ, l_unitig配列, l_結合, l_重なり長, p_contigパス);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リード隣接・ペア経路から、辺選択に使う支持数 (逆鎖対称に集計) と反復解決に使うペア連結を組み立てる
        /// </summary>
        /// <param name="p_グラフ"></param>
        /// <returns></returns>
        private (Dictionary<(int, int), ulong> A_支持, Dictionary<(int, int), ulong> A_ペア連結) Get_辺重み(UnitigGraph p_グラフ)
        {
            Dictionary<(int, int), ulong> l_支持 = [];
            foreach (var ((l_始点, l_終点), l_件数) in this._リード隣接)
            {
                if (l_始点 == l_終点)
                {
                    continue;
                }

                var l_始点番号 = Get_頂点番号(l_始点);
                var l_終点番号 = Get_頂点番号(l_終点);
                l_支持[(l_始点番号, l_終点番号)] = l_支持.GetValueOrDefault((l_始点番号, l_終点番号)) + l_件数;
                l_支持[(l_終点番号 ^ 1, l_始点番号 ^ 1)] = l_支持.GetValueOrDefault((l_終点番号 ^ 1, l_始点番号 ^ 1)) + l_件数;
            }

            Dictionary<(int, int), ulong> l_ペア連結 = [];
            var l_ペア支持を足した数 = 0;
            foreach (var ((l_始点, l_終点), l_標本) in this.Get_全ライブラリのペア経路())
            {
                if (l_始点 == l_終点)
                {
                    continue;
                }

                var l_始点番号 = Get_頂点番号(l_始点);
                var l_終点番号 = Get_頂点番号(l_終点);
                var l_件数 = (ulong)l_標本.Count;
                l_支持[(l_始点番号, l_終点番号)] = l_支持.GetValueOrDefault((l_始点番号, l_終点番号)) + l_件数;
                l_支持[(l_終点番号 ^ 1, l_始点番号 ^ 1)] = l_支持.GetValueOrDefault((l_終点番号 ^ 1, l_始点番号 ^ 1)) + l_件数;
                l_ペア連結[(l_始点番号, l_終点番号)] = l_ペア連結.GetValueOrDefault((l_始点番号, l_終点番号)) + l_件数;
                l_ペア連結[(l_終点番号 ^ 1, l_始点番号 ^ 1)] = l_ペア連結.GetValueOrDefault((l_終点番号 ^ 1, l_始点番号 ^ 1)) + l_件数;
                l_ペア支持を足した数++;
            }

            Logger.V_出力(メッセージID.分岐選択の重み内訳, this._リード隣接.Count, l_ペア支持を足した数);
            return (l_支持, l_ペア連結);
        }

        /// <summary>
        /// 単純バブルを潰してから辺を選ぶ
        /// </summary>
        /// <param name="p_グラフ"></param>
        /// <param name="p_unitig配列"></param>
        /// <param name="p_支持"></param>
        /// <param name="p_ペア連結"></param>
        /// <param name="p_反復長の上限"></param>
        /// <param name="p_枝長の上限">外してよい行き止まりの枝の長さ</param>
        /// <param name="p_優勢閾値"></param>
        /// <param name="p_最小証拠数"></param>
        /// <param name="p_r_mer検証器"></param>
        /// <param name="p_バブル敗者への引き継ぎ先"></param>
        /// <param name="p_経路索引"></param>
        /// <param name="p_引き継ぎ経路索引"></param>
        /// <param name="p_コピー数">unitig ごとの推定コピー数、無ければ null</param>
        /// <param name="p_コピー数区間">unitig ごとのコピー数区間、無ければ null (短い反復の解決の 3 コピー以上の判定に使う)</param>
        private static void V_簡略化ラウンド(UnitigGraph p_グラフ, List<string> p_unitig配列, Dictionary<(int, int), ulong> p_支持, IReadOnlyDictionary<(int, int), ulong> p_ペア連結, int p_反復長の上限, int p_枝長の上限, decimal p_優勢閾値, ulong p_最小証拠数, RepeatRMerVerifier? p_r_mer検証器, List<string>? p_バブル敗者への引き継ぎ先, ReadPathIndex p_経路索引, ReadPathIndex? p_引き継ぎ経路索引, IReadOnlyDictionary<int, int>? p_コピー数, IReadOnlyDictionary<int, コピー数区間>? p_コピー数区間)
        {
            var l_除去バブル数 = 0;
            var l_解決した反復数 = 0;
            var l_外した枝数 = 0;
            for (var l_ラウンド = 1; l_ラウンド <= C_ラウンド数上限; l_ラウンド++)
            {
                var l_今回の反復数 = p_グラフ.V_解決_短い反復(p_unitig配列, p_支持, p_ペア連結, p_反復長の上限, p_優勢閾値, p_最小証拠数, p_r_mer検証器, p_経路索引, p_引き継ぎ経路索引, p_コピー数, p_コピー数区間: p_コピー数区間);
                var l_今回のバブル数 = p_グラフ.V_除去_単純バブル(p_unitig配列, p_支持, ConfigurationManager.A_実行時引数.A_k長, p_バブル敗者への引き継ぎ先, p_コピー数: p_コピー数);
                var l_今回の枝数 = p_グラフ.V_除去_行き止まり枝(p_unitig配列, p_枝長の上限);
                l_除去バブル数 += l_今回のバブル数;
                l_解決した反復数 += l_今回の反復数;
                l_外した枝数 += l_今回の枝数;
                if (l_今回のバブル数 == 0 && l_今回の反復数 == 0 && l_今回の枝数 == 0)
                {
                    Logger.V_出力(メッセージID.単純化の収束, l_ラウンド);
                    break;
                }

                if (l_ラウンド == C_ラウンド数上限)
                {
                    Logger.V_出力(メッセージID.単純化の打ち切り, C_ラウンド数上限);
                }
            }

            if (l_外した枝数 > 0)
            {
                Logger.V_出力(メッセージID.行き止まり枝の除去数, l_外した枝数);
            }

            if (l_除去バブル数 > 0)
            {
                Logger.V_出力(メッセージID.バブル除去数, l_除去バブル数);
            }

            if (p_グラフ.A_残したコピーの違いの泡の数 > 0)
            {
                Logger.V_出力(メッセージID.反復内の泡を残した数, p_グラフ.A_残したコピーの違いの泡の数);
            }

            Logger.V_出力(メッセージID.反復解決数, l_解決した反復数, p_反復長の上限);
        }

        /// <summary>
        /// 各頂点について「出て行く先」を高々 1 つに絞る
        /// </summary>
        /// <param name="p_グラフ"></param>
        /// <param name="p_支持"></param>
        /// <param name="p_較正器"></param>
        /// <param name="p_コピー数"></param>
        /// <param name="p_優勢閾値"></param>
        /// <param name="p_最小証拠数"></param>
        /// <param name="p_引き継ぎ隣接">前段 k の確定経路が跨いだ unitig の組 (P2: 経路の持ち越し)</param>
        /// <param name="p_経路索引">リードが通り抜けた unitig の並び</param>
        /// <param name="p_引き継ぎ経路索引">前段 k の確定経路が通った unitig の並び</param>
        /// <param name="p_経路で通す頂点">多コピーと推定されたが、通り抜けた並びで行き先を決めた頂点を受け取る</param>
        /// <param name="p_起点の最短長">通り抜けた並びの起点にする単一コピーの頂点に要る配列長</param>
        /// <returns></returns>
        private int[] Get_辺選択(UnitigGraph p_グラフ, Dictionary<(int, int), ulong> p_支持, 証拠較正器 p_較正器, IReadOnlyDictionary<int, int>? p_コピー数, decimal p_優勢閾値, ulong p_最小証拠数, IReadOnlyDictionary<(int, int), ulong>? p_引き継ぎ隣接 = null, ReadPathIndex? p_経路索引 = null, ReadPathIndex? p_引き継ぎ経路索引 = null, HashSet<int>? p_経路で通す頂点 = null, int p_起点の最短長 = 0)
        {
            var l_選択 = new int[p_グラフ.A_出辺.Count];
            Array.Fill(l_選択, -1);
            var l_一意な頂点数 = 0;
            var l_支持で解決した数 = 0;
            var l_引き継ぎで解決した数 = 0;
            var l_反復由来で未解決の数 = 0;
            var l_経路で解決した数 = 0;
            var l_多コピーを経路で解決した数 = 0;
            var l_引き継ぎ経路で解決した数 = 0;
            for (var l_頂点 = 2; l_頂点 < p_グラフ.A_出辺.Count; l_頂点++)
            {
                var l_出辺 = p_グラフ.A_出辺[l_頂点];
                if (l_出辺.Count == 0)
                {
                    continue;
                }

                if (l_出辺.Count == 1)
                {
                    l_選択[l_頂点] = l_出辺[0];
                    l_一意な頂点数++;
                    continue;
                }

                if (p_コピー数 is not null && p_コピー数.GetValueOrDefault(l_頂点 >> 1, 1) > 1)
                {
                    if (Get_経路で一意な行き先(p_グラフ, p_経路索引, l_頂点, this._unitig配列, p_起点の最短長, p_コピー数, p_優勢閾値, p_最小証拠数) is { } l_経路先)
                    {
                        l_選択[l_頂点] = l_経路先;
                        _ = p_経路で通す頂点?.Add(l_頂点);
                        l_経路で解決した数++;
                        l_多コピーを経路で解決した数++;
                        continue;
                    }

                    l_反復由来で未解決の数++;
                    _ = this.A_多コピー未解決の頂点.Add(l_頂点);
                    AmbiguityRecorder.V_記録(曖昧箇所の種別.反復の内側, AmbiguityRecorder.Get_場所名(l_頂点));
                    continue;
                }

                var l_始点長 = this._unitig配列[l_頂点].Length;
                var l_最良 = -1;
                var l_最良の生本数 = 0UL;
                var l_最良の正規化 = double.NegativeInfinity;
                var l_正規化合計 = 0D;
                foreach (var l_窓 in l_出辺)
                {
                    var l_件数 = p_支持.GetValueOrDefault((l_頂点, l_窓));
                    var l_終点長 = this._unitig配列[l_窓].Length;
                    var l_正規化 = p_較正器.A_Is使用可能 ? p_較正器.Get_正規化済み支持(l_件数, l_始点長, l_終点長, p_ギャップ長: 0) : l_件数;
                    l_正規化合計 += l_正規化;
                    if (l_正規化 > l_最良の正規化)
                    {
                        l_最良の正規化 = l_正規化;
                        l_最良の生本数 = l_件数;
                        l_最良 = l_窓;
                    }
                }

                if (l_最良 >= 0 && l_最良の生本数 >= p_最小証拠数 && l_正規化合計 > 0D && StatsUtil.Get_割合(l_最良の正規化, l_正規化合計) >= p_優勢閾値)
                {
                    l_選択[l_頂点] = l_最良;
                    l_支持で解決した数++;
                    continue;
                }

                if (Get_経路で一意な行き先(p_グラフ, p_経路索引, l_頂点, this._unitig配列, p_起点の最短長, p_コピー数, p_優勢閾値, p_最小証拠数) is { } l_通り抜け先)
                {
                    l_選択[l_頂点] = l_通り抜け先;
                    l_経路で解決した数++;
                    continue;
                }

                if (Get_経路で一意な行き先(p_グラフ, p_引き継ぎ経路索引, l_頂点, this._unitig配列, p_起点の最短長, p_コピー数, p_優勢閾値, 1UL) is { } l_引き継ぎ経路先)
                {
                    l_選択[l_頂点] = l_引き継ぎ経路先;
                    l_経路で解決した数++;
                    l_引き継ぎ経路で解決した数++;
                    continue;
                }

                if (p_引き継ぎ隣接 is { Count: > 0 } && Get_引き継ぎで一意な行き先(l_頂点, l_出辺, p_引き継ぎ隣接) is { } l_引き継ぎ先)
                {
                    l_選択[l_頂点] = l_引き継ぎ先;
                    l_引き継ぎで解決した数++;
                    continue;
                }

                var l_種別 = l_最良の生本数 < p_最小証拠数 ? 曖昧箇所の種別.支持なし : 曖昧箇所の種別.僅差;
                var l_場所 = AmbiguityRecorder.Get_場所名(l_頂点);
                var l_首位の支持 = l_最良の正規化 is double.NegativeInfinity ? 0D : l_最良の正規化;
                var l_次点の支持 = l_正規化合計 - (l_最良の正規化 is double.NegativeInfinity ? 0D : l_最良の正規化);
                AmbiguityRecorder.V_記録(l_種別, l_場所, l_首位の支持, l_次点の支持, (long)l_最良の生本数);
            }

            Logger.V_出力(メッセージID.辺選択の内訳, l_一意な頂点数, l_支持で解決した数, l_反復由来で未解決の数);
            if (l_引き継ぎで解決した数 > 0)
            {
                Logger.V_出力(メッセージID.経路引き継ぎで解決した数, l_引き継ぎで解決した数);
            }

            if (l_経路で解決した数 > 0)
            {
                Logger.V_出力(メッセージID.経路で解決した分岐数, l_経路で解決した数, l_多コピーを経路で解決した数, l_引き継ぎ経路で解決した数);
            }

            return l_選択;
        }

        /// <summary>
        /// 分岐元の手前にある単一コピーの頂点から分岐元を通り抜けた並びが、行き先の 1 つに偏っていればそれを返す
        /// </summary>
        /// <param name="p_グラフ"></param>
        /// <param name="p_経路索引"></param>
        /// <param name="p_分岐元"></param>
        /// <param name="p_unitig配列"></param>
        /// <param name="p_起点の最短長">起点にする単一コピーの頂点に要る配列長</param>
        /// <param name="p_コピー数"></param>
        /// <param name="p_優勢閾値"></param>
        /// <param name="p_最小証拠数"></param>
        /// <returns>決まらなければ null</returns>
        private static int? Get_経路で一意な行き先(UnitigGraph p_グラフ, ReadPathIndex? p_経路索引, int p_分岐元, IReadOnlyList<string> p_unitig配列, int p_起点の最短長, IReadOnlyDictionary<int, int>? p_コピー数, decimal p_優勢閾値, ulong p_最小証拠数)
        {
            if (p_経路索引 is null)
            {
                return null;
            }

            List<int> l_上流 = [p_分岐元];
            var l_現在 = p_分岐元;
            while (p_グラフ.Get_入次数(l_現在) == 1 && l_上流.Count <= C_上流を遡る最大頂点数)
            {
                var l_直前 = p_グラフ.A_出辺[l_現在 ^ 1][0] ^ 1;
                if (l_上流.Exists(x => (x >> 1) == (l_直前 >> 1)))
                {
                    return null;
                }

                l_上流.Insert(0, l_直前);
                if ((p_コピー数?.GetValueOrDefault(l_直前 >> 1, 1) ?? 1) <= 1 && p_unitig配列[l_直前].Length >= p_起点の最短長)
                {
                    return p_経路索引.Get_優勢な行き先(l_上流, p_グラフ.A_出辺[p_分岐元], p_優勢閾値, p_最小証拠数);
                }

                l_現在 = l_直前;
            }

            return null;
        }

        /// <summary>
        /// 符号付き unitig ID をキーに持つ隣接を、向き付き頂点番号をキーに持つ隣接へ変換する
        /// </summary>
        /// <param name="p_符号付きID隣接"><see cref="V_処理_1リード"/> が記録した、符号付き unitig ID の組をキーに持つ隣接</param>
        /// <returns>向き付き頂点番号をキーに持つ隣接</returns>
        private static Dictionary<(int, int), ulong> Get_頂点番号キーへ変換(Dictionary<(int, int), ulong> p_符号付きID隣接)
        {
            Dictionary<(int, int), ulong> l_結果 = [];
            foreach (var ((l_始点, l_終点), l_件数) in p_符号付きID隣接)
            {
                if (l_始点 == l_終点)
                {
                    continue;
                }

                var l_始点番号 = Get_頂点番号(l_始点);
                var l_終点番号 = Get_頂点番号(l_終点);
                l_結果[(l_始点番号, l_終点番号)] = l_結果.GetValueOrDefault((l_始点番号, l_終点番号)) + l_件数;
                l_結果[(l_終点番号 ^ 1, l_始点番号 ^ 1)] = l_結果.GetValueOrDefault((l_終点番号 ^ 1, l_始点番号 ^ 1)) + l_件数;
            }

            return l_結果;
        }

        /// <summary>
        /// 前段 k から引き継いだ経路が、この分岐の行き先を一意に示しているか調べる
        /// </summary>
        /// <param name="p_始点">分岐元の頂点</param>
        /// <param name="p_出辺">分岐元の候補一覧</param>
        /// <param name="p_引き継ぎ隣接">前段 k の確定経路が跨いだ unitig の組</param>
        /// <returns>一意な行き先、決められなければ null</returns>
        private static int? Get_引き継ぎで一意な行き先(int p_始点, IReadOnlyList<int> p_出辺, IReadOnlyDictionary<(int, int), ulong> p_引き継ぎ隣接)
        {
            int? l_一意な行き先 = null;
            foreach (var l_窓 in p_出辺)
            {
                if (p_引き継ぎ隣接.GetValueOrDefault((p_始点, l_窓)) == 0UL)
                {
                    continue;
                }

                if (l_一意な行き先 is not null)
                {
                    return null;
                }

                l_一意な行き先 = l_窓;
            }

            return l_一意な行き先;
        }

        /// <summary>
        /// v→w を結合してよいのは v の唯一の行き先が w で、かつ w の唯一の来訪元が v のときだけ (後者は逆鎖対称性より 選択[w^1] == v^1)
        /// </summary>
        /// <param name="p_グラフ"></param>
        /// <param name="p_選択"></param>
        /// <param name="p_コピー数"></param>
        /// <param name="p_unitig配列"></param>
        /// <param name="p_経路で通す頂点">入口が 1 本で、手前の単一コピーの頂点から通り抜けた並びで行き先を決めた頂点</param>
        /// <returns></returns>
        private static int[] Get_結合確定(UnitigGraph p_グラフ, int[] p_選択, IReadOnlyDictionary<int, int>? p_コピー数, IReadOnlyList<string> p_unitig配列, IReadOnlySet<int>? p_経路で通す頂点 = null)
        {
            var l_結合 = new int[p_グラフ.A_出辺.Count];
            Array.Fill(l_結合, -1);
            var l_結合数 = 0;
            var l_反復通り抜けで棄却した数 = 0;
            for (var l_頂点 = 2; l_頂点 < p_グラフ.A_出辺.Count; l_頂点++)
            {
                var l_終点 = p_選択[l_頂点];
                if (l_終点 < 0 || p_選択[l_終点 ^ 1] != (l_頂点 ^ 1))
                {
                    continue;
                }

                if (!p_グラフ.Is構造上一意な辺(l_頂点, l_終点) && ((!(p_経路で通す頂点?.Contains(l_頂点) ?? false) && !p_グラフ.Is通過可能(p_コピー数, l_頂点, p_unitig配列)) || !p_グラフ.Is通過可能(p_コピー数, l_終点 ^ 1, p_unitig配列)))
                {
                    l_反復通り抜けで棄却した数++;
                    continue;
                }

                l_結合[l_頂点] = l_終点;
                l_結合数++;
            }

            var l_孤立した環の数 = 0;
            foreach (var l_始点 in p_グラフ.A_自己ループ)
            {
                if (l_結合[l_始点] != -1 || p_グラフ.A_出辺[l_始点].Count != 0 || p_グラフ.Get_入次数(l_始点) != 0)
                {
                    continue;
                }

                l_結合[l_始点] = l_始点;
                l_孤立した環の数++;
            }

            if (l_孤立した環の数 > 0)
            {
                Logger.V_出力(メッセージID.孤立した環状の複製単位, l_孤立した環の数 >> 1);
            }

            if (l_反復通り抜けで棄却した数 > 0)
            {
                Logger.V_出力(メッセージID.反復通り抜けで棄却した結合数, l_反復通り抜けで棄却した数 >> 1);
            }

            Logger.V_出力(メッセージID.相互一意で残った結合数, l_結合数, l_結合数 >> 1);
            return l_結合;
        }

        /// <summary>
        /// 確定した結合を辿って contig を組み立て、FASTA へ書き出す
        /// </summary>
        /// <param name="p_グラフ">unitig グラフ</param>
        /// <param name="p_unitig配列">unitig ID 順の配列</param>
        /// <param name="p_結合">頂点ごとの結合先</param>
        /// <param name="p_重なり長">隣り合う unitig が共有する長さ</param>
        /// <param name="p_contigパス">書き出し先</param>
        private void V_walk実行してFASTA書き出し(UnitigGraph p_グラフ, List<string> p_unitig配列, int[] p_結合, int p_重なり長, string p_contigパス)
        {
            var l_unitig数 = (p_unitig配列.Count - 2) >> 1;
            var l_訪問済み = new bool[l_unitig数 + 1];
            List<string> l_contig群 = [];
            List<List<int>> l_walk順群 = [];
            List<bool> l_環状フラグ群 = [];
            for (var l_頂点 = 2; l_頂点 < p_グラフ.A_出辺.Count; l_頂点++)
            {
                if (p_結合[l_頂点 ^ 1] != -1 || l_訪問済み[l_頂点 >> 1])
                {
                    continue;
                }

                V_実行_walk(p_unitig配列, p_結合, l_訪問済み, p_重なり長, l_頂点, l_contig群, l_walk順群, l_環状フラグ群);
            }

            for (var l_頂点 = 2; l_頂点 < p_グラフ.A_出辺.Count; l_頂点 += 2)
            {
                if (l_訪問済み[l_頂点 >> 1])
                {
                    continue;
                }

                V_実行_walk(p_unitig配列, p_結合, l_訪問済み, p_重なり長, l_頂点, l_contig群, l_walk順群, l_環状フラグ群);
            }

            foreach (var l_辺 in Get_分岐の継ぎ目(p_グラフ, p_unitig配列, p_重なり長 + 1))
            {
                _ = this.A_分岐の継ぎ目.Add(l_辺);
                _ = this.A_分岐の継ぎ目.Add(Util.V_逆相補(l_辺));
            }

            using var l_書き込み = new FastaWriter(p_contigパス);
            var l_ID = 1;
            var l_総延長 = 0L;
            for (var l_contig群の番号 = 0; l_contig群の番号 < l_contig群.Count; l_contig群の番号++)
            {
                var l_contig = l_contig群[l_contig群の番号];
                var l_walk順 = l_walk順群[l_contig群の番号];
                var l_逆相補 = Util.V_逆相補(l_contig);
                var l_Is逆相補採用 = string.CompareOrdinal(l_contig, l_逆相補) > 0;
                var l_Is複製単位 = l_環状フラグ群[l_contig群の番号] && l_contig群[l_contig群の番号].Length >= Consts.環状として数える最小長;
                var l_名前 = l_Is複製単位 ? $"NODE{l_ID}_{Consts.環状の目印}" : $"NODE{l_ID}";
                var l_出力配列 = l_Is逆相補採用 ? l_逆相補 : l_contig;
                if (l_環状フラグ群[l_contig群の番号])
                {
                    l_出力配列 = Util.Get_最小回転(l_出力配列);
                }

                l_書き込み.V_書き込み(l_名前, l_出力配列);
                for (var l_窓 = 0; l_窓 < l_walk順.Count; l_窓++)
                {
                    var l_頂点番号 = l_walk順[l_窓];
                    this._unitig配置[l_頂点番号 >> 1] = new Unitig配置(l_ID, l_Is逆相補採用, l_窓, l_walk順.Count, (l_頂点番号 & 1) == 1);
                }

                l_ID++;
                l_総延長 += l_contig.Length;
            }

            Logger.V_出力(メッセージID.Contig総延長, l_総延長);
            var l_環状contig = Enumerable.Range(0, l_contig群.Count).Where(x => l_環状フラグ群[x] && l_contig群[x].Length >= Consts.環状として数える最小長).ToList();
            var l_短すぎる閉路 = Enumerable.Range(0, l_contig群.Count).Count(x => l_環状フラグ群[x] && l_contig群[x].Length < Consts.環状として数える最小長);
            if (l_短すぎる閉路 > 0)
            {
                Logger.V_出力(メッセージID.短すぎる閉路, l_短すぎる閉路, Consts.環状として数える最小長);
            }

            if (l_環状contig.Count > 0)
            {
                var l_長さ一覧 = string.Join(C_項目区切り, l_環状contig.Select(x => $"{l_contig群[x].Length}bp"));
                Logger.V_出力(メッセージID.環状Contigあり, l_環状contig.Count, l_長さ一覧);
            }
            else
            {
                Logger.V_出力(メッセージID.環状Contigなし);
            }
        }

        #endregion
    }
}
