using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.IO;
using Tsumiki.Models.Evidence;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Reporting;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// GapFiller が埋められなかった scaffold のギャップを、局所アセンブリ (MEGAHIT/IDBA の localasm 型) で埋める
    /// </summary>
    internal static class LocalAssembler
    {
        #region 定数

        /// <summary>
        /// ギャップの両端からアンカーとして使う長さ
        /// </summary>
        private const int C_アンカー長 = 300;

        /// <summary>
        /// 1 ギャップに集める局所リードの上限
        /// </summary>
        private const int C_局所リード数の上限 = 4_000;

        /// <summary>
        /// 並列に照合するペアの 1 まとまりの数
        /// </summary>
        private const int C_照合のバッチサイズ = 16_384;

        /// <summary>
        /// 局所リードの reservoir sampling に使う乱数の種
        /// </summary>
        private const int C_局所リード選択の乱数種 = 20_260_914;

        /// <summary>
        /// 種のふるいを、k-mer の種類数の何倍の種が入る大きさにするか (リード 1 本で 100 回以上引くので、誤って残る割合を下げる)
        /// </summary>
        private const int C_種のふるいの余裕 = 3;

        /// <summary>
        /// 近傍 thread 拡張回収の reservoir sampling に使う乱数のシード値
        /// </summary>
        private const int C_近傍拡張の乱数シード値 = 20_260_915;

        /// <summary>
        /// 種の長さの下限 (これより短いと、無関係なリードが種に偶然当たりやすい)
        /// </summary>
        private const int C_種長の下限 = 17;

        /// <summary>
        /// 種の長さの上限 (64 bit に詰める)
        /// </summary>
        private const int C_種長の上限 = 31;

        /// <summary>
        /// 詰めたリードをスタックに置く語数の上限 (1 語に 32 塩基)
        /// </summary>
        private const int C_スタックに置く語数の上限 = 64;

        /// <summary>
        /// gap ごとの k-mer の集合を並列に作るとき、1 スレッドあたり 1 度に抱える gap の数
        /// </summary>
        private const int C_スレッドごとにまとめるgapの数 = 2;

        /// <summary>
        /// どのギャップにも当たらなかったことを表す空の集合 (リードごとに作らないために共有する)
        /// </summary>
        private static readonly IReadOnlySet<int> C_一致なし = new HashSet<int>();

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 残ったギャップを、その両端に付いたリードだけで組み直して埋める
        /// </summary>
        /// <param name="p_scaffoldパス">対象の scaffold のパス</param>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>局所アセンブリの集計</returns>
        public static 局所アセンブリ統計 V_充填_ギャップ(string p_scaffoldパス, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_k長)
        {
            using var l_計測 = new StageTimer($"local-assembly k={p_k長}");
            var l_scaffold群 = FastaReader.Get_全エントリ(p_scaffoldパス);
            var l_ギャップ一覧 = Get_対象ギャップ一覧(l_scaffold群, p_k長);
            if (l_ギャップ一覧.Count == 0)
            {
                return new 局所アセンブリ統計(0, 0, 0, 0, 0, 0);
            }

            var l_アンカー索引 = Get_アンカー索引(l_ギャップ一覧, p_k長);
            var l_種長 = Get_種長(p_k長);
            var l_種のふるい = Get_種のふるい(l_ギャップ一覧.SelectMany(static x => new[] { x.A_左アンカー, x.A_右アンカー }), l_アンカー索引.A_キー数, l_種長);
            var l_局所リード = Get_局所リード(l_アンカー索引, p_ライブラリ群, p_k長, l_ギャップ一覧.Count, l_種のふるい, l_種長);
            var l_結果 = new string?[l_ギャップ一覧.Count];
            var l_判定群 = new ギャップ充填判定?[l_ギャップ一覧.Count];
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            _ = Parallel.For(0, l_ギャップ一覧.Count, l_並列設定, g =>
            {
                if (l_局所リード[g].Count == 0)
                {
                    return;
                }

                l_結果[g] = Get_適応kの局所結果(l_ギャップ一覧[g], l_局所リード[g], p_k長, out var l_判定);
                l_判定群[g] = l_判定;
            });
            var l_未解決gap = Enumerable.Range(0, l_ギャップ一覧.Count).Where(g => l_結果[g] is null && l_局所リード[g].Count > 0).ToList();
            if (l_未解決gap.Count > 0)
            {
                V_拡張回収_近傍thread(l_未解決gap, l_局所リード, p_ライブラリ群, p_k長);
                _ = Parallel.ForEach(l_未解決gap, l_並列設定, g =>
                {
                    l_結果[g] = Get_適応kの局所結果(l_ギャップ一覧[g], l_局所リード[g], p_k長, out var l_判定);
                    l_判定群[g] = l_判定;
                });
            }

            var l_埋めた数 = 0;
            var l_埋めた塩基数 = 0;
            var l_リード無し数 = 0;
            var l_一意でない数 = 0;
            var l_到達不能数 = 0;
            for (var l_ギャップ一覧の番号 = 0; l_ギャップ一覧の番号 < l_ギャップ一覧.Count; l_ギャップ一覧の番号++)
            {
                if (l_結果[l_ギャップ一覧の番号] is { } l_埋め)
                {
                    l_埋めた数++;
                    l_埋めた塩基数 += l_埋め.Length;
                    continue;
                }

                var l_ギャップ = l_ギャップ一覧[l_ギャップ一覧の番号];
                var l_場所 = $"scaffold{l_ギャップ.A_足場番号}:{l_ギャップ.A_開始}-{l_ギャップ.A_開始 + l_ギャップ.A_長さ}";
                var l_安定ID = AmbiguityRecorder.Get_安定ID(l_ギャップ.A_左アンカー, l_ギャップ.A_右アンカー);
                if (l_判定群[l_ギャップ一覧の番号] is not { } l_判定)
                {
                    l_リード無し数++;
                    AmbiguityRecorder.V_記録(曖昧箇所の種別.リード無し, l_場所, p_安定ID: l_安定ID);
                }
                else if (l_判定 == ギャップ充填判定.一意でない)
                {
                    l_一意でない数++;
                    AmbiguityRecorder.V_記録(曖昧箇所の種別.経路が一意でない, l_場所, p_安定ID: l_安定ID);
                }
                else
                {
                    l_到達不能数++;
                    AmbiguityRecorder.V_記録(l_判定 == ギャップ充填判定.探索打切り ? 曖昧箇所の種別.探索打切り : 曖昧箇所の種別.到達不能, l_場所, p_安定ID: l_安定ID);
                }
            }

            V_書き戻し(p_scaffoldパス, l_scaffold群, l_ギャップ一覧, l_結果);
            return new 局所アセンブリ統計(l_ギャップ一覧.Count, l_埋めた数, l_埋めた塩基数, l_リード無し数, l_一意でない数, l_到達不能数);
        }

        /// <summary>
        /// 局所アセンブリの結果をログへ出力する
        /// </summary>
        /// <param name="p_統計">局所アセンブリの結果</param>
        public static void V_出力_統計(局所アセンブリ統計 p_統計)
        {
            if (p_統計.A_対象ギャップ数 == 0)
            {
                Logger.V_出力(メッセージID.局所アセンブリ_対象なし);
                return;
            }

            Logger.V_出力(メッセージID.局所アセンブリ統計, p_統計.A_埋めたギャップ数, p_統計.A_対象ギャップ数, p_統計.A_埋めた塩基数, p_統計.A_局所リードが集まらなかった数, p_統計.A_一意に定まらなかった数, p_統計.A_到達できなかった数);
        }

        /// <summary>
        /// 指定した文脈長で局所グラフの一意な充填配列を求める
        /// </summary>
        /// <param name="p_ギャップ">充填対象</param>
        /// <param name="p_局所リード">局所に集めたリード</param>
        /// <param name="p_k長">文脈長</param>
        /// <param name="p_判定">探索の結果</param>
        /// <returns>一意な充填配列、未確定なら null</returns>
        public static string? Get_固定kの局所結果(局所ギャップ p_ギャップ, List<読取証拠> p_局所リード, int p_k長, out ギャップ充填判定 p_判定, int p_長さの余裕幅 = Consts.ギャップ充填の長さの余裕幅)
        {
            if (p_ギャップ.A_左アンカー.Length < p_k長 || p_ギャップ.A_右アンカー.Length < p_k長)
            {
                p_判定 = ギャップ充填判定.到達不能;
                return null;
            }

            var l_集合 = new LocalKmerSet(p_k長);
            l_集合.V_登録_配列(p_ギャップ.A_左アンカー);
            l_集合.V_登録_配列(p_ギャップ.A_右アンカー);
            foreach (var l_証拠 in p_局所リード)
            {
                l_集合.V_登録_配列(l_証拠.A_配列);
            }

            var l_左のkmer = Get_kmerバイト列(p_ギャップ.A_左アンカー, p_ギャップ.A_左アンカー.Length - p_k長, p_k長);
            var l_目標kmer = Get_kmerバイト列(p_ギャップ.A_右アンカー, 0, p_k長);
            if (l_左のkmer is null || l_目標kmer is null)
            {
                p_判定 = ギャップ充填判定.到達不能;
                return null;
            }

            var l_最小長 = Math.Max(0, p_ギャップ.A_長さ - p_長さの余裕幅);
            var l_最大長 = p_ギャップ.A_長さ + p_長さの余裕幅;
            (var l_経路, p_判定) = ConstrainedPathFinder.Get_経路(l_左のkmer, l_目標kmer, l_最小長, l_最大長, l_集合, p_k長);
            return l_経路;
        }

        /// <summary>
        /// リードがアンカーと短い完全一致キーを共有するか調べる
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種のふるい">アンカーの正準キー集合</param>
        /// <param name="p_種長">キーの長さ</param>
        /// <returns>候補になれば true</returns>
        public static bool Has種一致(string p_リード, HashSet<ulong> p_種集合, int p_種長)
        {
            var l_窓 = new RollingKmer(p_種長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー) && p_種集合.Contains((ulong)l_キー.A_下位))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 1 ギャップぶんのミニアセンブリ
        /// </summary>
        /// <param name="p_ギャップ"></param>
        /// <param name="p_局所リード"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_判定"></param>
        /// <returns></returns>
        public static string? Get_適応kの局所結果(局所ギャップ p_ギャップ, List<読取証拠> p_局所リード, int p_k長, out ギャップ充填判定 p_判定, int p_長さの余裕幅 = Consts.ギャップ充填の長さの余裕幅)
        {
            var l_異なるリード = p_局所リード.DistinctBy(x => x.A_配列, StringComparer.Ordinal).ToList();
            var l_経路 = Get_固定kの局所結果(p_ギャップ, l_異なるリード, p_k長, out p_判定, p_長さの余裕幅);
            if (l_経路 is not null && Has経路支持(p_ギャップ, l_経路, l_異なるリード, p_k長))
            {
                return l_経路;
            }

            string? l_一致した経路 = null;
            var l_候補k = p_判定 == ギャップ充填判定.到達不能 ? Get_低k候補(p_k長) : [p_k長 + 10, p_k長 + 20];
            var l_競合あり = false;
            foreach (var l_局所k in l_候補k)
            {
                if (l_異なるリード.Count(x => x.A_配列.Length >= l_局所k + 1) < 2)
                {
                    continue;
                }

                var l_候補 = Get_固定kの局所結果(p_ギャップ, l_異なるリード, l_局所k, out var l_局所判定, p_長さの余裕幅);
                if (l_局所判定 == ギャップ充填判定.一意でない)
                {
                    l_競合あり = true;
                    continue;
                }

                if (l_候補 is null)
                {
                    continue;
                }

                if (!Has経路支持(p_ギャップ, l_候補, l_異なるリード, l_局所k))
                {
                    continue;
                }

                if (l_一致した経路 is not null && l_一致した経路 != l_候補)
                {
                    p_判定 = ギャップ充填判定.一意でない;
                    return null;
                }

                l_一致した経路 = l_候補;
            }

            if (l_一致した経路 is not null)
            {
                p_判定 = ギャップ充填判定.充填済み;
                return l_一致した経路;
            }

            p_判定 = l_競合あり ? ギャップ充填判定.一意でない : ギャップ充填判定.到達不能;
            return null;
        }

        /// <summary>
        /// 大きい k から順に固定の k で探し、一意で、経路の支持がある最初の充填配列を求める<br/>
        /// k より長いリードが 2 本に満たない k は飛ばす
        /// </summary>
        /// <param name="p_ギャップ">充填対象</param>
        /// <param name="p_局所リード">局所に集めたリード</param>
        /// <param name="p_k長群">試す k 長 (大きい順)</param>
        /// <param name="p_判定">探索の結果 (埋まらず、一意でない k があれば一意でない、ほかは到達不能)</param>
        /// <param name="p_長さの余裕幅">見込みの長さから外れてよい幅</param>
        /// <returns>充填配列、どの k でも決まらなければ null</returns>
        public static string? Get_大きいkからの局所結果(局所ギャップ p_ギャップ, IEnumerable<読取証拠> p_局所リード, IReadOnlyList<int> p_k長群, out ギャップ充填判定 p_判定, int p_長さの余裕幅 = Consts.ギャップ充填の長さの余裕幅)
        {
            var l_異なるリード = p_局所リード.DistinctBy(static x => x.A_配列, StringComparer.Ordinal).ToList();
            p_判定 = ギャップ充填判定.到達不能;
            foreach (var l_k長 in p_k長群.Where(k => l_異なるリード.Count(x => x.A_配列.Length > k) >= 2))
            {
                var l_経路 = Get_固定kの局所結果(p_ギャップ, l_異なるリード, l_k長, out var l_kの判定, p_長さの余裕幅);
                if (l_経路 is not null && Has経路支持(p_ギャップ, l_経路, l_異なるリード, l_k長))
                {
                    p_判定 = ギャップ充填判定.充填済み;
                    return l_経路;
                }

                if (l_kの判定 == ギャップ充填判定.一意でない)
                {
                    p_判定 = ギャップ充填判定.一意でない;
                }
            }

            return null;
        }

        /// <summary>
        /// 種の長さを決める (k の半分にして、ふるいを引く間隔を空ける)
        /// </summary>
        /// <param name="p_k長">探す k-mer の長さ</param>
        /// <returns>種の長さ (k 以下)</returns>
        public static int Get_種長(int p_k長)
        {
            return Math.Min(p_k長, Math.Clamp(p_k長 / 2, C_種長の下限, C_種長の上限));
        }

        /// <summary>
        /// リードの種のいずれかが、ふるいに残るか (k-mer が一致すれば、その中に続けて入る種のどれか 1 つに必ず当たる間隔で引く)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種のふるい">探す k-mer の種をすべて入れたふるい</param>
        /// <param name="p_種長">種の長さ (32 以下、k 以下)</param>
        /// <param name="p_k長">探す k-mer の長さ</param>
        /// <returns>一致する k-mer があれば必ず true (無くても true になることがある)</returns>
        public static bool Has種の候補(string p_リード, ブルームフィルタ p_種のふるい, int p_種長, int p_k長)
        {
            if (!塩基の詰め込み.Is詰められる(p_リード))
            {
                return Has種の候補_曖昧塩基あり(p_リード, p_種のふるい, p_種長, p_k長);
            }

            var l_間隔 = p_k長 - p_種長 + 1;
            var l_語数 = 塩基の詰め込み.Get_語数(p_リード.Length);
            var l_詰め = l_語数 <= C_スタックに置く語数の上限 ? stackalloc ulong[l_語数] : new ulong[l_語数];
            塩基の詰め込み.V_詰める(p_リード, l_詰め);
            for (var l_種の位置 = l_間隔 - 1; l_種の位置 + p_種長 <= p_リード.Length; l_種の位置 += l_間隔)
            {
                var l_順 = 塩基の詰め込み.Get_語(l_詰め, l_種の位置) >> (64 - (2 * p_種長));
                if (p_種のふるい.Has候補(ブルームフィルタ.Get_混合(Math.Min(l_順, TrustedKmerIndex.Get_逆相補_小(l_順, p_種長)))))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 高 k で非連結だった局所グラフを救済する低 k 候補
        /// </summary>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        public static IReadOnlyList<int> Get_低k候補(int p_k長)
        {
            return [..new[]
            {
                p_k長 - 10,
                p_k長 - 16,
                27,
                21
            }.Where(x => x >= 15 && x < p_k長).Distinct().OrderByDescending(x => x)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 曖昧塩基を含むリードの種を 1 塩基ずつ転がして調べ、いずれかがふるいに残るかを返す
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種のふるい">探す k-mer の種をすべて入れたふるい</param>
        /// <param name="p_種長">種の長さ</param>
        /// <param name="p_k長">探す k-mer の長さ</param>
        /// <returns></returns>
        private static bool Has種の候補_曖昧塩基あり(string p_リード, ブルームフィルタ p_種のふるい, int p_種長, int p_k長)
        {
            var l_間隔 = p_k長 - p_種長 + 1;
            var l_窓 = new SmallRollingKmer(p_種長);
            var l_読み終え = 0;
            for (var l_種の位置 = l_間隔 - 1; l_種の位置 + p_種長 <= p_リード.Length; l_種の位置 += l_間隔)
            {
                if (l_種の位置 > l_読み終え)
                {
                    l_窓 = new SmallRollingKmer(p_種長);
                    l_読み終え = l_種の位置;
                }

                var l_Is揃い = false;
                var l_キー = 0UL;
                for (; l_読み終え < l_種の位置 + p_種長; l_読み終え++)
                {
                    l_Is揃い = l_窓.Is成功_追加(p_リード[l_読み終え], out l_キー);
                }

                if (l_Is揃い && p_種のふるい.Has候補(ブルームフィルタ.Get_混合(l_キー)))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 埋める対象になるギャップを集めて返す
        /// </summary>
        /// <param name="p_scaffold群">対象の scaffold</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>対象のギャップ</returns>
        private static List<局所ギャップ> Get_対象ギャップ一覧(List<(string A_ID, string A_配列)> p_scaffold群, int p_k長)
        {
            List<局所ギャップ> l_結果 = [];
            for (var l_scaffold群の番号 = 0; l_scaffold群の番号 < p_scaffold群.Count; l_scaffold群の番号++)
            {
                var l_配列 = p_scaffold群[l_scaffold群の番号].A_配列;
                var l_i = 0;
                while (l_i < l_配列.Length)
                {
                    if (!Util.Isギャップ文字(l_配列[l_i]))
                    {
                        l_i++;
                        continue;
                    }

                    var l_開始 = l_i;
                    l_i = Util.Get_ギャップの終わり(l_配列, l_i);
                    var l_長さ = l_i - l_開始;
                    if (l_長さ <= Consts.ギャップ充填のギャップ長上限 && l_開始 >= p_k長 && l_i + p_k長 <= l_配列.Length)
                    {
                        var l_左長 = Math.Min(C_アンカー長, l_開始);
                        var l_右長 = Math.Min(C_アンカー長, l_配列.Length - l_i);
                        l_結果.Add(new 局所ギャップ(l_scaffold群の番号, l_開始, l_長さ, l_配列.Substring(l_開始 - l_左長, l_左長), l_配列.Substring(l_i, l_右長)));
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 配列の種を入れたふるいを作る
        /// </summary>
        /// <param name="p_配列群">種を取る配列</param>
        /// <param name="p_kmer数">同じ配列の k-mer の種類数、種の種類数の目安に使う</param>
        /// <param name="p_種長">種の長さ (32 以下)</param>
        /// <returns></returns>
        private static ブルームフィルタ Get_種のふるい(IEnumerable<string> p_配列群, int p_kmer数, int p_種長)
        {
            var l_集合 = new LocalKmerSet(p_種長);
            foreach (var l_配列 in p_配列群)
            {
                l_集合.V_登録_配列(l_配列);
            }

            var l_ふるい = new ブルームフィルタ((long)p_kmer数 * C_種のふるいの余裕);
            V_入れる_種(l_ふるい, l_集合, p_種長);
            return l_ふるい;
        }

        /// <summary>
        /// 集合の種をふるいに入れる
        /// </summary>
        /// <param name="p_ふるい">入れる先</param>
        /// <param name="p_集合">種の集合</param>
        /// <param name="p_種長">種の長さ (32 以下)</param>
        private static void V_入れる_種(ブルームフィルタ p_ふるい, LocalKmerSet p_集合, int p_種長)
        {
            for (var l_番号 = 0; l_番号 < p_集合.A_種類数; l_番号++)
            {
                p_ふるい.V_追加(ブルームフィルタ.Get_混合(p_集合.Get_鍵(l_番号)[0] >> (64 - (2 * p_種長))));
            }
        }

        /// <summary>
        /// gap ごとの局所リードの k-mer の集合を、いくつかの gap の分ずつ並列に作り、gap の順に処理へ渡す
        /// </summary>
        /// <param name="p_対象gap">対象の gap 番号一覧 (p_局所リード のインデックス)</param>
        /// <param name="p_局所リード">gap ごとの局所リード</param>
        /// <param name="p_k長">集合の k 長</param>
        /// <param name="p_処理">集合と、対象の中の番号を受け取る処理</param>
        private static void V_集合ごと(List<int> p_対象gap, List<読取証拠>[] p_局所リード, int p_k長, Action<LocalKmerSet, int> p_処理)
        {
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_束 = new LocalKmerSet?[l_スレッド数 * C_スレッドごとにまとめるgapの数];
            for (var l_先頭 = 0; l_先頭 < p_対象gap.Count; l_先頭 += l_束.Length)
            {
                var l_数 = Math.Min(l_束.Length, p_対象gap.Count - l_先頭);
                _ = Parallel.For(0, l_数, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, i =>
                {
                    var l_集合 = new LocalKmerSet(p_k長);
                    p_局所リード[p_対象gap[l_先頭 + i]].ForEach(x => l_集合.V_登録_配列(x.A_配列));
                    l_束[i] = l_集合;
                });
                for (var l_番目 = 0; l_番目 < l_数; l_番目++)
                {
                    p_処理(l_束[l_番目]!, l_先頭 + l_番目);
                    l_束[l_番目] = null;
                }
            }
        }

        /// <summary>
        /// 全ギャップの左右アンカーから k-mer 索引を作る
        /// </summary>
        /// <param name="p_ギャップ一覧"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static ギャップkmer索引 Get_アンカー索引(List<局所ギャップ> p_ギャップ一覧, int p_k長)
        {
            var l_索引 = new ギャップkmer索引(p_k長);
            for (var l_ギャップ = 0; l_ギャップ < p_ギャップ一覧.Count; l_ギャップ++)
            {
                l_索引.V_登録_配列(p_ギャップ一覧[l_ギャップ].A_左アンカー, l_ギャップ);
                l_索引.V_登録_配列(p_ギャップ一覧[l_ギャップ].A_右アンカー, l_ギャップ);
            }

            return l_索引;
        }

        /// <summary>
        /// 生リードを 1 回走査し、アンカーに触れたリードをギャップごとに集める
        /// </summary>
        /// <param name="p_アンカー索引"></param>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_k長"></param>
        /// <param name="p_ギャップ数"></param>
        /// <param name="p_種のふるい">アンカー内の短い正準キー</param>
        /// <param name="p_種長">種の長さ</param>
        /// <returns></returns>
        private static List<読取証拠>[] Get_局所リード(ギャップkmer索引 p_アンカー索引, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_k長, int p_ギャップ数, ブルームフィルタ p_種のふるい, int p_種長)
        {
            var l_局所リード = new List<読取証拠>[p_ギャップ数];
            for (var l_ギャップ = 0; l_ギャップ < p_ギャップ数; l_ギャップ++)
            {
                l_局所リード[l_ギャップ] = [];
            }

            var l_遭遇数 = new int[p_ギャップ数];
            var l_乱数 = new Random(C_局所リード選択の乱数種);
            foreach (var (l_順リードのパス, l_逆リードのパス) in p_ライブラリ群)
            {
                if (!string.IsNullOrWhiteSpace(l_順リードのパス) && !string.IsNullOrWhiteSpace(l_逆リードのパス) && 中間データ置き場.Is存在(l_順リードのパス) && 中間データ置き場.Is存在(l_逆リードのパス))
                {
                    foreach (var (l_ID1, l_基準配列, l_一致1, l_ID2, l_比較配列, l_一致2) in Get_照合済みペア列(l_順リードのパス, l_逆リードのパス, p_アンカー索引, p_k長, p_種のふるい, p_種長))
                    {
                        if (l_一致1.Count == 0 && l_一致2.Count == 0)
                        {
                            continue;
                        }

                        var l_pairID1 = Util.Get_ペア共通ID(l_ID1);
                        var l_pairID2 = Util.Get_ペア共通ID(l_ID2);
                        if (!Util.Isペアの名前(l_ID1, l_ID2))
                        {
                            V_追加_局所リード(l_局所リード, l_遭遇数, l_乱数, l_一致1, new 読取証拠(l_基準配列, string.Empty));
                            V_追加_局所リード(l_局所リード, l_遭遇数, l_乱数, l_一致2, new 読取証拠(l_比較配列, string.Empty));
                            continue;
                        }

                        var l_証拠1 = new 読取証拠(l_基準配列, l_pairID1);
                        var l_証拠2 = new 読取証拠(l_比較配列, l_pairID2);
                        var l_ペアの一致 = l_一致1.Concat(l_一致2).ToHashSet();
                        foreach (var l_g in l_ペアの一致)
                        {
                            l_遭遇数[l_g]++;
                            var l_残り枠 = C_局所リード数の上限 - l_局所リード[l_g].Count;
                            if (l_残り枠 >= 2)
                            {
                                l_局所リード[l_g].Add(l_証拠1);
                                l_局所リード[l_g].Add(l_証拠2);
                            }
                            else if (l_残り枠 == 1)
                            {
                                l_局所リード[l_g].Add(l_一致1.Contains(l_g) ? l_証拠1 : l_証拠2);
                            }
                            else
                            {
                                var l_置き換え位置 = l_乱数.Next(l_遭遇数[l_g]);
                                if (l_置き換え位置 < C_局所リード数の上限)
                                {
                                    l_局所リード[l_g][l_置き換え位置] = l_一致1.Contains(l_g) ? l_証拠1 : l_証拠2;
                                }
                            }
                        }
                    }
                }
                else
                {
                    foreach (var l_パス in new[] { l_順リードのパス, l_逆リードのパス, })
                    {
                        if (!中間データ置き場.Is存在(l_パス))
                        {
                            continue;
                        }

                        foreach (var l_リード in FastqReader.Get_生リード列(l_パス))
                        {
                            V_追加_局所リード(l_局所リード, l_遭遇数, l_乱数, Get_一致するギャップ_候補選別付き(p_アンカー索引, l_リード, p_k長, p_種のふるい, p_種長), new 読取証拠(l_リード, string.Empty));
                        }
                    }
                }
            }

            return l_局所リード;
        }

        /// <summary>
        /// 1 回目でリードは集まったが解決しなかった gap について、既に回収した局所リード自体をシードに、 もう 1 パスだけ近傍のリードを追加回収する (anchor 直接ヒットの先までの read thread 拡張)
        /// </summary>
        /// <param name="p_未解決gap">対象の gap 番号一覧 (p_局所リード のインデックス)</param>
        /// <param name="p_局所リード">gap ごとの局所リード (該当 gap 分を直接更新する)</param>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_k長"></param>
        private static void V_拡張回収_近傍thread(List<int> p_未解決gap, List<読取証拠>[] p_局所リード, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_k長)
        {
            var l_拡張索引 = new ギャップkmer索引(p_k長);
            var l_種長 = Get_種長(p_k長);
            V_集合ごと(p_未解決gap, p_局所リード, p_k長, l_拡張索引.V_登録_集合);
            if (l_拡張索引.A_キー数 == 0)
            {
                return;
            }

            var l_種のふるい = new ブルームフィルタ((long)l_拡張索引.A_キー数 * C_種のふるいの余裕);
            V_集合ごと(p_未解決gap, p_局所リード, l_種長, (l_集合, _) => V_入れる_種(l_種のふるい, l_集合, l_種長));
            var l_拡張プール = new List<読取証拠>[p_未解決gap.Count];
            for (var l_未解決gapの番号 = 0; l_未解決gapの番号 < p_未解決gap.Count; l_未解決gapの番号++)
            {
                l_拡張プール[l_未解決gapの番号] = [];
            }

            var l_遭遇数 = new int[p_未解決gap.Count];
            var l_乱数 = new Random(C_近傍拡張の乱数シード値);
            foreach (var (l_順リードのパス, l_逆リードのパス) in p_ライブラリ群)
            {
                if (!string.IsNullOrWhiteSpace(l_順リードのパス) && !string.IsNullOrWhiteSpace(l_逆リードのパス) && 中間データ置き場.Is存在(l_順リードのパス) && 中間データ置き場.Is存在(l_逆リードのパス))
                {
                    foreach (var (l_ID1, l_基準配列, l_一致1, l_ID2, l_比較配列, l_一致2) in Get_照合済みペア列(l_順リードのパス, l_逆リードのパス, l_拡張索引, p_k長, l_種のふるい, l_種長))
                    {
                        if (l_一致1.Count == 0 && l_一致2.Count == 0)
                        {
                            continue;
                        }

                        var l_pairID1 = Util.Get_ペア共通ID(l_ID1);
                        var l_pairID2 = Util.Get_ペア共通ID(l_ID2);
                        var l_pairID = Util.Isペアの名前(l_ID1, l_ID2) ? l_pairID1 : string.Empty;
                        V_追加_局所リード(l_拡張プール, l_遭遇数, l_乱数, l_一致1, new 読取証拠(l_基準配列, l_pairID));
                        V_追加_局所リード(l_拡張プール, l_遭遇数, l_乱数, l_一致2, new 読取証拠(l_比較配列, l_pairID));
                    }
                }
                else
                {
                    foreach (var l_パス in new[] { l_順リードのパス, l_逆リードのパス, })
                    {
                        if (!中間データ置き場.Is存在(l_パス))
                        {
                            continue;
                        }

                        foreach (var l_リード in FastqReader.Get_生リード列(l_パス))
                        {
                            V_追加_局所リード(l_拡張プール, l_遭遇数, l_乱数, Get_一致するギャップ_候補選別付き(l_拡張索引, l_リード, p_k長, l_種のふるい, l_種長), new 読取証拠(l_リード, string.Empty));
                        }
                    }
                }
            }

            for (var l_未解決gapの番号 = 0; l_未解決gapの番号 < p_未解決gap.Count; l_未解決gapの番号++)
            {
                if (l_拡張プール[l_未解決gapの番号].Count == 0)
                {
                    continue;
                }

                var l_g = p_未解決gap[l_未解決gapの番号];
                var l_既存配列 = p_局所リード[l_g].Select(x => x.A_配列).ToHashSet(StringComparer.Ordinal);
                foreach (var l_証拠 in l_拡張プール[l_未解決gapの番号])
                {
                    if (p_局所リード[l_g].Count >= C_局所リード数の上限)
                    {
                        break;
                    }

                    if (l_既存配列.Add(l_証拠.A_配列))
                    {
                        p_局所リード[l_g].Add(l_証拠);
                    }
                }
            }
        }

        /// <summary>
        /// ペアのリードを読み進め、それぞれが当たるギャップを並列に照合して読み込み順に返す
        /// </summary>
        /// <param name="p_順リードのパス"></param>
        /// <param name="p_逆リードのパス"></param>
        /// <param name="p_索引"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_種のふるい"></param>
        /// <param name="p_種長"></param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID1, string A_順リード配列, IReadOnlySet<int> A_一致1, string A_ID2, string A_逆リード配列, IReadOnlySet<int> A_一致2)> Get_照合済みペア列(string p_順リードのパス, string p_逆リードのパス, ギャップkmer索引 p_索引, int p_k長, ブルームフィルタ p_種のふるい, int p_種長)
        {
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            using var l_読み込み1 = 塩基列控え.Get_ID付き塩基列(p_順リードのパス).GetEnumerator();
            using var l_読み込み2 = 塩基列控え.Get_ID付き塩基列(p_逆リードのパス).GetEnumerator();
            var l_次の読み込み = Task.Run(() => Get_ペアのバッチ(l_読み込み1, l_読み込み2));
            try
            {
                while (true)
                {
                    var l_バッチ = l_次の読み込み.Result;
                    if (l_バッチ.Count == 0)
                    {
                        yield break;
                    }

                    l_次の読み込み = Task.Run(() => Get_ペアのバッチ(l_読み込み1, l_読み込み2));
                    _ = Parallel.For(0, l_バッチ.Count, l_並列設定, i =>
                    {
                        var l_項目 = l_バッチ[i];
                        l_バッチ[i] = l_項目 with
                        {
                            A_一致1 = Get_一致するギャップ_候補選別付き(p_索引, l_項目.A_順リード配列, p_k長, p_種のふるい, p_種長),
                            A_一致2 = Get_一致するギャップ_候補選別付き(p_索引, l_項目.A_逆リード配列, p_k長, p_種のふるい, p_種長),
                        };
                    });
                    foreach (var l_項目 in l_バッチ)
                    {
                        yield return l_項目;
                    }
                }
            }
            finally
            {
                try
                {
                    l_次の読み込み.Wait();
                }
                catch (AggregateException)
                {
                }
            }
        }

        /// <summary>
        /// read1/read2 を照合のバッチサイズぶん読み込む
        /// </summary>
        /// <param name="p_読み込み1"></param>
        /// <param name="p_読み込み2"></param>
        /// <returns>読み込んだペア、読み終えていれば空</returns>
        private static List<(string A_ID1, string A_順リード配列, IReadOnlySet<int> A_一致1, string A_ID2, string A_逆リード配列, IReadOnlySet<int> A_一致2)> Get_ペアのバッチ(IEnumerator<(string A_ID, string A_配列)> p_読み込み1, IEnumerator<(string A_ID, string A_配列)> p_読み込み2)
        {
            var l_読み込み1 = Task.Run(() => Get_レコードの束(p_読み込み1));
            var l_束2 = Get_レコードの束(p_読み込み2);
            var l_束1 = l_読み込み1.Result;
            var l_件数 = Math.Min(l_束1.Count, l_束2.Count);
            List<(string A_ID1, string A_順リード配列, IReadOnlySet<int> A_一致1, string A_ID2, string A_逆リード配列, IReadOnlySet<int> A_一致2)> l_バッチ = new(l_件数);
            for (var l_件数の番号 = 0; l_件数の番号 < l_件数; l_件数の番号++)
            {
                l_バッチ.Add((l_束1[l_件数の番号].A_ID, l_束1[l_件数の番号].A_配列, C_一致なし, l_束2[l_件数の番号].A_ID, l_束2[l_件数の番号].A_配列, C_一致なし));
            }

            return l_バッチ;
        }

        /// <summary>
        /// 1 本のファイルから照合のバッチサイズぶんの ID と配列を読み込む
        /// </summary>
        /// <param name="p_読み込み">読み込み</param>
        /// <returns>読み込んだ ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_レコードの束(IEnumerator<(string A_ID, string A_配列)> p_読み込み)
        {
            List<(string A_ID, string A_配列)> l_束 = new(C_照合のバッチサイズ);
            while (l_束.Count < C_照合のバッチサイズ && p_読み込み.MoveNext())
            {
                l_束.Add(p_読み込み.Current);
            }

            return l_束;
        }

        /// <summary>
        /// 種に一致したリードが当たるギャップの番号を返す
        /// </summary>
        /// <param name="p_アンカー索引"></param>
        /// <param name="p_リード"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_種のふるい"></param>
        /// <param name="p_種長"></param>
        /// <returns></returns>
        private static IReadOnlySet<int> Get_一致するギャップ_候補選別付き(ギャップkmer索引 p_アンカー索引, string p_リード, int p_k長, ブルームフィルタ p_種のふるい, int p_種長)
        {
            return p_リード.Length >= p_k長 && Has種の候補(p_リード, p_種のふるい, p_種長, p_k長) ? p_アンカー索引.Get_一致するギャップ(p_リード) ?? C_一致なし : C_一致なし;
        }

        /// <summary>
        /// 1 本ぶんの証拠をギャップの局所リードへ追加する
        /// </summary>
        /// <param name="p_局所リード"></param>
        /// <param name="p_遭遇数">ギャップごとの遭遇数 (reservoir sampling 用)</param>
        /// <param name="p_乱数">選択に使う乱数 (固定シードで決定的にする)</param>
        /// <param name="p_ギャップ群"></param>
        /// <param name="p_証拠"></param>
        private static void V_追加_局所リード(List<読取証拠>[] p_局所リード, int[] p_遭遇数, Random p_乱数, IEnumerable<int> p_ギャップ群, 読取証拠 p_証拠)
        {
            foreach (var l_g in p_ギャップ群)
            {
                p_遭遇数[l_g]++;
                if (p_局所リード[l_g].Count < C_局所リード数の上限)
                {
                    p_局所リード[l_g].Add(p_証拠);
                    continue;
                }

                var l_置き換え位置 = p_乱数.Next(p_遭遇数[l_g]);
                if (l_置き換え位置 < C_局所リード数の上限)
                {
                    p_局所リード[l_g][l_置き換え位置] = p_証拠;
                }
            }
        }

        /// <summary>
        /// 候補経路の各辺が、アンカー合成ではなく複数の独立した分子で観測されていることを確かめる
        /// </summary>
        /// <param name="p_ギャップ"></param>
        /// <param name="p_経路"></param>
        /// <param name="p_リード群"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static bool Has経路支持(局所ギャップ p_ギャップ, string p_経路, IReadOnlyList<読取証拠> p_リード群, int p_k長)
        {
            var l_窓長 = p_k長 + 1;
            var l_接続 = p_ギャップ.A_左アンカー[^p_k長..] + p_経路 + p_ギャップ.A_右アンカー[..p_k長];
            Dictionary<string, HashSet<string>> l_窓別支持 = new(StringComparer.Ordinal);
            List<(string A_窓, string A_逆窓)> l_窓一覧 = [];
            for (var l_接続の位置 = 0; l_接続の位置 + l_窓長 <= l_接続.Length; l_接続の位置++)
            {
                var l_窓 = l_接続.Substring(l_接続の位置, l_窓長);
                var l_逆窓 = Util.V_逆相補(l_窓);
                l_窓一覧.Add((l_窓, l_逆窓));
                _ = l_窓別支持.TryAdd(l_窓, new HashSet<string>(StringComparer.Ordinal));
                _ = l_窓別支持.TryAdd(l_逆窓, new HashSet<string>(StringComparer.Ordinal));
            }

            var l_参照 = l_窓別支持.GetAlternateLookup<ReadOnlySpan<char>>();
            foreach (var l_リード in p_リード群)
            {
                for (var l_配列の位置 = 0; l_配列の位置 + l_窓長 <= l_リード.A_配列.Length; l_配列の位置++)
                {
                    if (l_参照.TryGetValue(l_リード.A_配列.AsSpan(l_配列の位置, l_窓長), out var l_支持))
                    {
                        _ = l_支持.Add(l_リード.A_独立性キー);
                    }
                }
            }

            foreach (var (l_窓, l_逆窓) in l_窓一覧)
            {
                var l_支持 = l_窓別支持[l_窓];
                var l_独立支持数 = ReferenceEquals(l_支持, l_窓別支持[l_逆窓]) ? l_支持.Count : l_支持.Union(l_窓別支持[l_逆窓], StringComparer.Ordinal).Count();
                if (l_独立支持数 < 2)
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 指定した位置の k-mer を塩基 ID 列にして返す
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_開始">k-mer の開始位置</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>塩基 ID 列、曖昧塩基を含む場合は null</returns>
        private static byte[]? Get_kmerバイト列(string p_配列, int p_開始, int p_k長)
        {
            if (p_開始 < 0 || p_開始 + p_k長 > p_配列.Length)
            {
                return null;
            }

            var l_kmer = new byte[p_k長];
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[p_開始 + l_位置]);
                if (l_塩基ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                l_kmer[l_位置] = l_塩基ID;
            }

            return l_kmer;
        }

        /// <summary>
        /// 埋まったギャップを反映して scaffold を書き直す
        /// </summary>
        /// <param name="p_scaffoldパス">書き出し先</param>
        /// <param name="p_scaffold群">対象の scaffold</param>
        /// <param name="p_ギャップ一覧">埋めたギャップ</param>
        /// <param name="p_結果"></param>
        private static void V_書き戻し(string p_scaffoldパス, List<(string A_ID, string A_配列)> p_scaffold群, List<局所ギャップ> p_ギャップ一覧, string?[] p_結果)
        {
            var l_scaffold別ギャップ = p_ギャップ一覧.Select((l_ギャップ, l_番号) => (l_ギャップ, l_番号)).GroupBy(x => x.l_ギャップ.A_足場番号).ToDictionary(x => x.Key, x => x.ToList());
            using var l_書き込み = new FastaWriter(p_scaffoldパス);
            for (var l_scaffold群の番号 = 0; l_scaffold群の番号 < p_scaffold群.Count; l_scaffold群の番号++)
            {
                var (l_ID, l_配列) = p_scaffold群[l_scaffold群の番号];
                if (!l_scaffold別ギャップ.TryGetValue(l_scaffold群の番号, out var l_該当))
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                    continue;
                }

                var l_出力 = new StringBuilder();
                var l_直前終端 = 0;
                foreach (var (l_ギャップ, l_番号) in l_該当)
                {
                    _ = l_出力.Append(l_配列, l_直前終端, l_ギャップ.A_開始 - l_直前終端);
                    var l_埋め = p_結果[l_番号];
                    _ = l_埋め != null ? l_出力.Append(l_埋め) : l_出力.Append(l_配列, l_ギャップ.A_開始, l_ギャップ.A_長さ);
                    l_直前終端 = l_ギャップ.A_開始 + l_ギャップ.A_長さ;
                }

                _ = l_出力.Append(l_配列, l_直前終端, l_配列.Length - l_直前終端);
                l_書き込み.V_書き込み(l_ID, l_出力.ToString());
            }
        }

        #endregion
    }
}
