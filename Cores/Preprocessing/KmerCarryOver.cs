using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 前段の k で組み上がった配列を、次の k の k-mer 集合へ引き継ぐ
    /// </summary>
    internal static class KmerCarryOver
    {
        #region 定数

        /// <summary>
        /// 引き継ぐ配列の最小長
        /// </summary>
        private const int C_引き継ぐ配列の最小長 = 500;

        /// <summary>
        /// 持ち越しの裏付けを確かめる r-mer の長さ
        /// </summary>
        public const int C_持ち越し検証のr長 = 41;

        /// <summary>
        /// 持ち越さないと判断する、未観測の窓の連続数
        /// </summary>
        public const int C_未観測の連続の下限 = 14;

        /// <summary>
        /// 未観測の連続の位置を書き出すファイル名 (持ち越し元の FASTA と同じ場所に置く)
        /// </summary>
        private const string C_未観測の連続の書き出し名 = "unobserved_runs.tsv";

        /// <summary>
        /// 未登録の k-mer をまとめて集める窓の数の上限
        /// </summary>
        public const int C_小分けの窓数 = 2_000_000;

        /// <summary>
        /// 未観測の範囲の前後で、深さを見る幅
        /// </summary>
        private const int C_前後の幅 = 150;

        /// <summary>
        /// 進捗を出すリードの本数の間隔
        /// </summary>
        private const int C_進捗の間隔 = (int)Consts.進捗ログ間隔;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 引き継ぎ元の配列とカバレッジを、その k の成果物から作る
        /// </summary>
        /// <param name="p_FASTAパス"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_分岐の継ぎ目">その k で分岐のある継ぎ目を通った辺 ( (k+1) -mer、両向き) 、無ければ null</param>
        /// <param name="p_検証器">渡すと、リードで観測されていない r-mer が続く範囲を調べ、そこを持ち越しから外す</param>
        /// <returns></returns>
        public static List<引き継ぎ配列> Get_引き継ぎ配列(string p_FASTAパス, TrustedKmerIndex p_kmerインデックス, int p_k長, HashSet<string>? p_分岐の継ぎ目 = null, RepeatRMerVerifier? p_検証器 = null)
        {
            var l_度数 = p_検証器 is null ? null : new 連続長の度数();
            var l_エントリ群 = FastaReader.Get_全エントリ(p_FASTAパス).Where(x => x.A_配列.Length >= Math.Max(C_引き継ぐ配列の最小長, p_k長)).ToArray();
            var l_引き継ぎ群 = new 引き継ぎ配列[l_エントリ群.Length];
            var l_度数の明細群 = new 連続長の度数?[l_エントリ群.Length];
            _ = Parallel.For(0, l_エントリ群.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, i =>
            {
                var (l_ID, l_配列) = l_エントリ群[i];
                var l_塩基列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                var l_カバレッジ = new int[l_配列.Length - p_k長 + 1];
                for (var l_カバレッジの番号 = 0; l_カバレッジの番号 < l_カバレッジ.Length; l_カバレッジの番号++)
                {
                    l_カバレッジ[l_カバレッジの番号] = (int)Math.Min(int.MaxValue, p_kmerインデックス.Get_カバレッジ(l_塩基列.AsSpan(l_カバレッジの番号, p_k長)));
                }

                var l_継ぎ目位置 = Get_継ぎ目位置(l_配列, p_分岐の継ぎ目, p_k長);
                l_度数の明細群[i] = l_度数 is null ? null : new 連続長の度数();
                l_引き継ぎ群[i] = new 引き継ぎ配列(l_配列, l_カバレッジ, p_k長, A_Is確定経路: true, A_分岐の継ぎ目位置: l_継ぎ目位置, A_未観測の連続範囲: Get_未観測の連続範囲(l_配列, p_検証器, l_継ぎ目位置, p_k長, l_度数の明細群[i], l_ID.TrimStart('>'), l_カバレッジ));
            });
            foreach (var l_明細 in l_度数の明細群)
            {
                l_度数?.V_合算(l_明細!);
            }

            List<引き継ぎ配列> l_結果 = [.. l_引き継ぎ群];
            if (l_度数 is not null)
            {
                l_度数.V_出力(p_k長);
                l_度数.V_書き出し(Path.Combine(Path.GetDirectoryName(Path.GetFullPath(p_FASTAパス))!, C_未観測の連続の書き出し名));
            }

            return l_結果;
        }

        /// <summary>
        /// 配列の中で、分岐のある継ぎ目の辺が現れる開始位置
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_分岐の継ぎ目">辺 ((k+1)-mer、両向き) の集合、無ければ null</param>
        /// <param name="p_k長">辺を作った k</param>
        /// <returns>1 つも無ければ null</returns>
        internal static IReadOnlyList<int>? Get_継ぎ目位置(string p_配列, HashSet<string>? p_分岐の継ぎ目, int p_k長)
        {
            if (p_分岐の継ぎ目 is not { Count: > 0 })
            {
                return null;
            }

            var l_辺長 = p_k長 + 1;
            var l_参照 = p_分岐の継ぎ目.GetAlternateLookup<ReadOnlySpan<char>>();
            List<int>? l_位置群 = null;
            for (var l_配列の位置 = 0; l_配列の位置 + l_辺長 <= p_配列.Length; l_配列の位置++)
            {
                if (l_参照.Contains(p_配列.AsSpan(l_配列の位置, l_辺長)))
                {
                    (l_位置群 ??= []).Add(l_配列の位置);
                }
            }

            return l_位置群;
        }

        /// <summary>
        /// リードで観測されていない r-mer が続く範囲
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_検証器">r-mer の検証器、無ければ null</param>
        /// <param name="p_継ぎ目位置">分岐のある継ぎ目の辺の開始位置、無ければ null</param>
        /// <param name="p_k長">継ぎ目の辺を作った k</param>
        /// <param name="p_度数">渡すと、下限未満も含めた全ての連続を数える</param>
        /// <param name="p_配列名">度数の明細に残す配列の名前</param>
        /// <param name="p_カバレッジ">k-mer ごとのカバレッジ、渡すと連続の内側と前後の中央値を明細に残す</param>
        /// <returns>1 つも無ければ null</returns>
        public static IReadOnlyList<(int A_開始, int A_終了)>? Get_未観測の連続範囲(string p_配列, RepeatRMerVerifier? p_検証器, IReadOnlyList<int>? p_継ぎ目位置 = null, int p_k長 = 0, 連続長の度数? p_度数 = null, string p_配列名 = "", int[]? p_カバレッジ = null)
        {
            if (p_検証器 is null)
            {
                return null;
            }

            List<(int A_開始, int A_終了)> l_全連続 = [];
            p_検証器.V_収集_未観測の連続範囲(p_配列, 1, l_全連続);
            List<(int A_開始, int A_終了)> l_範囲 = [];
            foreach (var l_連続 in l_全連続)
            {
                if (p_度数 is not null)
                {
                    var (l_内側, l_外側) = Get_内外のカバレッジ(l_連続, p_カバレッジ);
                    p_度数.V_加算(p_配列名, l_連続.A_開始, l_連続.A_終了, Is継ぎ目に掛かる(l_連続, p_継ぎ目位置, p_k長), l_内側, l_外側);
                }

                if (l_連続.A_終了 - l_連続.A_開始 + 1 >= C_未観測の連続の下限 || p_検証器.Has食い違う続き(p_配列, l_連続))
                {
                    l_範囲.Add(l_連続);
                }
            }

            return l_範囲.Count > 0 ? l_範囲 : null;
        }

        /// <summary>
        /// リードで観測されていない範囲に掛かる窓の最小カバレッジを 0 にして、足さないようにする
        /// </summary>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_k長">足す先の k</param>
        /// <param name="p_最小値列">窓ごとの最小カバレッジ</param>
        public static void V_除外_未観測の範囲(引き継ぎ配列 p_引き継ぎ, int p_k長, Span<int> p_最小値列)
        {
            if (p_引き継ぎ.A_未観測の連続範囲 is not { Count: > 0 } l_範囲群)
            {
                return;
            }

            foreach (var (l_開始, l_終了) in l_範囲群)
            {
                var l_下 = Math.Max(0, l_開始 - p_k長 + 1);
                var l_上 = Math.Min(p_最小値列.Length - 1, l_終了 + C_持ち越し検証のr長 - 1);
                for (var l_インデックス = l_下; l_インデックス <= l_上; l_インデックス++)
                {
                    p_最小値列[l_インデックス] = 0;
                }
            }
        }

        /// <summary>
        /// 分岐のある継ぎ目の辺を丸ごと含む窓の最小カバレッジを負にして、リードで数えた k-mer だけを足す印にする
        /// </summary>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_k長">足す先の k</param>
        /// <param name="p_最小値列">窓ごとの最小カバレッジ</param>
        internal static void V_設定_継ぎ目を含む窓の印(引き継ぎ配列 p_引き継ぎ, int p_k長, Span<int> p_最小値列)
        {
            if (p_引き継ぎ.A_分岐の継ぎ目位置 is not { Count: > 0 } l_位置群)
            {
                return;
            }

            var l_辺長 = p_引き継ぎ.A_k長 + 1;
            foreach (var l_位置 in l_位置群)
            {
                var l_終了 = Math.Min(l_位置, p_最小値列.Length - 1);
                for (var l_内側の位置 = Math.Max(0, l_位置 + l_辺長 - p_k長); l_内側の位置 <= l_終了; l_内側の位置++)
                {
                    p_最小値列[l_内側の位置] = -Math.Abs(p_最小値列[l_内側の位置]);
                }
            }
        }

        /// <summary>
        /// 引き継ぎ配列のうち、この k の集合に無い k-mer を足す
        /// </summary>
        /// <param name="p_引き継ぎ配列"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_小分けの窓数">未登録の k-mer をまとめて集める窓の数の上限</param>
        /// <returns></returns>
        public static int V_引き継ぎ(IReadOnlyList<引き継ぎ配列> p_引き継ぎ配列, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, int p_小分けの窓数 = C_小分けの窓数)
        {
            return V_引き継ぎ(p_引き継ぎ配列, p_引き継ぎ配列.Count, p_kmerインデックス, p_k長, p_リード長, p_小分けの窓数);
        }

        /// <summary>
        /// 順に読む引き継ぎ配列のうち、この k の集合に無い k-mer を足す (小分けにした分だけを持つ)
        /// </summary>
        /// <param name="p_引き継ぎ配列"></param>
        /// <param name="p_総数">列の本数 (進捗の表示に使う)</param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_小分けの窓数">未登録の k-mer をまとめて集める窓の数の上限</param>
        /// <returns></returns>
        public static int V_引き継ぎ(IEnumerable<引き継ぎ配列> p_引き継ぎ配列, int p_総数, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, int p_小分けの窓数 = C_小分けの窓数)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(p_小分けの窓数, 1);
            using var l_計測 = new StageTimer($"carry-over k={p_k長}");
            return p_k長 <= TrustedKmerIndex.C_パック値のk上限 ? Get_追加数_パック値(p_引き継ぎ配列, p_総数, p_kmerインデックス, p_k長, p_リード長, p_小分けの窓数) : Get_追加数_塩基列(p_引き継ぎ配列, p_総数, p_kmerインデックス, p_k長, p_リード長, p_小分けの窓数);
        }

        /// <summary>
        /// 各窓の最小値を単調な待ち行列で求める
        /// </summary>
        /// <param name="p_値">元のカバレッジ</param>
        /// <param name="p_幅">窓の幅</param>
        /// <param name="p_結果">位置ごとの最小値</param>
        /// <param name="p_待ち行列">元のカバレッジ以上の長さの作業領域</param>
        public static void V_計算_最小値列(int[] p_値, int p_幅, Span<int> p_結果, Span<int> p_待ち行列)
        {
            var l_先頭 = 0;
            var l_末尾 = 0;
            var l_読込位置 = 0;
            for (var l_結果の番号 = 0; l_結果の番号 < p_結果.Length; l_結果の番号++)
            {
                while (l_先頭 < l_末尾 && p_待ち行列[l_先頭] < l_結果の番号)
                {
                    l_先頭++;
                }

                var l_終端 = Math.Min(p_値.Length, l_結果の番号 + p_幅);
                while (l_読込位置 < l_終端)
                {
                    while (l_先頭 < l_末尾 && p_値[p_待ち行列[l_末尾 - 1]] >= p_値[l_読込位置])
                    {
                        l_末尾--;
                    }

                    p_待ち行列[l_末尾++] = l_読込位置++;
                }

                p_結果[l_結果の番号] = p_幅 <= 0 || l_結果の番号 >= p_値.Length || l_先頭 == l_末尾 ? 0 : p_値[p_待ち行列[l_先頭]];
            }
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// この k-mer に与えるカバレッジ (本番の引き継ぎと同じ決まりを、窓ごとに素直に計算する)
        /// </summary>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_Isリードで数えた">その k-mer がリードで数えた控えにあるか (分岐のある継ぎ目を丸ごと含む窓は、リードで数えたときだけ足す)</param>
        /// <returns>足すカバレッジ、足さなければ 0</returns>
        public static ulong Get_引き継ぐカバレッジ(引き継ぎ配列 p_引き継ぎ, int p_位置, int p_k長, int? p_リード長, bool p_Isリードで数えた = false)
        {
            var l_終端 = Math.Min(p_引き継ぎ.A_カバレッジ.Length - 1, p_位置 + p_k長 - p_引き継ぎ.A_k長);
            if (p_位置 > l_終端)
            {
                return 0UL;
            }

            if (p_引き継ぎ.A_未観測の連続範囲 is { } l_範囲群 && l_範囲群.Any(x => x.A_開始 - p_k長 + 1 <= p_位置 && p_位置 <= x.A_終了 + C_持ち越し検証のr長 - 1))
            {
                return 0UL;
            }

            if (!p_Isリードで数えた && p_引き継ぎ.A_分岐の継ぎ目位置 is { } l_継ぎ目 && l_継ぎ目.Any(x => p_位置 <= x && x + p_引き継ぎ.A_k長 + 1 <= p_位置 + p_k長))
            {
                return 0UL;
            }

            var l_最小 = int.MaxValue;
            for (var l_インデックス = p_位置; l_インデックス <= l_終端; l_インデックス++)
            {
                l_最小 = Math.Min(l_最小, p_引き継ぎ.A_カバレッジ[l_インデックス]);
            }

            return Get_換算カバレッジ(l_最小, p_引き継ぎ.A_k長, p_k長, p_リード長);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 未観測の連続に掛かる k-mer と、その前後の k-mer のカバレッジの中央値
        /// </summary>
        /// <param name="p_連続">r-mer の窓の開始と終了</param>
        /// <param name="p_カバレッジ">k-mer ごとのカバレッジ、無ければ (0, 0)</param>
        /// <returns></returns>
        private static (int A_内側, int A_外側) Get_内外のカバレッジ((int A_開始, int A_終了) p_連続, int[]? p_カバレッジ)
        {
            if (p_カバレッジ is not { Length: > 0 })
            {
                return (0, 0);
            }

            var l_長さ = p_カバレッジ.Length;
            var l_開始 = Math.Min(p_連続.A_開始, l_長さ - 1);
            var l_終端 = Math.Clamp(p_連続.A_終了 + C_持ち越し検証のr長 - 1, l_開始, l_長さ - 1);
            var l_内側 = p_カバレッジ[l_開始..(l_終端 + 1)];
            var l_前 = p_カバレッジ[Math.Max(0, l_開始 - C_前後の幅)..l_開始];
            var l_後 = p_カバレッジ[(l_終端 + 1)..Math.Min(l_長さ, l_終端 + 1 + C_前後の幅)];
            return (Get_中央値(l_内側), Get_中央値([.. l_前, .. l_後]));
        }

        /// <summary>
        /// パック値で窓を転がし、集合に無い k-mer を足す (k &lt;= 128)
        /// </summary>
        /// <param name="p_引き継ぎ配列"></param>
        /// <param name="p_総数">列の本数</param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_小分けの窓数">未登録の k-mer をまとめて集める窓の数の上限</param>
        /// <returns>足した k-mer の数</returns>
        private static int Get_追加数_パック値(IEnumerable<引き継ぎ配列> p_引き継ぎ配列, int p_総数, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, int p_小分けの窓数)
        {
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_追加数 = 0;
            var l_開始 = 0;
            using var l_列 = p_引き継ぎ配列.GetEnumerator();
            List<引き継ぎ配列> l_小分け = [];
            while (Is成功_取り出し_小分け(l_列, l_小分け, p_k長, p_小分けの窓数))
            {
                var l_終端 = l_開始 + l_小分け.Count;
                var l_未登録群 = new List<(UInt128 A_上位, UInt128 A_下位, ulong A_カバレッジ)>?[l_小分け.Count];
                _ = Parallel.For(0, l_未登録群.Length, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, () => (A_最小値列: Array.Empty<int>(), A_待ち行列: Array.Empty<int>()), (i, _, l_作業域) =>
                {
                    l_未登録群[i] = Get_未登録kmer(l_小分け[i], p_kmerインデックス, p_k長, p_リード長, ref l_作業域.A_最小値列, ref l_作業域.A_待ち行列);
                    return l_作業域;
                }, _ => { });

                foreach (var l_未登録 in l_未登録群)
                {
                    if (l_未登録 is null)
                    {
                        continue;
                    }

                    foreach (var (l_上位, l_下位, l_カバレッジ) in l_未登録)
                    {
                        if (p_kmerインデックス.Is成功_追加_信頼kmer_正規形(l_上位, l_下位, l_カバレッジ))
                        {
                            l_追加数++;
                        }
                    }
                }

                V_出力_進捗(l_開始, l_終端, p_総数);
                l_開始 = l_終端;
            }

            return l_追加数;
        }

        /// <summary>
        /// 引き継ぎ配列 1 本のうち、集合に無く、与えるカバレッジが正の k-mer を配列の順に返す (k &lt;= 128)
        /// </summary>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_最小値列">窓ごとの最小カバレッジの作業領域、足りなければ確保し直す</param>
        /// <param name="p_待ち行列">最小値を求める待ち行列の作業領域、足りなければ確保し直す</param>
        /// <returns>1 つも無ければ null</returns>
        private static List<(UInt128 A_上位, UInt128 A_下位, ulong A_カバレッジ)>? Get_未登録kmer(引き継ぎ配列 p_引き継ぎ, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, ref int[] p_最小値列, ref int[] p_待ち行列)
        {
            if (p_引き継ぎ.A_配列.Length < p_k長)
            {
                return null;
            }

            var l_窓数 = p_引き継ぎ.A_配列.Length - p_k長 + 1;
            if (p_最小値列.Length < l_窓数)
            {
                p_最小値列 = new int[l_窓数];
            }

            if (p_待ち行列.Length < p_引き継ぎ.A_カバレッジ.Length)
            {
                p_待ち行列 = new int[p_引き継ぎ.A_カバレッジ.Length];
            }

            V_計算_最小値列(p_引き継ぎ.A_カバレッジ, p_k長 - p_引き継ぎ.A_k長 + 1, p_最小値列.AsSpan(0, l_窓数), p_待ち行列);
            V_設定_継ぎ目を含む窓の印(p_引き継ぎ, p_k長, p_最小値列.AsSpan(0, l_窓数));
            V_除外_未観測の範囲(p_引き継ぎ, p_k長, p_最小値列.AsSpan(0, l_窓数));
            List<(UInt128 A_上位, UInt128 A_下位, ulong A_カバレッジ)>? l_未登録 = null;
            var l_窓 = new RollingKmer(p_k長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_引き継ぎ.A_配列.Length; l_配列の位置++)
            {
                if (!l_窓.Is成功_追加(p_引き継ぎ.A_配列[l_配列の位置], out var l_キー))
                {
                    continue;
                }

                var l_最小 = p_最小値列[l_配列の位置 - p_k長 + 1];
                var l_カバレッジ = Get_換算カバレッジ(Math.Abs(l_最小), p_引き継ぎ.A_k長, p_k長, p_リード長);
                if (l_カバレッジ > 0UL && !p_kmerインデックス.Haskmer_正規形(l_キー.A_上位, l_キー.A_下位) && (l_最小 > 0 || p_kmerインデックス.Get_控えカバレッジ_正規形(l_キー.A_上位, l_キー.A_下位) > 0UL))
                {
                    (l_未登録 ??= []).Add((l_キー.A_上位, l_キー.A_下位, l_カバレッジ));
                }
            }

            return l_未登録;
        }

        /// <summary>
        /// 語の並びで窓を転がし、集合に無い k-mer を足す (k &gt; 128)
        /// </summary>
        /// <param name="p_引き継ぎ配列"></param>
        /// <param name="p_総数">列の本数</param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_小分けの窓数">未登録の k-mer をまとめて集める窓の数の上限</param>
        /// <returns>足した k-mer の数</returns>
        private static int Get_追加数_塩基列(IEnumerable<引き継ぎ配列> p_引き継ぎ配列, int p_総数, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, int p_小分けの窓数)
        {
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_追加数 = 0;
            var l_開始 = 0;
            using var l_列 = p_引き継ぎ配列.GetEnumerator();
            List<引き継ぎ配列> l_小分け = [];
            while (Is成功_取り出し_小分け(l_列, l_小分け, p_k長, p_小分けの窓数))
            {
                var l_終端 = l_開始 + l_小分け.Count;
                var l_未登録群 = new List<(KmerKey A_キー, ulong A_カバレッジ)>?[l_小分け.Count];
                _ = Parallel.For(0, l_未登録群.Length, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, () => (A_最小値列: Array.Empty<int>(), A_待ち行列: Array.Empty<int>()), (i, _, l_作業域) =>
                {
                    l_未登録群[i] = Get_未登録kmer_塩基列(l_小分け[i], p_kmerインデックス, p_k長, p_リード長, ref l_作業域.A_最小値列, ref l_作業域.A_待ち行列);
                    return l_作業域;
                }, _ => { });

                foreach (var l_未登録 in l_未登録群)
                {
                    if (l_未登録 is null)
                    {
                        continue;
                    }

                    foreach (var (l_キー, l_カバレッジ) in l_未登録)
                    {
                        if (p_kmerインデックス.Is成功_追加_信頼kmer_正規形(l_キー, l_カバレッジ))
                        {
                            l_追加数++;
                        }
                    }
                }

                V_出力_進捗(l_開始, l_終端, p_総数);
                l_開始 = l_終端;
            }

            return l_追加数;
        }

        /// <summary>
        /// 列の続きから、窓の数の計が上限に届くまでの配列を取り出す (最低 1 本)
        /// </summary>
        /// <param name="p_列"></param>
        /// <param name="p_小分け">取り出した配列を入れ直す一覧</param>
        /// <param name="p_k長"></param>
        /// <param name="p_小分けの窓数">窓の数の上限</param>
        /// <returns>1 本以上取り出せたら true</returns>
        private static bool Is成功_取り出し_小分け(IEnumerator<引き継ぎ配列> p_列, List<引き継ぎ配列> p_小分け, int p_k長, int p_小分けの窓数)
        {
            p_小分け.Clear();
            var l_窓数 = 0L;
            while (l_窓数 < p_小分けの窓数 && p_列.MoveNext())
            {
                p_小分け.Add(p_列.Current);
                l_窓数 += Math.Max(0, p_列.Current.A_配列.Length - p_k長 + 1);
            }

            return p_小分け.Count > 0;
        }

        /// <summary>
        /// 小分けで越えた進捗の区切りごとに、統合の進み具合を出す
        /// </summary>
        /// <param name="p_前の終端">小分けの前に済んだ配列の数</param>
        /// <param name="p_終端">小分けのあとに済んだ配列の数</param>
        /// <param name="p_総数">引き継ぐ配列の数</param>
        private static void V_出力_進捗(int p_前の終端, int p_終端, int p_総数)
        {
            for (var l_区切り = ((p_前の終端 / C_進捗の間隔) + 1) * C_進捗の間隔; l_区切り <= p_終端; l_区切り += C_進捗の間隔)
            {
                Logger.V_出力(メッセージID.引き継ぎの統合進捗, l_区切り, p_総数);
            }
        }

        /// <summary>
        /// 引き継ぎ配列 1 本のうち、集合に無く、与えるカバレッジが正の k-mer を配列の順に返す (k &gt; 128)
        /// </summary>
        /// <param name="p_引き継ぎ"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_最小値列">窓ごとの最小カバレッジの作業領域、足りなければ確保し直す</param>
        /// <param name="p_待ち行列">最小値を求める待ち行列の作業領域、足りなければ確保し直す</param>
        /// <returns>1 つも無ければ null</returns>
        private static List<(KmerKey A_キー, ulong A_カバレッジ)>? Get_未登録kmer_塩基列(引き継ぎ配列 p_引き継ぎ, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, ref int[] p_最小値列, ref int[] p_待ち行列)
        {
            if (p_引き継ぎ.A_配列.Length < p_k長)
            {
                return null;
            }

            var l_窓数 = p_引き継ぎ.A_配列.Length - p_k長 + 1;
            if (p_最小値列.Length < l_窓数)
            {
                p_最小値列 = new int[l_窓数];
            }

            if (p_待ち行列.Length < p_引き継ぎ.A_カバレッジ.Length)
            {
                p_待ち行列 = new int[p_引き継ぎ.A_カバレッジ.Length];
            }

            V_計算_最小値列(p_引き継ぎ.A_カバレッジ, p_k長 - p_引き継ぎ.A_k長 + 1, p_最小値列.AsSpan(0, l_窓数), p_待ち行列);
            V_設定_継ぎ目を含む窓の印(p_引き継ぎ, p_k長, p_最小値列.AsSpan(0, l_窓数));
            V_除外_未観測の範囲(p_引き継ぎ, p_k長, p_最小値列.AsSpan(0, l_窓数));
            List<(KmerKey A_キー, ulong A_カバレッジ)>? l_未登録 = null;
            var l_窓 = new WideRollingKmer(p_k長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_引き継ぎ.A_配列.Length; l_配列の位置++)
            {
                if (!l_窓.Is成功_追加(p_引き継ぎ.A_配列[l_配列の位置], out var l_キー))
                {
                    continue;
                }

                var l_最小 = p_最小値列[l_配列の位置 - p_k長 + 1];
                var l_カバレッジ = Get_換算カバレッジ(Math.Abs(l_最小), p_引き継ぎ.A_k長, p_k長, p_リード長);
                if (l_カバレッジ > 0UL && !p_kmerインデックス.Haskmer_正規形(l_キー) && (l_最小 > 0 || p_kmerインデックス.Get_控えカバレッジ_正規形(l_キー) > 0UL))
                {
                    (l_未登録 ??= []).Add((l_キー.Get_複製(), l_カバレッジ));
                }
            }

            return l_未登録;
        }

        /// <summary>
        /// 最小カバレッジを次の k の観測本数へ換算する
        /// </summary>
        /// <param name="p_最小">最小カバレッジ</param>
        /// <param name="p_前k長">前段の k</param>
        /// <param name="p_k長">次段の k</param>
        /// <param name="p_リード長">リード長</param>
        /// <returns>換算したカバレッジ</returns>
        private static ulong Get_換算カバレッジ(int p_最小, int p_前k長, int p_k長, int? p_リード長)
        {
            if (p_最小 <= 0)
            {
                return 0UL;
            }

            if (p_リード長 is not { } l_リード長 || l_リード長 <= p_k長)
            {
                return (ulong)p_最小;
            }

            var l_前段の本数 = l_リード長 - p_前k長 + 1;
            var l_今の本数 = l_リード長 - p_k長 + 1;
            return l_前段の本数 <= 0 || l_今の本数 <= 0 ? (ulong)p_最小 : (ulong)Math.Max(1L, (long)Math.Round((double)p_最小 * l_今の本数 / l_前段の本数));
        }

        /// <summary>
        /// 中央値 (空なら 0)
        /// </summary>
        /// <param name="p_値群"></param>
        /// <returns></returns>
        private static int Get_中央値(int[] p_値群)
        {
            if (p_値群.Length == 0)
            {
                return 0;
            }

            var l_並び = p_値群.Order().ToArray();
            return l_並び[l_並び.Length / 2];
        }

        /// <summary>
        /// 未観測の連続が、分岐のある継ぎ目の辺と塩基で重なるか
        /// </summary>
        /// <param name="p_連続">r-mer の窓の開始と終了</param>
        /// <param name="p_継ぎ目位置">継ぎ目の辺 ( (k+1) -mer) の開始位置</param>
        /// <param name="p_k長">継ぎ目の辺を作った k</param>
        /// <returns></returns>
        private static bool Is継ぎ目に掛かる((int A_開始, int A_終了) p_連続, IReadOnlyList<int>? p_継ぎ目位置, int p_k長)
        {
            if (p_継ぎ目位置 is null)
            {
                return false;
            }

            var l_塩基の終端 = p_連続.A_終了 + C_持ち越し検証のr長 - 1;
            foreach (var l_位置 in p_継ぎ目位置)
            {
                if (l_位置 <= l_塩基の終端 && l_位置 + p_k長 >= p_連続.A_開始)
                {
                    return true;
                }
            }

            return false;
        }

        #endregion
    }
}
