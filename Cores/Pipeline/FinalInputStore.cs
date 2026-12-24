using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Cores.Pipeline
{
    /// <summary>
    /// 最終段に渡すものを 1 つのフォルダに書き出し、そこから最終段だけを流せるように読み戻す<br/>
    /// リードは写さず、同じものを渡されたかをハッシュで確かめる
    /// </summary>
    internal static class FinalInputStore
    {
        #region 定数

        /// <summary>
        /// 結果の値とファイルの名前を束ねる記録のファイル名
        /// </summary>
        internal const string C_記録ファイル名 = "final_input.bin";

        /// <summary>
        /// 採った結果の unitig のファイル名
        /// </summary>
        private const string C_unitigファイル名 = "unitigs.fasta";

        /// <summary>
        /// 採った結果の contig のファイル名
        /// </summary>
        private const string C_contigファイル名 = "contigs.fasta";

        /// <summary>
        /// 採った結果の scaffold のファイル名
        /// </summary>
        private const string C_scaffoldファイル名 = "scaffolds.fasta";

        /// <summary>
        /// 採った結果の GFA のファイル名
        /// </summary>
        private const string C_GFAファイル名 = "graph.gfa";

        /// <summary>
        /// ほかの k の contig のファイル名の頭 (続けて番号と拡張子が付く)
        /// </summary>
        private const string C_ほかのkのcontigの頭 = "other_contigs_";

        /// <summary>
        /// ほかの k の scaffold のファイル名の頭 (続けて番号と拡張子が付く)
        /// </summary>
        private const string C_ほかのkのscaffoldの頭 = "other_scaffolds_";

        /// <summary>
        /// FASTA の拡張子
        /// </summary>
        private const string C_FASTA拡張子 = ".fasta";

        /// <summary>
        /// リードのハッシュの区切り
        /// </summary>
        private const string C_ハッシュの区切り = "\n";

        /// <summary>
        /// 書き出し先に前の書き出しがあるときの理由
        /// </summary>
        private const string C_既に書き出しがある = "The directory already contains a final-stage input; choose a new directory";

        /// <summary>
        /// 読む先に記録が無いときの理由
        /// </summary>
        private const string C_記録が無い = "The directory does not contain a final-stage input";

        /// <summary>
        /// リードか形式の版が違うときの理由
        /// </summary>
        private const string C_リードか版が違う = "The final-stage input was written for different reads or by an incompatible version";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終段に渡すものをフォルダに書き出す
        /// </summary>
        /// <param name="p_置き場">書き出すフォルダ (無ければ作る。前の書き出しがあれば止める)</param>
        /// <param name="p_結果">最終段に渡すアセンブリ</param>
        /// <param name="p_引数">今の設定 (最終段が読む k 長を持つ)</param>
        /// <param name="p_原入力">最終段に渡す、前処理と訂正の前のリードを保持した設定</param>
        public static void V_書き出し(string p_置き場, アセンブリ実行結果 p_結果, Parameters p_引数, Parameters p_原入力)
        {
            var l_記録パス = Path.Combine(p_置き場, C_記録ファイル名);
            if (File.Exists(l_記録パス))
            {
                throw new IOException($"{C_既に書き出しがある}: {p_置き場}");
            }

            _ = Directory.CreateDirectory(p_置き場);
            var l_名前だけの結果 = p_結果 with
            {
                A_unitigパス = Get_写した名前(p_置き場, p_結果.A_unitigパス, C_unitigファイル名),
                A_contigパス = Get_写した名前(p_置き場, p_結果.A_contigパス, C_contigファイル名),
                A_scaffoldパス = p_結果.A_scaffoldパス is { } l_scaffold ? Get_写した名前(p_置き場, l_scaffold, C_scaffoldファイル名) : null,
                A_GFAパス = p_結果.A_GFAパス is { } l_GFA ? Get_写した名前(p_置き場, l_GFA, C_GFAファイル名) : null
            };
            string[] l_contig名群 = [.. p_結果.A_ほかのkのcontigパス群.Select((x, l_番号) => Get_写した名前(p_置き場, x, C_ほかのkのcontigの頭 + l_番号 + C_FASTA拡張子))];
            string[] l_scaffold名群 = [.. p_結果.A_ほかのkのscaffoldパス群.Select((x, l_番号) => Get_写した名前(p_置き場, x, C_ほかのkのscaffoldの頭 + l_番号 + C_FASTA拡張子))];
            AmbiguityRecorder.V_保存(p_置き場, p_結果.A_k長);
            AmbiguityRecorder.V_保存_履歴(p_置き場);
            MultiKCheckpoint.V_書き込み(l_記録パス, Get_リードの署名(p_原入力), l_書き込み =>
            {
                MultiKCheckpoint.V_書き込み_結果(l_書き込み, l_名前だけの結果);
                V_書き込み_評価(l_書き込み, p_結果.A_固定アンカー評価);
                V_書き込み_名前群(l_書き込み, l_contig名群);
                V_書き込み_名前群(l_書き込み, l_scaffold名群);
                l_書き込み.Write(p_引数.A_k長);
                l_書き込み.Write(AmbiguityRecorder.A_現在のk長);
            });
            Logger.V_出力(メッセージID.最終段の入力を書き出した, p_置き場);
        }

        /// <summary>
        /// 書き出した最終段の入力を読み戻し、最終段が読む大域の値も書き出したときに合わせる
        /// </summary>
        /// <param name="p_置き場">書き出したフォルダ (移してあってもよい)</param>
        /// <param name="p_引数">今の設定 (k 長を書き出したときの値にする)</param>
        /// <param name="p_原入力">最終段に渡す、前処理と訂正の前のリードを保持した設定</param>
        /// <returns>最終段に渡すアセンブリ</returns>
        public static アセンブリ実行結果 Get_読込(string p_置き場, Parameters p_引数, Parameters p_原入力)
        {
            var l_記録パス = Path.Combine(p_置き場, C_記録ファイル名);
            if (!File.Exists(l_記録パス))
            {
                throw new FileNotFoundException($"{C_記録が無い}: {p_置き場}");
            }

            アセンブリ実行結果? l_結果 = null;
            var l_k長 = 0;
            var l_記録中のk長 = 0;
            if (!MultiKCheckpoint.Is成功_読み込み(l_記録パス, Get_リードの署名(p_原入力), l_読み込み =>
            {
                var l_名前だけの結果 = MultiKCheckpoint.Get_結果(l_読み込み);
                l_結果 = l_名前だけの結果 with
                {
                    A_unitigパス = Path.Combine(p_置き場, l_名前だけの結果.A_unitigパス),
                    A_contigパス = Path.Combine(p_置き場, l_名前だけの結果.A_contigパス),
                    A_scaffoldパス = l_名前だけの結果.A_scaffoldパス is { } l_scaffold ? Path.Combine(p_置き場, l_scaffold) : null,
                    A_GFAパス = l_名前だけの結果.A_GFAパス is { } l_GFA ? Path.Combine(p_置き場, l_GFA) : null,
                    A_固定アンカー評価 = Get_評価(l_読み込み),
                    A_ほかのkのcontigパス群 = Get_パス群(l_読み込み, p_置き場),
                    A_ほかのkのscaffoldパス群 = Get_パス群(l_読み込み, p_置き場)
                };
                l_k長 = l_読み込み.ReadInt32();
                l_記録中のk長 = l_読み込み.ReadInt32();
            }) || l_結果 is null)
            {
                throw new InvalidDataException($"{C_リードか版が違う}: {p_置き場}");
            }

            p_引数.Set_推定k長(l_k長);
            AmbiguityRecorder.V_復元(p_置き場, l_結果.A_k長, l_記録中のk長);
            Logger.V_出力(メッセージID.最終段の入力を読んだ, p_置き場);
            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ファイルをフォルダに写し、写した先の名前を返す
        /// </summary>
        /// <param name="p_置き場">写す先のフォルダ</param>
        /// <param name="p_元">元のファイル</param>
        /// <param name="p_名前">写した先の名前</param>
        /// <returns>写した先の名前</returns>
        private static string Get_写した名前(string p_置き場, string p_元, string p_名前)
        {
            File.Copy(p_元, Path.Combine(p_置き場, p_名前), overwrite: true);
            return p_名前;
        }

        /// <summary>
        /// 渡されたリード (間引いたときは間引く前のもの) の中身から作る識別値
        /// </summary>
        /// <param name="p_原入力">前処理と訂正の前のリードを保持した設定</param>
        /// <returns>リードのハッシュを順に並べたもの</returns>
        private static string Get_リードの署名(Parameters p_原入力)
        {
            var l_ライブラリ群 = p_原入力.A_間引き前ライブラリ群.Count > 0 ? p_原入力.A_間引き前ライブラリ群 : p_原入力.A_ライブラリ群;
            return string.Join(C_ハッシュの区切り, l_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード, }).Select(static x => StageCheckpoint.Get_ハッシュ(x)));
        }

        /// <summary>
        /// 固定アンカーの評価を書く
        /// </summary>
        /// <param name="p_書き込み">書く先</param>
        /// <param name="p_評価">評価、無ければ null</param>
        private static void V_書き込み_評価(BinaryWriter p_書き込み, アセンブリ評価? p_評価)
        {
            p_書き込み.Write(p_評価 is not null);
            if (p_評価 is null)
            {
                return;
            }

            p_書き込み.Write(p_評価.A_期待延べ数);
            p_書き込み.Write(p_評価.A_欠損延べ数);
            p_書き込み.Write(p_評価.A_過剰延べ数);
            p_書き込み.Write(p_評価.A_総延長);
            p_書き込み.Write(p_評価.A_本数);
            p_書き込み.Write(p_評価.A_NG50);
            p_書き込み.Write(p_評価.A_環状本数);
            p_書き込み.Write(p_評価.A_環状化率);
        }

        /// <summary>
        /// 固定アンカーの評価を読む
        /// </summary>
        /// <param name="p_読み込み">読む元</param>
        /// <returns>評価、無ければ null</returns>
        private static アセンブリ評価? Get_評価(BinaryReader p_読み込み)
        {
            return p_読み込み.ReadBoolean() ? new アセンブリ評価(p_読み込み.ReadInt64(), p_読み込み.ReadInt64(), p_読み込み.ReadInt64(), p_読み込み.ReadInt64(), p_読み込み.ReadInt32(), p_読み込み.ReadInt64(), p_読み込み.ReadInt32(), p_読み込み.ReadDouble()) : null;
        }

        /// <summary>
        /// ファイルの名前の一覧を書く
        /// </summary>
        /// <param name="p_書き込み">書く先</param>
        /// <param name="p_名前群">ファイルの名前</param>
        private static void V_書き込み_名前群(BinaryWriter p_書き込み, IReadOnlyList<string> p_名前群)
        {
            p_書き込み.Write(p_名前群.Count);
            foreach (var l_名前 in p_名前群)
            {
                p_書き込み.Write(l_名前);
            }
        }

        /// <summary>
        /// ファイルの名前の一覧を読み、フォルダの中のパスにする
        /// </summary>
        /// <param name="p_読み込み">読む元</param>
        /// <param name="p_置き場">フォルダ</param>
        /// <returns>パス</returns>
        private static List<string> Get_パス群(BinaryReader p_読み込み, string p_置き場)
        {
            var l_数 = p_読み込み.ReadInt32();
            List<string> l_パス群 = new(l_数);
            for (var l_番号 = 0; l_番号 < l_数; l_番号++)
            {
                l_パス群.Add(Path.Combine(p_置き場, p_読み込み.ReadString()));
            }

            return l_パス群;
        }

        #endregion
    }
}
