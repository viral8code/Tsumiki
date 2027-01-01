using System.Runtime.InteropServices;
using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// FASTQ ファイルを読み進めて TrustedKmerIndex へ k-mer を登録する処理 (曖昧塩基を無視する既定経路)
    /// </summary>
    internal static class KmerCounting
    {
        #region 定数

        /// <summary>
        /// 1 回しか出ない k-mer を残さずに数えてよいカットオフの下限
        /// </summary>
        public const ulong C_1回だけのkmerを残さないカットオフの下限 = 2UL;

        /// <summary>
        /// 圧縮したリードのファイルの拡張子
        /// </summary>
        private const string C_圧縮ファイル拡張子 = ".gz";

        /// <summary>
        /// 圧縮したファイルの 1 バイトあたりの k-mer の延べ数の見込み
        /// </summary>
        private const long C_圧縮の1バイトあたりの延べ数 = 2L;

        /// <summary>
        /// 圧縮していないファイルの、k-mer 1 件あたりのバイト数の見込み
        /// </summary>
        private const long C_平文の延べ1件あたりのバイト数 = 2L;

        #endregion

        #region 内部変数

        /// <summary>
        /// 控えから数えるときに、品質の下限で N に変えないよう渡すクオリティ (長いリードが来たら作り直す)
        /// </summary>
        private static string _下限より高いクオリティ = string.Empty;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// FASTQ を 1 本のスレッドで順に読み進めつつ、ワーカー群へ配って並列に登録する
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_Phredオフセット"></param>
        public static void V_読込_リードファイル(string p_ファイルパス, TrustedKmerIndex p_kmerインデックス, int p_Phredオフセット)
        {
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_総リード数 = 0UL;
            var l_k長 = p_kmerインデックス.A_k長;
            var l_Isパック値 = l_k長 <= TrustedKmerIndex.C_パック値のk上限;
            var l_束群 = l_Isパック値 ? Enumerable.Range(0, l_スレッド数).Select(_ => new KmerCountBatch(p_kmerインデックス)).ToArray() : null;
            var l_長い束群 = l_Isパック値 ? null : Enumerable.Range(0, l_スレッド数).Select(_ => new WideKmerCountBatch(p_kmerインデックス)).ToArray();
            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 64, Get_レコード列(p_ファイルパス, p_Phredオフセット), (l_レコード, l_ワーカー番号) =>
            {
                if (l_束群 is not null)
                {
                    V_登録_1リード_パック値(l_レコード.A_配列, l_レコード.A_クオリティ, l_束群[l_ワーカー番号], l_k長, p_Phredオフセット);
                }
                else
                {
                    V_登録_1リード_長いk(l_レコード.A_配列, l_レコード.A_クオリティ, l_長い束群![l_ワーカー番号], l_k長, p_Phredオフセット);
                }

                var l_件数 = Interlocked.Increment(ref l_総リード数);
                if (l_件数 % Consts.進捗ログ間隔 == 0UL)
                {
                    Logger.V_出力(メッセージID.リード読込の進捗, l_件数);
                }
            });
            foreach (var l_束 in l_束群 ?? [])
            {
                l_束.V_吐き出し();
            }

            foreach (var l_束 in l_長い束群 ?? [])
            {
                l_束.V_吐き出し();
            }

            p_kmerインデックス.V_数える_預かり_全部();
            Logger.V_出力(メッセージID.リード読込完了, l_総リード数, Path.GetFileName(p_ファイルパス));
        }

        /// <summary>
        /// リードの k-mer を数え、出現回数ごとの種類数だけを返す
        /// </summary>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_ファイル群">リードのファイルと、その Phred オフセット</param>
        /// <returns>度数分布</returns>
        public static Dictionary<ulong, long> Get_度数分布(string p_一時ディレクトリ, int p_k長, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            return Get_数えた結果(p_一時ディレクトリ, p_k長, p_ファイル群, p_Is1回も残す: false, p_Is度数だけ: true).A_度数分布;
        }

        /// <summary>
        /// k-mer を数えてカットオフを決めた索引を作る (カットオフが 2 未満で明示されていなければ 1 回しか出ない k-mer を残さずに数え、決まったカットオフが 2 未満なら残して数え直す)
        /// </summary>
        /// <param name="p_一時ディレクトリ">カウンタの置き場</param>
        /// <param name="p_k長">数える k-mer の長さ</param>
        /// <param name="p_ファイル群">リードのファイルのパスと Phred オフセット</param>
        /// <param name="p_設定">カットオフを読み書きする設定</param>
        /// <returns>カットオフを決めた (まだ掛けていない) 索引</returns>
        public static TrustedKmerIndex Get_カットオフを決めた索引(string p_一時ディレクトリ, int p_k長, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群, Parameters p_設定)
        {
            var l_Is残さない = !p_設定.A_Iskmerカットオフ明示指定 || p_設定.A_kmerカットオフ >= C_1回だけのkmerを残さないカットオフの下限;
            var l_索引 = Get_数えた索引(p_一時ディレクトリ, p_k長, p_ファイル群, !l_Is残さない);
            KmerCutoffSelector.V_解決_kmerカットオフ(p_設定, l_索引);
            if (!l_Is残さない || p_設定.A_kmerカットオフ >= C_1回だけのkmerを残さないカットオフの下限)
            {
                return l_索引;
            }

            l_索引.Dispose();
            l_索引 = Get_数えた索引(p_一時ディレクトリ, p_k長, p_ファイル群, true);
            KmerCutoffSelector.V_解決_kmerカットオフ(p_設定, l_索引);
            return l_索引;
        }

        /// <summary>
        /// 設定の全ライブラリのリードの k-mer を数えてカットオフを決めた索引を作る
        /// </summary>
        /// <param name="p_一時ディレクトリ">カウンタの置き場</param>
        /// <param name="p_k長">数える k-mer の長さ</param>
        /// <param name="p_引数">リードのファイルを持ち、カットオフを読み書きする設定</param>
        /// <param name="p_Is進行状況出力">リードのファイルごとの読込開始の行を出すか</param>
        /// <returns>カットオフを決めた (まだ掛けていない) 索引</returns>
        public static TrustedKmerIndex Get_カットオフを決めた索引_リードペア(string p_一時ディレクトリ, int p_k長, Parameters p_引数, bool p_Is進行状況出力 = false)
        {
            if (p_Is進行状況出力)
            {
                foreach (var (_, l_逆リード) in p_引数.A_ライブラリ群)
                {
                    var l_Isペアエンド = !string.IsNullOrWhiteSpace(l_逆リード);
                    Logger.V_出力(l_Isペアエンド ? メッセージID.リード1の読込開始 : メッセージID.単一リードの読込開始);
                    if (l_Isペアエンド)
                    {
                        Logger.V_出力(メッセージID.リード2の読込開始);
                    }
                }
            }

            return Get_カットオフを決めた索引(p_一時ディレクトリ, p_k長, Get_ファイル群(p_引数), p_引数);
        }

        /// <summary>
        /// 設定の全ライブラリのリードのファイルを、Phred オフセットと組にして並べる
        /// </summary>
        /// <param name="p_引数">ライブラリを持つ設定</param>
        /// <returns>(R1, Phred)・(R2, Phred) をライブラリの順に並べたもの</returns>
        public static List<(string A_パス, int A_Phredオフセット)> Get_ファイル群(Parameters p_引数)
        {
            List<(string A_パス, int A_Phredオフセット)> l_ファイル群 = [];
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                var l_Phred = p_引数.Get_Phredオフセット(l_引);
                l_ファイル群.Add((l_順リード, l_Phred));
                if (!string.IsNullOrWhiteSpace(l_逆リード))
                {
                    l_ファイル群.Add((l_逆リード, l_Phred));
                }
            }

            return l_ファイル群;
        }

        /// <summary>
        /// リード 1 (・指定があればリード 2) の k-mer を、1 つずつ TrustedKmerIndex へ登録する
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_Is進行状況出力"></param>
        public static void V_読込_リードペア(Parameters p_引数, TrustedKmerIndex p_kmerインデックス, bool p_Is進行状況出力 = false)
        {
            using var l_計測 = new StageTimer($"kmer-count k={p_引数.A_k長}");
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                var l_Phred = p_引数.Get_Phredオフセット(l_引);
                var l_Isペアエンド = !string.IsNullOrWhiteSpace(l_逆リード);
                if (p_Is進行状況出力)
                {
                    Logger.V_出力(l_Isペアエンド ? メッセージID.リード1の読込開始 : メッセージID.単一リードの読込開始);
                }

                if (!l_Isペアエンド)
                {
                    V_読込_リードファイル(l_順リード, p_kmerインデックス, l_Phred);
                    continue;
                }

                if (p_Is進行状況出力)
                {
                    Logger.V_出力(メッセージID.リード2の読込開始);
                }

                Parallel.Invoke(() => V_読込_リードファイル(l_順リード, p_kmerインデックス, l_Phred), () => V_読込_リードファイル(l_逆リード!, p_kmerインデックス, l_Phred));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基列とクオリティを順に返す (品質がどれも下限以上と分かっている控えがあれば、控えの塩基列と下限より高いクオリティを返す)
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <param name="p_Phredオフセット"></param>
        /// <returns></returns>
        private static IEnumerable<(string A_配列, string A_クオリティ)> Get_レコード列(string p_ファイルパス, int p_Phredオフセット)
        {
            var l_控え = 塩基列控え.Get_品質の下限を満たす控えの塩基列(p_ファイルパス, p_Phredオフセット + ConfigurationManager.A_実行時引数.A_クオリティカットオフ);
            return l_控え is null ? Get_FASTQのレコード列(p_ファイルパス) : l_控え.Select(static x => (x, Get_下限より高いクオリティ(x.Length)));
        }

        /// <summary>
        /// どの下限より高い文字だけでできた、長さが足りるクオリティ (長さが足りなければ作り直す)
        /// </summary>
        /// <param name="p_長さ">要る長さ</param>
        /// <returns></returns>
        private static string Get_下限より高いクオリティ(int p_長さ)
        {
            var l_クオリティ = Volatile.Read(ref _下限より高いクオリティ);
            if (l_クオリティ.Length < p_長さ)
            {
                l_クオリティ = new string(char.MaxValue, Math.Max(p_長さ, l_クオリティ.Length * 2));
                Volatile.Write(ref _下限より高いクオリティ, l_クオリティ);
            }

            return l_クオリティ;
        }

        /// <summary>
        /// FASTQ を順に読み進めて塩基列とクオリティを返す
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <returns></returns>
        private static IEnumerable<(string A_配列, string A_クオリティ)> Get_FASTQのレコード列(string p_ファイルパス)
        {
            using var l_読み込み = new FastqReader(p_ファイルパス);
            while (l_読み込み.Has続き())
            {
                var (_, l_配列, l_クオリティ) = l_読み込み.Get_次のレコード();
                yield return (l_配列, l_クオリティ);
            }
        }

        /// <summary>
        /// 1 リード分の k-mer を、正規形のパック値を転がしながら束へ溜める (k &lt;= 128)
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ"></param>
        /// <param name="p_束"></param>
        /// <param name="p_k長">索引の k 長</param>
        /// <param name="p_Phredオフセット"></param>
        private static void V_登録_1リード_パック値(string p_配列, string p_クオリティ, KmerCountBatch p_束, int p_k長, int p_Phredオフセット)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            var l_品質下限 = p_Phredオフセット + ConfigurationManager.A_実行時引数.A_クオリティカットオフ;
            var l_窓 = new RollingKmer(p_k長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_塩基 = p_クオリティ[l_配列の位置] < l_品質下限 ? 'N' : p_配列[l_配列の位置];
                if (!l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    continue;
                }

                p_束.V_追加(l_キー.A_上位, l_キー.A_下位);
            }

        }

        /// <summary>
        /// 1 リード分の k-mer を、正準キーを転がしながら束へ溜める (k &gt; 128)
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ"></param>
        /// <param name="p_束"></param>
        /// <param name="p_k長">索引の k 長</param>
        /// <param name="p_Phredオフセット"></param>
        private static void V_登録_1リード_長いk(string p_配列, string p_クオリティ, WideKmerCountBatch p_束, int p_k長, int p_Phredオフセット)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            var l_品質下限 = p_Phredオフセット + ConfigurationManager.A_実行時引数.A_クオリティカットオフ;
            var l_窓 = new WideRollingKmer(p_k長);
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_塩基 = p_クオリティ[l_配列の位置] < l_品質下限 ? 'N' : p_配列[l_配列の位置];
                if (!l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    continue;
                }

                p_束.V_追加(l_キー);
            }

        }

        /// <summary>
        /// リードの k-mer を束に分けて数え、カットオフを掛ける前の索引を作る
        /// </summary>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_ファイル群">リードのファイルと、その Phred オフセット</param>
        /// <param name="p_Is1回も残す">1 回しか出ない k-mer も残すか</param>
        /// <returns>数えた索引</returns>
        internal static TrustedKmerIndex Get_数えた索引(string p_一時ディレクトリ, int p_k長, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群, bool p_Is1回も残す)
        {
            return new TrustedKmerIndex(p_一時ディレクトリ, p_k長, Get_数えた結果(p_一時ディレクトリ, p_k長, p_ファイル群, p_Is1回も残す, p_Is度数だけ: false));
        }

        /// <summary>
        /// リードの k-mer を、束に分けて数える
        /// </summary>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_ファイル群">リードのファイルと、その Phred オフセット</param>
        /// <param name="p_Is1回も残す">1 回しか出ない k-mer も渡すか</param>
        /// <param name="p_Is度数だけ">度数分布だけを求めるか</param>
        /// <returns>数えた結果</returns>
        private static 数えた結果 Get_数えた結果(string p_一時ディレクトリ, int p_k長, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群, bool p_Is1回も残す, bool p_Is度数だけ)
        {
            using var l_計測 = new StageTimer($"kmer-count k={p_k長}");
            メモリの返却.V_返す();
            var l_設定 = ConfigurationManager.A_実行時引数;
            var l_置いたリード = PlacedReadStore.Get_使える分(p_ファイル群);
            var l_組の数 = SuperKmerCounter.Get_組の数((long)(Get_延べ数の見込み(p_ファイル群) * (l_置いたリード?.A_残りの割合 ?? 1D)), l_設定.A_メモリ予算バイト数);
            var l_読んだ回数 = new int[p_ファイル群.Count];
            var l_レコード群 = p_ファイル群.Select((x, i) => ((Func<IEnumerable<(string A_配列, string A_クオリティ)>>)(() => Get_進捗を出すレコード列(x.A_パス, l_置いたリード is null ? Get_レコード列(x.A_パス, x.A_Phredオフセット) : 塩基列控え.Get_控えの塩基列(l_置いたリード.A_残りの控えパス群[i]).Select(static y => (y, Get_下限より高いクオリティ(y.Length))), l_読んだ回数[i]++ == 0)), x.A_Phredオフセット + l_設定.A_クオリティカットオフ)).ToList();
            var l_結果 = SuperKmerCounter.Get_数えた結果(l_レコード群, p_k長, l_組の数, Math.Max(1, l_設定.A_スレッド数), p_Is1回も残す, p_Is度数だけ, p_一時ディレクトリ, l_置いたリード);
            Logger.V_出力(メッセージID.束に分けて数えたkmer, l_結果.A_通しの数, l_結果.A_残さなかった数);
            return l_結果;
        }

        /// <summary>
        /// リードを順に返しながら、初めの回だけ読んだ本数をログに出す
        /// </summary>
        /// <param name="p_ファイルパス"></param>
        /// <param name="p_レコード列"></param>
        /// <param name="p_Is進捗を出す"></param>
        /// <returns></returns>
        private static IEnumerable<(string A_配列, string A_クオリティ)> Get_進捗を出すレコード列(string p_ファイルパス, IEnumerable<(string A_配列, string A_クオリティ)> p_レコード列, bool p_Is進捗を出す)
        {
            var l_本数 = 0UL;
            foreach (var l_レコード in p_レコード列)
            {
                yield return l_レコード;
                if (++l_本数 % Consts.進捗ログ間隔 == 0UL && p_Is進捗を出す)
                {
                    Logger.V_出力(メッセージID.リード読込の進捗, l_本数);
                }
            }

            if (p_Is進捗を出す)
            {
                Logger.V_出力(メッセージID.リード読込完了, l_本数, Path.GetFileName(p_ファイルパス));
            }
        }

        /// <summary>
        /// ファイルの大きさから、数える k-mer の延べ数を見込む
        /// </summary>
        /// <param name="p_ファイル群">リードのファイルのパスと Phred オフセット</param>
        /// <returns>延べ数の見込み</returns>
        private static long Get_延べ数の見込み(IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            return p_ファイル群.Sum(x => x.A_パス.EndsWith(C_圧縮ファイル拡張子, StringComparison.OrdinalIgnoreCase) ? 中間データ置き場.Get_長さ(x.A_パス) * C_圧縮の1バイトあたりの延べ数 : 中間データ置き場.Get_長さ(x.A_パス) / C_平文の延べ1件あたりのバイト数);
        }

        #endregion
    }
}
