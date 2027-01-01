using System.Collections.Concurrent;
using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// カットオフで落ちた k-mer のうち、リードの中で信頼できる k-mer に挟まれているものを救い上げる
    /// </summary>
    internal static class MercyKmerRescuer
    {
        #region 定数

        /// <summary>
        /// 救済の対象とする、信頼できない窓の連続長の上限
        /// </summary>
        private const int C_救済する連の上限 = 8;

        /// <summary>
        /// 救済に必要な観測回数
        /// </summary>
        private const int C_救済に必要な観測数 = 2;

        /// <summary>
        /// 置いたリードの片を一度に見る窓の数
        /// </summary>
        private const int C_一度に見る窓数 = 512;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 落ちた k-mer を救済し、実際に足した件数を返す
        /// </summary>
        /// <param name="p_引数">実行時引数</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <returns>救済して足した k-mer の件数</returns>
        public static int Get_救済数(Parameters p_引数, TrustedKmerIndex p_kmerインデックス, int p_k長)
        {
            using var l_計測 = new StageTimer($"mercy k={p_k長}");
            ConcurrentDictionary<UInt128, (int A_観測数, byte[] A_kmer)> l_候補 = [];
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_行き止まり = new 行き止まりの集合(p_kmerインデックス.Get_行き止まり一覧(), p_k長);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Mercy] dead-end k-mers: {l_行き止まり.A_件数}"));

            var l_置いたリード = PlacedReadStore.Get_使える分(KmerCounting.Get_ファイル群(p_引数));
            var l_リード列 = l_置いたリード?.A_残りの控えパス群.SelectMany(塩基列控え.Get_控えの塩基列) ?? FastqReader.Get_生リード列([.. p_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード })]);
            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 256, l_リード列, (l_リード, _) =>
            {
                if (l_行き止まり.Is含む(l_リード))
                {
                    V_集める_1リード(l_リード, p_kmerインデックス, p_k長, l_候補, static (_, _) => 1);
                }
            });
            if (l_置いたリード is not null)
            {
                V_集める_置いたリード(l_置いたリード, p_kmerインデックス, p_k長, l_行き止まり, l_候補, l_スレッド数);
            }

            var l_追加数 = 0;
            foreach (var (_, l_候補中身) in l_候補.OrderBy(x => x.Key))
            {
                if (l_候補中身.A_観測数 < C_救済に必要な観測数)
                {
                    continue;
                }

                if (p_kmerインデックス.Is成功_追加_信頼kmer(l_候補中身.A_kmer, (ulong)l_候補中身.A_観測数))
                {
                    l_追加数++;
                }
            }

            Logger.V_出力(メッセージID.救済したkmer数, l_追加数, l_候補.Count);
            return l_追加数;
        }

        /// <summary>
        /// 救済する連の左の信頼 k-mer に他の出口が無く、右の信頼 k-mer に他の入口が無いか
        /// </summary>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_左">連の直前の信頼できる k-mer</param>
        /// <param name="p_右">連の直後の信頼できる k-mer</param>
        /// <returns>両側とも行き止まりなら true</returns>
        public static bool Is行き止まり同士(TrustedKmerIndex p_kmerインデックス, Span<byte> p_左, Span<byte> p_右)
        {
            return p_kmerインデックス.Get_出次数(p_左) == 0 && p_kmerインデックス.Get_入次数(p_右) == 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 片に置いたリードから救済候補を集める (片を窓の重なりを付けて切り、連と両脇の窓を丸ごと含むリードの本数を数える)
        /// </summary>
        /// <param name="p_置いたリード"></param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_行き止まり"></param>
        /// <param name="p_候補">集めた救済候補</param>
        /// <param name="p_スレッド数"></param>
        private static void V_集める_置いたリード(置いたリード p_置いたリード, TrustedKmerIndex p_kmerインデックス, int p_k長, 行き止まりの集合 p_行き止まり, ConcurrentDictionary<UInt128, (int A_観測数, byte[] A_kmer)> p_候補, int p_スレッド数)
        {
            var l_切れ端群 = Enumerable.Range(0, p_置いたリード.A_片群.Count).SelectMany(x => Get_開始位置群(p_置いたリード.A_片群[x].Length - p_k長 + 1).Select(y => (A_片番号: x, A_開始: y)));
            ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * 256, l_切れ端群, (l_切れ端, _) =>
            {
                var (l_片番号, l_開始) = l_切れ端;
                var l_片 = p_置いたリード.A_片群[l_片番号];
                var l_配列 = l_片.Substring(l_開始, Math.Min(C_一度に見る窓数 + C_救済する連の上限 + 1 + p_k長, l_片.Length - l_開始));
                if (p_行き止まり.Is含む(l_配列))
                {
                    V_集める_1リード(l_配列, p_kmerインデックス, p_k長, p_候補, (l_左の窓, l_右の窓) => l_左の窓 >= C_一度に見る窓数 ? 0 : p_置いたリード.Get_含む本数(l_片番号, l_開始 + l_左の窓, l_開始 + l_右の窓 + p_k長));
                }
            });
        }

        /// <summary>
        /// 一度に見る窓の数ごとの開始位置
        /// </summary>
        /// <param name="p_窓数">片の窓の数</param>
        /// <returns></returns>
        private static IEnumerable<int> Get_開始位置群(int p_窓数)
        {
            for (var l_開始 = 0; l_開始 < p_窓数; l_開始 += C_一度に見る窓数)
            {
                yield return l_開始;
            }
        }

        /// <summary>
        /// 1 本のリードから救済候補を集める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_候補">集めた救済候補</param>
        /// <param name="p_観測数">連の直前と直後の窓の番号から、足す観測数を返す処理</param>
        private static void V_集める_1リード(string p_リード, TrustedKmerIndex p_kmerインデックス, int p_k長, ConcurrentDictionary<UInt128, (int A_観測数, byte[] A_kmer)> p_候補, Func<int, int, int> p_観測数)
        {
            if (p_リード.Length < p_k長 + 2)
            {
                return;
            }

            var l_塩基列 = 塩基の変換.Get_塩基ID列(p_リード);
            var l_窓数 = l_塩基列.Length - p_k長 + 1;
            var l_有効 = new bool[l_窓数];
            var l_信頼 = new bool[l_窓数];
            if (p_k長 <= TrustedKmerIndex.C_パック値のk上限)
            {
                V_判定_窓_パック(p_リード, p_kmerインデックス, p_k長, l_有効, l_信頼);
            }
            else
            {
                V_判定_窓(l_塩基列, p_kmerインデックス, p_k長, l_有効, l_信頼);
            }

            for (var l_インデックス = 1; l_インデックス < l_窓数 - 1; l_インデックス++)
            {
                if (l_信頼[l_インデックス] || !l_有効[l_インデックス] || !l_信頼[l_インデックス - 1])
                {
                    continue;
                }

                var l_終わり = l_インデックス;
                while (l_終わり < l_窓数 && !l_信頼[l_終わり] && l_有効[l_終わり])
                {
                    l_終わり++;
                }

                var l_連の長さ = l_終わり - l_インデックス;
                if (l_終わり < l_窓数 && l_信頼[l_終わり] && l_連の長さ <= C_救済する連の上限 && Is行き止まり同士(p_kmerインデックス, l_塩基列.AsSpan(l_インデックス - 1, p_k長), l_塩基列.AsSpan(l_終わり, p_k長)) && p_観測数(l_インデックス - 1, l_終わり) is var l_観測数 and > 0)
                {
                    for (var l_内側のインデックス = l_インデックス; l_内側のインデックス < l_終わり; l_内側のインデックス++)
                    {
                        var l_窓 = l_塩基列.AsSpan(l_内側のインデックス, p_k長);
                        var l_キー = KmerPacking.Get_正規化キー(l_窓);
                        var l_控え = l_窓.ToArray();
                        _ = p_候補.AddOrUpdate(l_キー, _ => (l_観測数, l_控え), (_, l_既存) => (l_既存.A_観測数 + l_観測数, l_既存.A_kmer));
                    }
                }

                l_インデックス = l_終わり;
            }
        }

        /// <summary>
        /// 各窓が曖昧塩基を含まないか、信頼できる k-mer かを、転がしたパック値で判定する (k &lt;= 128)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_有効">曖昧塩基を含まない窓</param>
        /// <param name="p_信頼">信頼できる k-mer の窓</param>
        private static void V_判定_窓_パック(string p_リード, TrustedKmerIndex p_kmerインデックス, int p_k長, bool[] p_有効, bool[] p_信頼)
        {
            var l_窓 = new RollingKmer(p_k長);
            for (var l_リードの位置 = 0; l_リードの位置 < p_リード.Length; l_リードの位置++)
            {
                if (!l_窓.Is成功_追加(p_リード[l_リードの位置], out var l_キー))
                {
                    continue;
                }

                var l_開始 = l_リードの位置 - p_k長 + 1;
                p_有効[l_開始] = true;
                p_信頼[l_開始] = p_kmerインデックス.Haskmer_正規形(l_キー.A_上位, l_キー.A_下位);
            }
        }

        /// <summary>
        /// 各窓が曖昧塩基を含まないか、信頼できる k-mer かを判定する
        /// </summary>
        /// <param name="p_塩基列">リードの塩基 ID 列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_有効">曖昧塩基を含まない窓</param>
        /// <param name="p_信頼">信頼できる k-mer の窓</param>
        private static void V_判定_窓(byte[] p_塩基列, TrustedKmerIndex p_kmerインデックス, int p_k長, bool[] p_有効, bool[] p_信頼)
        {
            var l_曖昧数 = 0;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                if (p_塩基列[l_位置] is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_曖昧数++;
                }
            }

            for (var l_有効の番号 = 0; l_有効の番号 < p_有効.Length; l_有効の番号++)
            {
                if (l_有効の番号 > 0)
                {
                    if (p_塩基列[l_有効の番号 - 1] is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_曖昧数--;
                    }

                    if (p_塩基列[l_有効の番号 + p_k長 - 1] is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        l_曖昧数++;
                    }
                }

                p_有効[l_有効の番号] = l_曖昧数 == 0;
                p_信頼[l_有効の番号] = p_有効[l_有効の番号] && p_kmerインデックス.Haskmer(p_塩基列.AsSpan(l_有効の番号, p_k長));
            }
        }

        #endregion
    }
}
