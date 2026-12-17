using System.Collections.Concurrent;
using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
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
            HashSet<(UInt128 A_上位, UInt128 A_下位)>? l_行き止まり = null;
            if (p_k長 <= TrustedKmerIndex.C_パック値のk上限)
            {
                l_行き止まり = Get_行き止まり集合(p_kmerインデックス, l_スレッド数);
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Mercy] dead-end k-mers: {l_行き止まり.Count}"));
            }

            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 256, FastqReader.Get_生リード列([.. p_引数.A_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード })]), (l_リード, _) =>
            {
                if (l_行き止まり is null || Is行き止まりを含む_1リード(l_リード, l_行き止まり, p_k長))
                {
                    V_集める_1リード(l_リード, p_kmerインデックス, p_k長, l_候補);
                }
            });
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
        /// 信頼できる k-mer のうち、どちらかの向きで出次数または入次数が 0 のものの正規形の値を集める
        /// </summary>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <returns>行き止まりの正規形の値の集合</returns>
        private static HashSet<(UInt128 A_上位, UInt128 A_下位)> Get_行き止まり集合(TrustedKmerIndex p_kmerインデックス, int p_スレッド数)
        {
            var l_結果 = new ConcurrentBag<(UInt128 A_上位, UInt128 A_下位)>();
            _ = Parallel.ForEach(p_kmerインデックス.Get_信頼kmer一覧(), new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, l_kmer =>
            {
                if (p_kmerインデックス.Get_出次数(l_kmer) == 0 || p_kmerインデックス.Get_入次数(l_kmer) == 0)
                {
                    l_結果.Add(TrustedKmerIndex.Get_正規形_値(l_kmer));
                }
            });
            return [.. l_結果];
        }

        /// <summary>
        /// リードの窓のいずれかの正規形が行き止まりの集合に入るかを調べる (曖昧塩基を含む窓は飛ばす)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_行き止まり">行き止まりの正規形の値の集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <returns>入る窓が 1 つでもあれば true</returns>
        private static bool Is行き止まりを含む_1リード(string p_リード, HashSet<(UInt128 A_上位, UInt128 A_下位)> p_行き止まり, int p_k長)
        {
            if (p_リード.Length < p_k長 + 2)
            {
                return false;
            }

            var l_窓 = new RollingKmer(p_k長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー) && p_行き止まり.Contains(l_キー))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 1 本のリードから救済候補を集める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_候補">集めた救済候補</param>
        private static void V_集める_1リード(string p_リード, TrustedKmerIndex p_kmerインデックス, int p_k長, ConcurrentDictionary<UInt128, (int A_観測数, byte[] A_kmer)> p_候補)
        {
            if (p_リード.Length < p_k長 + 2)
            {
                return;
            }

            var l_塩基列 = Util.V_変換_塩基列(p_リード);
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
                if (l_終わり < l_窓数 && l_信頼[l_終わり] && l_連の長さ <= C_救済する連の上限 && Is行き止まり同士(p_kmerインデックス, l_塩基列.AsSpan(l_インデックス - 1, p_k長), l_塩基列.AsSpan(l_終わり, p_k長)))
                {
                    for (var l_内側のインデックス = l_インデックス; l_内側のインデックス < l_終わり; l_内側のインデックス++)
                    {
                        var l_窓 = l_塩基列.AsSpan(l_内側のインデックス, p_k長);
                        var l_キー = KmerPacking.Get_正規化キー(l_窓);
                        var l_控え = l_窓.ToArray();
                        _ = p_候補.AddOrUpdate(l_キー, _ => (1, l_控え), (_, l_既存) => (l_既存.A_観測数 + 1, l_既存.A_kmer));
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
