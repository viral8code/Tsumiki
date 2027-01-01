using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 配列の上の k-mer を順に転がして、信頼できる k-mer 集合を引く
    /// </summary>
    internal static class SequenceKmerScanner
    {
        #region 定数

        /// <summary>
        /// 1 つのスレッドがまとめて調べる k-mer の数
        /// </summary>
        private const int C_区切りの数 = 1 << 15;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列の各位置から始まる k-mer の出現回数
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列">調べる配列 (k 以上の長さ)</param>
        /// <returns>位置ごとの出現回数、曖昧塩基を含むか集合に無ければ 0</returns>
        public static int[] Get_カバレッジ列(TrustedKmerIndex p_kmerインデックス, string p_配列)
        {
            var l_カバレッジ = new int[p_配列.Length - p_kmerインデックス.A_k長 + 1];
            V_書く_カバレッジ(p_kmerインデックス, new 配列の区間(0, 0, l_カバレッジ.Length), p_配列, l_カバレッジ);
            return l_カバレッジ;
        }

        /// <summary>
        /// 配列ごとの、各位置から始まる k-mer の出現回数を並列に求める
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">調べる配列 (どれも k 以上の長さ)</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <returns>配列ごと、位置ごとの出現回数、曖昧塩基を含むか集合に無ければ 0</returns>
        public static int[][] Get_カバレッジ列群(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            var l_カバレッジ群 = p_配列群.Select(x => new int[x.Length - p_kmerインデックス.A_k長 + 1]).ToArray();
            V_調べる_区間ごと(p_kmerインデックス, p_配列群, p_スレッド数, x => V_書く_カバレッジ(p_kmerインデックス, x, p_配列群[x.A_配列番号], l_カバレッジ群[x.A_配列番号]));
            return l_カバレッジ群;
        }

        /// <summary>
        /// 配列ごとの、k-mer の出現回数の平均を並列に求める
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">調べる配列</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <returns>配列ごとの平均、k より短ければ 0</returns>
        public static double[] Get_平均カバレッジ群(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            var l_合計群 = new ulong[p_配列群.Count];
            V_調べる_区間ごと(p_kmerインデックス, p_配列群, p_スレッド数, x =>
            {
                var l_合計 = 0UL;
                foreach (var l_番号 in Get_番号群(p_kmerインデックス, x, p_配列群[x.A_配列番号]))
                {
                    l_合計 += TrustedKmerIndex.Get_カバレッジ(p_kmerインデックス.Get_生の値(l_番号));
                }

                _ = Interlocked.Add(ref l_合計群[x.A_配列番号], l_合計);
            });
            return [.. l_合計群.Select((x, i) => p_配列群[i].Length < p_kmerインデックス.A_k長 ? 0D : (double)x / (p_配列群[i].Length - p_kmerインデックス.A_k長 + 1))];
        }

        /// <summary>
        /// 配列に出る k-mer を並列に数え、索引の出現回数の値の上位に置く (V_戻す_数 を呼ぶまで、索引の出現回数は引けない)
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">数える配列</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <returns>曖昧塩基を含まない k-mer の延べ数と、そのうち集合に無い k-mer の種類数</returns>
        public static (long A_延べ数, long A_集合に無い種類数) V_数える(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            var l_延べ数 = 0L;
            HashSet<UInt128> l_集合に無いkmer = [];
            V_調べる_区間ごと(p_kmerインデックス, p_配列群, p_スレッド数, x =>
            {
                var l_配列 = p_配列群[x.A_配列番号];
                var l_番号群 = Get_番号群(p_kmerインデックス, x, l_配列);
                var l_数 = 0L;
                List<UInt128> l_無いkmer = [];
                for (var l_番目 = 0; l_番目 < l_番号群.Length; l_番目++)
                {
                    if (p_kmerインデックス.Is成功_足す_配列の数(l_番号群[l_番目]))
                    {
                        l_数++;
                    }
                    else if (KmerPacking.Is成功_正規化キー(l_配列, x.A_開始 + l_番目, p_kmerインデックス.A_k長, out var l_鍵))
                    {
                        l_数++;
                        l_無いkmer.Add(l_鍵);
                    }
                }

                _ = Interlocked.Add(ref l_延べ数, l_数);
                lock (l_集合に無いkmer)
                {
                    l_集合に無いkmer.UnionWith(l_無いkmer);
                }
            });
            return (l_延べ数, l_集合に無いkmer.Count);
        }

        /// <summary>
        /// V_数える で索引に置いた数を、同じ配列を並列に辿って 0 に戻す
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">数えたときと同じ配列</param>
        /// <param name="p_スレッド数">並列度</param>
        public static void V_戻す_数(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            p_kmerインデックス.V_戻す_配列の数_全部(p_スレッド数);
        }

        /// <summary>
        /// 配列に出る信頼できる k-mer だけを並列に数え、索引の出現回数の値の上位に置く (V_戻す_数 を呼ぶまで、索引の出現回数は引けない)
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">数える配列</param>
        /// <param name="p_スレッド数">並列度</param>
        public static void V_数える_信頼kmer(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数)
        {
            p_kmerインデックス.V_数える_配列群(p_配列群, p_スレッド数);
        }

        /// <summary>
        /// 配列ごとの k-mer の始まる位置を、まとめて調べる数で区切る
        /// </summary>
        /// <param name="p_配列群">調べる配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>配列の順、位置の順の区間</returns>
        public static List<配列の区間> Get_区間群(IReadOnlyList<string> p_配列群, int p_k長)
        {
            List<配列の区間> l_区間群 = [];
            for (var l_配列番号 = 0; l_配列番号 < p_配列群.Count; l_配列番号++)
            {
                var l_kmer数 = p_配列群[l_配列番号].Length - p_k長 + 1;
                for (var l_開始 = 0; l_開始 < l_kmer数; l_開始 += C_区切りの数)
                {
                    l_区間群.Add(new 配列の区間(l_配列番号, l_開始, Math.Min(l_kmer数, l_開始 + C_区切りの数)));
                }
            }

            return l_区間群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列を k-mer の数で区切り、区間ごとの処理を並列に行う
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_配列群">調べる配列</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <param name="p_処理">1 区間の処理</param>
        private static void V_調べる_区間ごと(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_配列群, int p_スレッド数, Action<配列の区間> p_処理)
        {
            _ = Parallel.ForEach(Get_区間群(p_配列群, p_kmerインデックス.A_k長), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, p_処理);
        }

        /// <summary>
        /// 区間の位置から始まる k-mer の、件の番号をまとめて引く
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_区間">k-mer の始まる位置の範囲</param>
        /// <param name="p_配列">調べる配列</param>
        /// <returns>位置ごとの件の番号、曖昧塩基を含むか集合に無ければ 信頼kmer表.C_無し</returns>
        private static int[] Get_番号群(TrustedKmerIndex p_kmerインデックス, 配列の区間 p_区間, string p_配列)
        {
            var l_番号群 = new int[p_区間.A_終了 - p_区間.A_開始];
            p_kmerインデックス.V_引く_配列(p_配列, p_区間.A_開始, l_番号群);
            return l_番号群;
        }

        /// <summary>
        /// 区間の位置から始まる k-mer の出現回数を書く
        /// </summary>
        /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
        /// <param name="p_区間">k-mer の始まる位置の範囲</param>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_書く先">位置ごとの出現回数、初めは 0</param>
        private static void V_書く_カバレッジ(TrustedKmerIndex p_kmerインデックス, 配列の区間 p_区間, string p_配列, int[] p_書く先)
        {
            var l_番号群 = Get_番号群(p_kmerインデックス, p_区間, p_配列);
            for (var l_番目 = 0; l_番目 < l_番号群.Length; l_番目++)
            {
                p_書く先[p_区間.A_開始 + l_番目] = (int)Math.Min(int.MaxValue, TrustedKmerIndex.Get_カバレッジ(p_kmerインデックス.Get_生の値(l_番号群[l_番目])));
            }
        }

        #endregion
    }
}
