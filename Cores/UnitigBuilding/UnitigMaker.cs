using System.Runtime.InteropServices;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 信頼できる k-mer 集合の中を walk して、分岐を持たない 1 本の配列を作る
    /// </summary>
    /// <param name="p_kmerインデックス">信頼できる k-mer 集合</param>
    internal class UnitigMaker(TrustedKmerIndex p_kmerインデックス)
    {
        #region 内部変数

        /// <summary>
        /// kmer インデックス
        /// </summary>
        private readonly TrustedKmerIndex _kmerインデックス = p_kmerインデックス;

        /// <summary>
        /// 訪問済み パック
        /// </summary>
        private readonly HashSet<UInt128> _訪問済み_パック = [];

        /// <summary>
        /// 訪問済み (k &gt; 64、向きそのまま)
        /// </summary>
        private readonly HashSet<KmerKey> _訪問済み_大 = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 各開始 k-mer からの walk を並列に実行し、開始 k-mer と同じ順で結果を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_開始kmer"></param>
        /// <param name="p_Is折り返しで止める">次の k-mer が今の k-mer の逆相補なら止めるか (環を 1 周する走査だけ偽)</param>
        /// <returns></returns>
        public static string[] Get_walk結果(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<byte[]> p_開始kmer, bool p_Is折り返しで止める = true)
        {
            return [.. Get_走査結果群(p_kmerインデックス, p_開始kmer, p_Is折り返しで止める).Select(static x => x.A_配列)];
        }

        /// <summary>
        /// 各開始 k-mer からの walk を並列に実行し、開始 k-mer と同じ順で、配列と平均カバレッジを返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_開始kmer"></param>
        /// <param name="p_Is折り返しで止める">次の k-mer が今の k-mer の逆相補なら止めるか (環を 1 周する走査だけ偽)</param>
        /// <returns></returns>
        public static 走査結果[] Get_走査結果群(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<byte[]> p_開始kmer, bool p_Is折り返しで止める = true)
        {
            p_kmerインデックス.V_用意_隣の印();
            var l_結果 = new 走査結果[p_開始kmer.Count];
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            _ = Parallel.For(0, p_開始kmer.Count, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, () => new UnitigWalk(p_kmerインデックス, p_Is折り返しで止める), (i, _, l_walk) =>
            {
                l_結果[i] = l_walk.Get_走査結果(p_開始kmer[i]);
                return l_walk;
            }, _ =>
            {
            });
            return l_結果;
        }

        /// <summary>
        /// 開始 k-mer から walk して unitig を返す (自分の逆相補への折り返しでも止まる)
        /// </summary>
        /// <param name="p_開始kmer">walk を始める k-mer</param>
        /// <returns>組み上がった unitig</returns>
        public Unitig Get_Unitig(Span<byte> p_開始kmer)
        {
            var l_k長 = this._kmerインデックス.A_k長;
            var l_Isパック経路使用 = l_k長 <= 64;
            this._訪問済み_パック.Clear();
            this._訪問済み_大.Clear();
            List<byte> l_配列 = [.. p_開始kmer];
            while (true)
            {
                var l_現在のkmer = CollectionsMarshal.AsSpan(l_配列)[(l_配列.Count - l_k長)..];
                var l_Is未訪問 = l_Isパック経路使用 ? this._訪問済み_パック.Add(Get_パック(l_現在のkmer)) : this._訪問済み_大.Add(new KmerKey(l_現在のkmer));
                if (!l_Is未訪問)
                {
                    l_配列.RemoveAt(l_配列.Count - 1);
                    break;
                }

                l_配列.Add(0);
                byte l_次の塩基 = 0;
                var l_候補数 = 0;
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    l_配列[^1] = l_塩基;
                    if (this._kmerインデックス.Haskmer(CollectionsMarshal.AsSpan(l_配列)[(l_配列.Count - l_k長)..]))
                    {
                        l_候補数++;
                        if (l_候補数 > 1)
                        {
                            break;
                        }

                        l_次の塩基 = l_塩基;
                    }
                }

                if (l_候補数 != 1)
                {
                    l_配列.RemoveAt(l_配列.Count - 1);
                    break;
                }

                l_配列[^1] = l_次の塩基;
                if (Is折り返し(CollectionsMarshal.AsSpan(l_配列)[(l_配列.Count - l_k長 - 1)..]) || this._kmerインデックス.Get_入次数(CollectionsMarshal.AsSpan(l_配列)[(l_配列.Count - l_k長)..]) != 1)
                {
                    l_配列.RemoveAt(l_配列.Count - 1);
                    break;
                }
            }

            return new Unitig(l_配列.GetHashCode(), string.Join(string.Empty, l_配列.Select(Util.V_変換_塩基文字)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 続く 2 つの k-mer の、後ろが前の逆相補か (2 つを重ねた k + 1 塩基が、自分の逆相補と同じか)
        /// </summary>
        /// <param name="p_配列">続く 2 つの k-mer を重ねた、k + 1 個の塩基 ID</param>
        /// <returns>折り返しなら true</returns>
        private static bool Is折り返し(ReadOnlySpan<byte> p_配列)
        {
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                if (p_配列[l_位置] + p_配列[^(l_位置 + 1)] != Consts.塩基ID.A + Consts.塩基ID.T)
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// k-mer (塩基 ID 1-4、長さ 64 以下) を 2 bit/塩基で UInt128 にパックする
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        private static UInt128 Get_パック(ReadOnlySpan<byte> p_kmer)
        {
            UInt128 l_値 = 0;
            foreach (var l_塩基ID in p_kmer)
            {
                l_値 = (l_値 << 2) | (UInt128)(l_塩基ID - 1);
            }

            return l_値;
        }

        #endregion
    }
}
