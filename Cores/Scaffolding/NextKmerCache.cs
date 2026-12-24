using System.Collections.Concurrent;
using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// リードで続く次の k-mer と出現数を、一度数えたら覚えて使い回す (多コピーの反復では、多くの端が同じ k-mer を辿る)<br/>
    /// 覚えるかどうかで結果は変わらない。複数のスレッドから使える
    /// </summary>
    /// <param name="p_索引">リードの索引</param>
    internal sealed class NextKmerCache(ReadMinimizerIndex p_索引)
    {
        #region 定数

        /// <summary>
        /// 出現数を数える上限 (枝の比べ方が変わらない程度に大きくする)
        /// </summary>
        private const int C_出現数の上限 = 1_000;

        /// <summary>
        /// 覚える k-mer の数の上限 (超えた分は毎回数える)
        /// </summary>
        private const int C_覚える数の上限 = 200_000;

        /// <summary>
        /// 枝分かれで、最も多い枝の出現数のこの分の 1 に満たない枝を捨てる
        /// </summary>
        private const int C_捨てる枝の比 = 10;

        #endregion

        #region フィールド

        /// <summary>
        /// 数えた k-mer から、出現した次の k-mer と出現数への表
        /// </summary>
        private readonly ConcurrentDictionary<string, (string A_kmer, int A_数)[]> _数えた続き = [];

        /// <summary>
        /// 覚えた k-mer の数
        /// </summary>
        private int _覚えた数;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer がリードに出てくる数を、上限まで数える
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <param name="p_上限">ここまで数えたら打ち切る</param>
        /// <returns>出現数</returns>
        public int Get_出現数(ReadOnlySpan<char> p_kmer, int p_上限)
        {
            return p_索引.Get_出現数(p_kmer, p_上限);
        }

        /// <summary>
        /// リードで続く次の k-mer を求める (出現数が下限に足りないものと、最も多い枝に比べて少ないものは捨てる)
        /// </summary>
        /// <param name="p_kmer">今の k-mer</param>
        /// <param name="p_出現数の下限">辿ってよい k-mer のリードでの出現数の下限 (1 以上)</param>
        /// <returns>次の k-mer</returns>
        public List<string> Get_次のkmer群(string p_kmer, int p_出現数の下限)
        {
            if (!this._数えた続き.TryGetValue(p_kmer, out var l_続き群))
            {
                l_続き群 = [.. p_索引.Get_続く塩基の数(p_kmer.AsSpan(1)).Select((x, i) => (A_塩基: Consts.塩基文字[i], A_数: Math.Min(x, C_出現数の上限))).Where(static x => x.A_数 > 0).Select(x => (string.Concat(p_kmer.AsSpan(1), [x.A_塩基]), x.A_数))];
                if (Volatile.Read(ref this._覚えた数) < C_覚える数の上限 && this._数えた続き.TryAdd(p_kmer, l_続き群))
                {
                    _ = Interlocked.Increment(ref this._覚えた数);
                }
            }

            var l_最多 = l_続き群.Length == 0 ? 0 : l_続き群.Max(static x => x.A_数);
            return [.. l_続き群.Where(x => x.A_数 >= p_出現数の下限 && x.A_数 * C_捨てる枝の比 >= l_最多).Select(static x => x.A_kmer)];
        }

        #endregion
    }
}
