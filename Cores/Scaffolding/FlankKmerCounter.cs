using System.Runtime.InteropServices;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// N の列の両脇に触れるリードの k-mer を、逆相補と比べて小さいほうの値で数える (FlankReadPathFiller と ConfidentBaseFiller で使う)
    /// </summary>
    internal static class FlankKmerCounter
    {
        #region 定数

        /// <summary>
        /// 確かな塩基に要る品質 (Phred)
        /// </summary>
        private const int C_確かな品質 = 20;

        /// <summary>
        /// 品質を見ずに確かとみなす出現数の下限
        /// </summary>
        private const int C_確かとみなす数 = 2;

        /// <summary>
        /// 塩基 1 つを表すビット数
        /// </summary>
        private const int C_塩基のビット数 = 2;

        /// <summary>
        /// 塩基 1 つのビットのマスク
        /// </summary>
        private const ulong C_塩基のマスク = 3UL;

        /// <summary>
        /// 2 ビットの値の順に並べた塩基
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リード群の k-mer を数える
        /// </summary>
        /// <param name="p_リード群">リードの配列と Phred 値</param>
        /// <param name="p_k長">k-mer の長さ (31 以下の奇数)</param>
        /// <returns>逆相補と比べて小さいほうの値から、出現数と、全部の塩基が確かなリードに出るかを引く表</returns>
        public static Dictionary<ulong, (int A_数, bool A_Is確か)> Get_数えた表(IReadOnlyList<(string A_配列, byte[] A_品質)> p_リード群, int p_k長)
        {
            var l_マスク = (1UL << (C_塩基のビット数 * p_k長)) - 1UL;
            var l_先頭のずれ = C_塩基のビット数 * (p_k長 - 1);
            Dictionary<ulong, (int A_数, bool A_Is確か)> l_表 = [];
            foreach (var (l_配列, l_品質) in p_リード群)
            {
                var (l_順, l_逆) = (0UL, 0UL);
                var (l_連続, l_確かな連続) = (0, 0);
                for (var l_位置 = 0; l_位置 < l_配列.Length; l_位置++)
                {
                    var l_塩基番号 = C_塩基.IndexOf(l_配列[l_位置], StringComparison.Ordinal);
                    if (l_塩基番号 < 0)
                    {
                        (l_連続, l_確かな連続) = (0, 0);
                        continue;
                    }

                    l_順 = ((l_順 << C_塩基のビット数) & l_マスク) | (uint)l_塩基番号;
                    l_逆 = (l_逆 >> C_塩基のビット数) | ((C_塩基のマスク - (uint)l_塩基番号) << l_先頭のずれ);
                    l_連続++;
                    l_確かな連続 = l_品質[l_位置] >= C_確かな品質 ? l_確かな連続 + 1 : 0;
                    if (l_連続 >= p_k長)
                    {
                        ref var l_記録 = ref CollectionsMarshal.GetValueRefOrAddDefault(l_表, Math.Min(l_順, l_逆), out _);
                        l_記録 = (l_記録.A_数 + 1, l_記録.A_Is確か || l_確かな連続 >= p_k長);
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 数えた表の k-mer を、両方の向きで集める
        /// </summary>
        /// <param name="p_表">数えた表</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_Is確かなものだけ">2 回以上出るか、全部の塩基が確かなリードに出るものだけにするか</param>
        /// <returns>両方の向きの k-mer</returns>
        public static HashSet<ulong> Get_両方の向き(Dictionary<ulong, (int A_数, bool A_Is確か)> p_表, int p_k長, bool p_Is確かなものだけ)
        {
            return Get_両方の向き(p_表.Where(x => !p_Is確かなものだけ || x.Value.A_Is確か || x.Value.A_数 >= C_確かとみなす数).Select(static x => x.Key), p_k長);
        }

        /// <summary>
        /// 数えた表の k-mer のうち、品質によらず決まった数以上出るものを、両方の向きで集める
        /// </summary>
        /// <param name="p_表">数えた表</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_出現数の下限">出現数の下限</param>
        /// <returns>両方の向きの k-mer</returns>
        public static HashSet<ulong> Get_両方の向き_出現数で(Dictionary<ulong, (int A_数, bool A_Is確か)> p_表, int p_k長, int p_出現数の下限)
        {
            return Get_両方の向き(p_表.Where(x => x.Value.A_数 >= p_出現数の下限).Select(static x => x.Key), p_k長);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k-mer を両方の向きで集める
        /// </summary>
        /// <param name="p_値群">逆相補と比べて小さいほうの値</param>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <returns>両方の向きの k-mer</returns>
        private static HashSet<ulong> Get_両方の向き(IEnumerable<ulong> p_値群, int p_k長)
        {
            HashSet<ulong> l_結果 = [];
            foreach (var l_値 in p_値群)
            {
                _ = l_結果.Add(l_値);
                _ = l_結果.Add(TrustedKmerIndex.Get_逆相補_小(l_値, p_k長));
            }

            return l_結果;
        }

        #endregion
    }
}
