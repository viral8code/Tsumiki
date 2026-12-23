using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.IO;

namespace Tsumiki.Cores.Output
{
    /// <summary>
    /// 最終の配列をそのまま節にし、端どうしの完全な重なりを辺にしたグラフを GFA1 で書き出す<br/>
    /// 重なりの見つけ方は EndOverlapJoiner と同じ。配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする
    /// </summary>
    internal static class FinalGfaWriter
    {
        #region 定数

        /// <summary>
        /// GFA1 の見出しの行
        /// </summary>
        private const string C_見出し = "H\tVN:Z:1.0";

        /// <summary>
        /// 順向きの印
        /// </summary>
        private const string C_順向き = "+";

        /// <summary>
        /// 逆向きの印
        /// </summary>
        private const string C_逆向き = "-";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終の配列のグラフを書き出す (FASTA が無ければ何もしない)
        /// </summary>
        /// <param name="p_FASTAパス">最終の配列の FASTA</param>
        /// <param name="p_GFAパス">書き出す先</param>
        public static void V_出力(string p_FASTAパス, string p_GFAパス)
        {
            if (!File.Exists(p_FASTAパス))
            {
                return;
            }

            using var l_書き込み = new StreamWriter(p_GFAパス);
            foreach (var l_行 in Get_行群(FastaReader.Get_全エントリ(p_FASTAパス)))
            {
                l_書き込み.WriteLine(l_行);
            }
        }

        /// <summary>
        /// 最終の配列のグラフの行を作る
        /// </summary>
        /// <param name="p_配列群">最終の配列の ID と配列</param>
        /// <returns>見出し、配列の順の S 行、始点と終点の頂点の番号順の L 行 (向きを入れ替えただけの同じ辺は 1 本だけ)</returns>
        internal static List<string> Get_行群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            var l_名前群 = p_配列群.Select(static x => Get_配列名(x.A_ID)).ToList();
            var l_行群 = new List<string> { C_見出し };
            l_行群.AddRange(p_配列群.Select((x, l_配列の番号) => $"S\t{l_名前群[l_配列の番号]}\t{x.A_配列}\tLN:i:{x.A_配列.Length}"));
            var l_頂点 = new string[2 * p_配列群.Count];
            var l_片長 = new int[l_頂点.Length];
            for (var l_頂点の番号 = 0; l_頂点の番号 < l_頂点.Length; l_頂点の番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_頂点の番号 >> 1];
                l_頂点[l_頂点の番号] = (l_頂点の番号 & 1) == 0 ? l_配列 : Util.V_逆相補_曖昧塩基あり(l_配列);
                l_片長[l_頂点の番号] = Util.Is環状の名前(l_ID) ? 0 : EndOverlapJoiner.Get_右端の片長(l_頂点[l_頂点の番号]);
            }

            var l_相手 = EndOverlapJoiner.Get_重なる相手(l_頂点, l_片長);
            var l_出力済み = new HashSet<(int, int)>();
            for (var l_始点 = 0; l_始点 < l_頂点.Length; l_始点++)
            {
                if ((l_始点 & 1) == 0 && Util.Is環状の名前(p_配列群[l_始点 >> 1].A_ID))
                {
                    l_行群.Add(Get_辺の行(l_名前群, l_始点, l_始点, 0));
                }

                foreach (var (l_終点, l_重なり) in l_相手[l_始点].OrderBy(static x => x.Key))
                {
                    if (!l_出力済み.Contains((l_終点 ^ 1, l_始点 ^ 1)))
                    {
                        _ = l_出力済み.Add((l_始点, l_終点));
                        l_行群.Add(Get_辺の行(l_名前群, l_始点, l_終点, l_重なり));
                    }
                }
            }

            return l_行群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 始点の末尾から終点の先頭へ続く辺の L 行
        /// </summary>
        /// <param name="p_名前群">配列の順の名前</param>
        /// <param name="p_始点">末尾の側の頂点の番号</param>
        /// <param name="p_終点">先頭の側の頂点の番号</param>
        /// <param name="p_重なり">重なりの長さ (bp)</param>
        /// <returns>L 行</returns>
        private static string Get_辺の行(List<string> p_名前群, int p_始点, int p_終点, int p_重なり)
        {
            return $"L\t{p_名前群[p_始点 >> 1]}\t{Get_向き(p_始点)}\t{p_名前群[p_終点 >> 1]}\t{Get_向き(p_終点)}\t{p_重なり}M";
        }

        /// <summary>
        /// 頂点の向きの印
        /// </summary>
        /// <param name="p_頂点の番号">頂点の番号</param>
        /// <returns>順向きなら +、逆相補なら -</returns>
        private static string Get_向き(int p_頂点の番号)
        {
            return (p_頂点の番号 & 1) == 0 ? C_順向き : C_逆向き;
        }

        /// <summary>
        /// FASTA の見出しから配列名 (最初の空白まで) を取り出す
        /// </summary>
        /// <param name="p_ID">見出し</param>
        /// <returns>配列名</returns>
        private static string Get_配列名(string p_ID)
        {
            return p_ID.TrimStart('>').Split(' ', 2)[0];
        }

        #endregion
    }
}
