using Tsumiki.Cores.UnitigBuilding;

namespace Tsumiki.Cores.Output
{
    /// <summary>
    /// unitig グラフを GFA1 形式で書き出す (SPAdes/Unicycler と同様の診断出力)
    /// </summary>
    internal static class GfaWriter
    {
        #region 定数

        /// <summary>
        /// 項目 H VN Z 1 0
        /// </summary>
        private const string C_項目_H_VN_Z_1_0 = "H\tVN:Z:1.0";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// 未指定表示
        /// </summary>
        private const string C_未指定表示 = "-";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_unitig配列・p_グラフ の状態を GFA1 として p_パス へ書き出す
        /// </summary>
        /// <param name="p_パス"></param>
        /// <param name="p_unitig配列"></param>
        /// <param name="p_グラフ"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_コピー数"></param>
        public static void V_出力(string p_パス, List<string> p_unitig配列, UnitigGraph p_グラフ, int p_k長, IReadOnlyDictionary<int, int>? p_コピー数 = null)
        {
            var l_重なり長 = Math.Max(0, p_k長 - 1);
            var l_unitig数 = (p_unitig配列.Count - 2) / 2;
            using var l_書き込み = new StreamWriter(p_パス);
            l_書き込み.WriteLine(C_項目_H_VN_Z_1_0);
            for (var l_ID = 1; l_ID <= l_unitig数; l_ID++)
            {
                var l_配列 = p_unitig配列[l_ID << 1];
                var l_深度タグ = p_コピー数 is not null && p_コピー数.TryGetValue(l_ID, out var l_コピー数値) ? $"\tCN:i:{l_コピー数値}" : string.Empty;
                l_書き込み.WriteLine($"S\t{l_ID}\t{l_配列}\tLN:i:{l_配列.Length}{l_深度タグ}");
            }

            HashSet<(int, int)> l_出力済み = [];
            for (var l_頂点 = 2; l_頂点 < p_グラフ.A_出辺.Count; l_頂点++)
            {
                foreach (var l_窓 in p_グラフ.A_出辺[l_頂点])
                {
                    if (l_出力済み.Contains((l_窓 ^ 1, l_頂点 ^ 1)))
                    {
                        continue;
                    }

                    _ = l_出力済み.Add((l_頂点, l_窓));
                    var l_始点ID = l_頂点 >> 1;
                    var l_始点向き = (l_頂点 & 1) == 0 ? C_FASTQ品質区切り : C_未指定表示;
                    var l_終点ID = l_窓 >> 1;
                    var l_終点向き = (l_窓 & 1) == 0 ? C_FASTQ品質区切り : C_未指定表示;
                    l_書き込み.WriteLine($"L\t{l_始点ID}\t{l_始点向き}\t{l_終点ID}\t{l_終点向き}\t{l_重なり長}M");
                }
            }
        }

        #endregion
    }
}
