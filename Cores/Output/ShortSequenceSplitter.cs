using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Output
{
    /// <summary>
    /// 最終の配列のうち、短すぎるものと、長い配列に丸ごと含まれる短いものを、別の FASTA に分ける
    /// </summary>
    internal static class ShortSequenceSplitter
    {
        #region 定数

        /// <summary>
        /// これより短い配列は、中身によらず分ける (bp)
        /// </summary>
        public const int C_残す最短長 = 200;

        /// <summary>
        /// 含まれるかを調べる相手にする配列の最短長で、これ以上の配列は分けない (bp)
        /// </summary>
        public const int C_長い配列の最短長 = 500;

        /// <summary>
        /// 含まれる場所の候補を引く k-mer の長さ
        /// </summary>
        private const int C_種の長さ = 31;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最終の配列の FASTA から短い配列を抜き、別の FASTA に書く<br/>
        /// 分けるものが無ければ最終の配列は書き換えず、前の実行が残した別の FASTA があれば消す
        /// </summary>
        /// <param name="p_最終パス">最終の配列の FASTA</param>
        /// <param name="p_短い配列のパス">分けた配列を書き出す先</param>
        /// <returns>分けた配列の本数と、長さの合計</returns>
        public static (int A_本数, long A_総延長) V_分ける(string p_最終パス, string p_短い配列のパス)
        {
            File.Delete(p_短い配列のパス);
            if (!File.Exists(p_最終パス))
            {
                return (0, 0L);
            }

            var l_配列群 = FastaReader.Get_全エントリ(p_最終パス);
            var l_分ける番号群 = Get_分ける番号群(l_配列群);
            if (l_分ける番号群.Count == 0)
            {
                return (0, 0L);
            }

            V_書き出し(p_短い配列のパス, l_配列群.Where((_, l_番号) => l_分ける番号群.Contains(l_番号)));
            V_書き出し(p_最終パス, l_配列群.Where((_, l_番号) => !l_分ける番号群.Contains(l_番号)));
            return (l_分ける番号群.Count, l_分ける番号群.Sum(x => (long)l_配列群[x].A_配列.Length));
        }

        /// <summary>
        /// 別の FASTA に分ける配列の番号を求める<br/>
        /// 環状の配列とギャップを含む配列は分けない。C_残す最短長 以上の配列が 1 本も無いときは、何も分けない
        /// </summary>
        /// <param name="p_配列群">最終の配列の ID と配列</param>
        /// <returns>分ける配列の番号</returns>
        public static HashSet<int> Get_分ける番号群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            if (!p_配列群.Any(static x => x.A_配列.Length >= C_残す最短長))
            {
                return [];
            }

            HashSet<int> l_分ける番号群 = [];
            Dictionary<UInt128, List<(int A_番号, string A_順向き, string A_逆向き)>> l_調べる配列群 = [];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_番号];
                if (l_配列.Length >= C_長い配列の最短長 || Util.Is環状の名前(l_ID) || l_配列.Any(Util.Isギャップ文字))
                {
                    continue;
                }

                if (l_配列.Length < C_残す最短長)
                {
                    _ = l_分ける番号群.Add(l_番号);
                }
                else if (Get_先頭の種(l_配列) is { } l_種)
                {
                    l_調べる配列群.TryAdd(l_種, []);
                    l_調べる配列群[l_種].Add((l_番号, l_配列, Util.V_逆相補_曖昧塩基あり(l_配列)));
                }
            }

            if (l_調べる配列群.Count > 0)
            {
                foreach (var (_, l_長い配列) in p_配列群.Where(static x => x.A_配列.Length >= C_長い配列の最短長))
                {
                    V_追加_含まれる番号(l_分ける番号群, l_調べる配列群, l_長い配列);
                }
            }

            return l_分ける番号群;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 長い配列を端から見て、どちらかの向きで丸ごと含まれる短い配列の番号を足す
        /// </summary>
        /// <param name="p_分ける番号群">足す先</param>
        /// <param name="p_調べる配列群">先頭の種の正規形ごとの、短い配列の番号と両方の向きの配列</param>
        /// <param name="p_長い配列">含まれるかを調べる相手</param>
        private static void V_追加_含まれる番号(HashSet<int> p_分ける番号群, Dictionary<UInt128, List<(int A_番号, string A_順向き, string A_逆向き)>> p_調べる配列群, string p_長い配列)
        {
            var l_窓 = new RollingKmer(C_種の長さ);
            for (var l_末尾 = 0; l_末尾 < p_長い配列.Length; l_末尾++)
            {
                if (!l_窓.Is成功_追加(p_長い配列[l_末尾], out var l_キー) || !p_調べる配列群.TryGetValue(l_キー.A_下位, out var l_候補群))
                {
                    continue;
                }

                foreach (var (l_番号, l_順向き, l_逆向き) in l_候補群)
                {
                    if (Is一致(p_長い配列, l_末尾 + 1 - C_種の長さ, l_順向き) || Is一致(p_長い配列, l_末尾 + 1 - l_逆向き.Length, l_逆向き))
                    {
                        _ = p_分ける番号群.Add(l_番号);
                    }
                }
            }
        }

        /// <summary>
        /// 長い配列の指定の位置から、短い配列がそのまま続くか
        /// </summary>
        /// <param name="p_長い配列">含まれるかを調べる相手</param>
        /// <param name="p_開始">短い配列の先頭を合わせる位置</param>
        /// <param name="p_短い配列">短い配列</param>
        /// <returns>位置が長い配列からはみ出すときは false</returns>
        private static bool Is一致(string p_長い配列, int p_開始, string p_短い配列)
        {
            return p_開始 >= 0 && p_開始 + p_短い配列.Length <= p_長い配列.Length && p_長い配列.AsSpan(p_開始, p_短い配列.Length).SequenceEqual(p_短い配列);
        }

        /// <summary>
        /// 配列の先頭の k-mer の正規形
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <returns>曖昧塩基を含むときは null</returns>
        private static UInt128? Get_先頭の種(string p_配列)
        {
            var l_窓 = new RollingKmer(C_種の長さ);
            UInt128? l_種 = null;
            foreach (var l_塩基 in p_配列.AsSpan(0, C_種の長さ))
            {
                l_種 = l_窓.Is成功_追加(l_塩基, out var l_キー) ? l_キー.A_下位 : null;
            }

            return l_種;
        }

        /// <summary>
        /// 配列を FASTA に書く
        /// </summary>
        /// <param name="p_パス">書き出す先</param>
        /// <param name="p_配列群">書く配列の ID と配列</param>
        internal static void V_書き出し(string p_パス, IEnumerable<(string A_ID, string A_配列)> p_配列群)
        {
            using var l_書き込み = new FastaWriter(p_パス);
            foreach (var (l_ID, l_配列) in p_配列群)
            {
                l_書き込み.V_書き込み(l_ID, l_配列);
            }
        }

        #endregion
    }
}
