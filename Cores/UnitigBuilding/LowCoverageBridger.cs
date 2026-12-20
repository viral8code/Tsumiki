using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.UnitigBuilding
{
    /// <summary>
    /// カットオフ未満で控えた k-mer を辿って、信頼できる k-mer 集合の行き止まりを繋ぎ直す
    /// </summary>
    internal static class LowCoverageBridger
    {
        #region 定数

        /// <summary>
        /// 控えに残す出現回数の下限
        /// </summary>
        public const ulong C_控えの最小出現回数 = 2UL;

        /// <summary>
        /// ほかの入口のある配列へ合流する道の、出現回数の下限
        /// </summary>
        private const ulong C_合流の最小出現回数 = 3UL;

        /// <summary>
        /// 行き止まりの k-mer の出現回数に対して、続きに要求する出現回数の比
        /// </summary>
        private const double C_行き止まりに対する最小比 = 0.1D;

        /// <summary>
        /// 続きの候補が複数あるとき、最多の候補に要求する次点との比
        /// </summary>
        private const double C_優勢とみなす比 = 3D;

        /// <summary>
        /// 辿ってよい k-mer 数のリード長に対する倍率
        /// </summary>
        private const int C_歩数上限のリード長倍率 = 4;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 行き止まりを架橋し、架橋できない行き止まりは既存の配列への合流か控えの k-mer での延長を試して、足した k-mer の数を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_リード長"></param>
        /// <param name="p_延長下限">架橋できない行き止まりを伸ばす k-mer の出現回数の下限、0 なら伸ばさない</param>
        /// <returns></returns>
        public static int Get_架橋kmer数(TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_リード長, ulong p_延長下限 = 0UL)
        {
            using var l_計測 = new StageTimer($"low-coverage-bridge k={p_k長}");
            if (p_kmerインデックス.A_控えkmer数 == 0)
            {
                return 0;
            }

            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_歩数上限 = C_歩数上限のリード長倍率 * Math.Max(p_リード長 ?? 0, p_k長);
            var l_行き止まり = p_kmerインデックス.Get_信頼kmer一覧().AsParallel().AsOrdered().WithDegreeOfParallelism(l_スレッド数).SelectMany(x => Get_行き止まりの向き(p_kmerインデックス, x)).ToList();
            var l_経路群 = l_行き止まり.AsParallel().AsOrdered().WithDegreeOfParallelism(l_スレッド数).Select(x => Get_架橋経路(p_kmerインデックス, x, p_k長, l_歩数上限)).Where(x => x is not null).ToList();
            var l_追加数 = Get_追加数(p_kmerインデックス, l_経路群!);
            Logger.V_出力(メッセージID.低カバレッジ架橋結果, l_経路群.Count, l_行き止まり.Count, l_追加数);
            var l_合流群 = l_行き止まり.AsParallel().AsOrdered().WithDegreeOfParallelism(l_スレッド数).Where(x => p_kmerインデックス.Get_出次数(x) == 0 && Is長い一本道の端(p_kmerインデックス, x, p_k長)).Select(x => Get_架橋経路(p_kmerインデックス, x, p_k長, l_歩数上限, true)).Where(x => x is not null).ToList();
            var l_合流の追加数 = Get_追加数(p_kmerインデックス, l_合流群!);
            Logger.V_出力(メッセージID.行き止まりの合流結果, l_合流群.Count, l_合流の追加数);
            l_追加数 += l_合流の追加数;
            return p_延長下限 == 0UL ? l_追加数 : l_追加数 + Get_延長kmer数(p_kmerインデックス, l_行き止まり, p_k長, l_歩数上限, p_延長下限);
        }

        /// <summary>
        /// 行き止まりから控えの k-mer を辿り、信頼できる k-mer に合流するまでの経路を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_行き止まり">出次数 0 の向きにした k-mer</param>
        /// <param name="p_k長"></param>
        /// <param name="p_歩数上限"></param>
        /// <param name="p_Is途中に入る">ほかの入口のある信頼できる k-mer に入る道も返すか、その代わり入る直前に控えの続きが無く、どの k-mer も下限以上の道に限る</param>
        /// <returns>足すべき k-mer と出現回数、合流できなければ null</returns>
        internal static List<(byte[] A_kmer, ulong A_出現回数)>? Get_架橋経路(TrustedKmerIndex p_kmerインデックス, byte[] p_行き止まり, int p_k長, int p_歩数上限, bool p_Is途中に入る = false)
        {
            var l_最小出現回数 = Math.Max(p_Is途中に入る ? C_合流の最小出現回数 : C_控えの最小出現回数, (ulong)Math.Ceiling(p_kmerインデックス.Get_カバレッジ(p_行き止まり) * C_行き止まりに対する最小比));
            var l_現在 = (byte[])p_行き止まり.Clone();
            var l_候補 = new byte[p_k長];
            List<(byte[] A_kmer, ulong A_出現回数)> l_経路 = [];
            HashSet<UInt128> l_通過済み = [];
            for (var l_歩数 = 0; l_歩数 < p_歩数上限; l_歩数++)
            {
                l_現在.AsSpan(1).CopyTo(l_候補);
                var l_続き = Get_続き(p_kmerインデックス, l_候補);
                if (l_続き.A_信頼数 > 0)
                {
                    l_候補[^1] = l_続き.A_信頼の塩基;
                    return l_続き.A_信頼数 == 1 && (p_Is途中に入る ? l_続き.A_最多 == 0UL : p_kmerインデックス.Get_入次数(l_候補) == 0) ? l_経路 : null;
                }

                if (l_続き.A_最多 < l_最小出現回数 || !Is優勢(l_続き.A_最多, l_続き.A_次点))
                {
                    return null;
                }

                l_候補[^1] = l_続き.A_最多の塩基;
                if (!l_通過済み.Add(KmerPacking.Get_正規化キー(l_候補)))
                {
                    return null;
                }

                l_経路.Add((l_候補.ToArray(), l_続き.A_最多));
                (l_現在, l_候補) = (l_候補, l_現在);
            }

            return null;
        }

        /// <summary>
        /// 行き止まりから控えの k-mer を、続きが一本に決まり、出現回数が下限以上のあいだ辿った経路を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_行き止まり">出次数 0 の向きにした k-mer</param>
        /// <param name="p_k長"></param>
        /// <param name="p_歩数上限"></param>
        /// <param name="p_延長下限">辿る k-mer の出現回数の下限</param>
        /// <returns>足すべき k-mer と出現回数、信頼できる k-mer に出会うか輪になるなら空</returns>
        internal static List<(byte[] A_kmer, ulong A_出現回数)> Get_延長経路(TrustedKmerIndex p_kmerインデックス, byte[] p_行き止まり, int p_k長, int p_歩数上限, ulong p_延長下限)
        {
            var l_最小出現回数 = Math.Max(p_延長下限, (ulong)Math.Ceiling(p_kmerインデックス.Get_カバレッジ(p_行き止まり) * C_行き止まりに対する最小比));
            var l_現在 = (byte[])p_行き止まり.Clone();
            List<(byte[] A_kmer, ulong A_出現回数)> l_経路 = [];
            HashSet<UInt128> l_通過済み = [];
            while (l_経路.Count < p_歩数上限)
            {
                var l_候補 = new byte[p_k長];
                l_現在.AsSpan(1).CopyTo(l_候補);
                var l_続き = Get_続き(p_kmerインデックス, l_候補);
                if (l_続き.A_信頼数 > 0)
                {
                    return [];
                }

                if (l_続き.A_最多 < l_最小出現回数 || !Is優勢(l_続き.A_最多, l_続き.A_次点))
                {
                    break;
                }

                l_候補[^1] = l_続き.A_最多の塩基;
                if (!l_通過済み.Add(KmerPacking.Get_正規化キー(l_候補)))
                {
                    return [];
                }

                l_経路.Add((l_候補, l_続き.A_最多));
                l_現在 = l_候補;
            }

            return l_経路;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 経路の k-mer を信頼できる集合に足し、足した数を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_経路群"></param>
        /// <returns></returns>
        private static int Get_追加数(TrustedKmerIndex p_kmerインデックス, List<List<(byte[] A_kmer, ulong A_出現回数)>> p_経路群)
        {
            var l_追加数 = 0;
            foreach (var (l_kmer, l_出現回数) in p_経路群.SelectMany(x => x))
            {
                if (p_kmerインデックス.Is成功_追加_信頼kmer(l_kmer, l_出現回数))
                {
                    l_追加数++;
                }
            }

            return l_追加数;
        }

        /// <summary>
        /// 架橋しても残った行き止まりを控えの k-mer で伸ばし、足した k-mer の数を返す<br/>
        /// 伸ばした先がほかの信頼できる k-mer に繋がる道と、輪になる道は、どこも足さない<br/>
        /// 行き止まりまでの一本道が k 個に届かない端は、読み誤りの枝と見分けられないので伸ばさない
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_行き止まり群">架橋する前の行き止まり</param>
        /// <param name="p_k長"></param>
        /// <param name="p_歩数上限"></param>
        /// <param name="p_延長下限"></param>
        /// <returns></returns>
        private static int Get_延長kmer数(TrustedKmerIndex p_kmerインデックス, List<byte[]> p_行き止まり群, int p_k長, int p_歩数上限, ulong p_延長下限)
        {
            var l_経路群 = p_行き止まり群.AsParallel().AsOrdered().WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)).Where(x => p_kmerインデックス.Get_出次数(x) == 0 && Is長い一本道の端(p_kmerインデックス, x, p_k長)).Select(x => Get_延長経路(p_kmerインデックス, x, p_k長, p_歩数上限, p_延長下限)).Where(x => x.Count > 0).ToList();
            var l_追加数 = 0;
            foreach (var l_経路 in l_経路群)
            {
                foreach (var (l_kmer, l_出現回数) in l_経路)
                {
                    if (p_kmerインデックス.Get_出次数(l_kmer) > 0 || p_kmerインデックス.Get_入次数(l_kmer) > 1 || !p_kmerインデックス.Is成功_追加_信頼kmer(l_kmer, l_出現回数))
                    {
                        break;
                    }

                    l_追加数++;
                }
            }

            Logger.V_出力(メッセージID.行き止まりの延長結果, l_経路群.Count, l_追加数);
            return l_追加数;
        }

        /// <summary>
        /// 行き止まりから戻った k 個の k-mer が、分岐も合流も無い一本道か
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_行き止まり">出次数 0 の向きにした k-mer</param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static bool Is長い一本道の端(TrustedKmerIndex p_kmerインデックス, byte[] p_行き止まり, int p_k長)
        {
            var l_現在 = Util.V_逆相補(p_行き止まり).ToArray();
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                if (p_kmerインデックス.Get_出次数(l_現在) != 1)
                {
                    return false;
                }

                var l_次 = new byte[p_k長];
                l_現在.AsSpan(1).CopyTo(l_次);
                l_次[^1] = Get_続き(p_kmerインデックス, l_次).A_信頼の塩基;
                if (p_kmerインデックス.Get_入次数(l_次) != 1)
                {
                    return false;
                }

                l_現在 = l_次;
            }

            return true;
        }

        /// <summary>
        /// 最後の塩基を変えた 4 つの k-mer のうち、信頼できるものと、控えの中で多いものを調べる
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_候補">最後の塩基を書き換えて調べる k-mer</param>
        /// <returns></returns>
        private static (int A_信頼数, byte A_信頼の塩基, ulong A_最多, ulong A_次点, byte A_最多の塩基) Get_続き(TrustedKmerIndex p_kmerインデックス, byte[] p_候補)
        {
            var l_信頼数 = 0;
            var l_信頼の塩基 = Consts.塩基ID.A;
            var l_最多 = 0UL;
            var l_次点 = 0UL;
            var l_最多の塩基 = Consts.塩基ID.A;
            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                p_候補[^1] = l_塩基;
                if (p_kmerインデックス.Haskmer(p_候補))
                {
                    l_信頼数++;
                    l_信頼の塩基 = l_塩基;
                    continue;
                }

                var l_出現回数 = p_kmerインデックス.Get_控えカバレッジ(p_候補);
                if (l_出現回数 > l_最多)
                {
                    l_次点 = l_最多;
                    l_最多 = l_出現回数;
                    l_最多の塩基 = l_塩基;
                }
                else if (l_出現回数 > l_次点)
                {
                    l_次点 = l_出現回数;
                }
            }

            return (l_信頼数, l_信頼の塩基, l_最多, l_次点, l_最多の塩基);
        }

        /// <summary>
        /// 最多の続きが、次点を十分に引き離しているか
        /// </summary>
        /// <param name="p_最多"></param>
        /// <param name="p_次点"></param>
        /// <returns></returns>
        private static bool Is優勢(ulong p_最多, ulong p_次点)
        {
            return p_次点 == 0UL || p_最多 >= p_次点 * C_優勢とみなす比;
        }

        /// <summary>
        /// k-mer の両方の向きのうち、出次数 0 のものを返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        private static IEnumerable<byte[]> Get_行き止まりの向き(TrustedKmerIndex p_kmerインデックス, byte[] p_kmer)
        {
            if (p_kmerインデックス.Get_出次数(p_kmer) == 0)
            {
                yield return p_kmer;
            }

            var l_逆相補 = Util.V_逆相補(p_kmer).ToArray();
            if (p_kmerインデックス.Get_出次数(l_逆相補) == 0)
            {
                yield return l_逆相補;
            }
        }

        #endregion
    }
}
