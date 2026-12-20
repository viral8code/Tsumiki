using Tsumiki.Commons;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 分岐を 1 つも持たない閉路を拾い、そこからの走査の開始点を返す
    /// </summary>
    internal static class CyclicUnitigFinder
    {
        #region 定数

        /// <summary>
        /// 折り返しのあとに進む歩数の上限の、覆っていない k-mer (正規形) の数に対する倍率 (向きつきの k-mer は正規形の 2 倍あるため)
        /// </summary>
        private const int C_歩数の上限の倍率 = 2;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_walk結果 が覆えなかった閉路それぞれについて、開始点を 1 つずつ返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_walk結果"></param>
        /// <param name="p_k長"></param>
        /// <returns>覆い残しが無ければ空</returns>
        public static List<byte[]> Get_閉路開始kmer(TrustedKmerIndex p_kmerインデックス, IReadOnlyList<string> p_walk結果, int p_k長)
        {
            var l_覆済み = new 正規形集合(p_k長);
            foreach (var l_配列 in p_walk結果)
            {
                V_記録_覆った範囲(l_覆済み, l_配列, p_k長);
            }

            var l_未覆 = p_kmerインデックス.Get_信頼kmer一覧().AsParallel().AsOrdered().WithDegreeOfParallelism(Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)).Where(x => !l_覆済み.Haskmer(x)).ToList();
            List<byte[]> l_開始kmer = [];
            foreach (var l_kmer in l_未覆)
            {
                if (l_覆済み.Haskmer(l_kmer))
                {
                    continue;
                }

                if (Is成功_走査_閉路(p_kmerインデックス, l_kmer, p_k長, l_覆済み, C_歩数の上限の倍率 * l_未覆.Count))
                {
                    l_開始kmer.Add(l_kmer);
                }
            }

            return l_開始kmer;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 走査で得た配列が覆った k-mer を記録する
        /// </summary>
        /// <param name="p_覆済み"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_k長"></param>
        private static void V_記録_覆った範囲(正規形集合 p_覆済み, string p_配列, int p_k長)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            if (p_k長 > 64)
            {
                var l_塩基列 = Util.V_変換_塩基列(p_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    p_覆済み.V_追加(l_塩基列.AsSpan(l_塩基列の位置, p_k長));
                }

                return;
            }

            var l_マスク = p_k長 >= 64 ? UInt128.MaxValue : (UInt128.One << (2 * p_k長)) - 1;
            var l_上位シフト = 2 * (p_k長 - 1);
            UInt128 l_順鎖 = 0;
            UInt128 l_逆鎖 = 0;
            var l_直近の曖昧位置 = -1;
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_塩基ID = Util.Get_塩基ID(p_配列[l_配列の位置]);
                var l_Is有効 = l_塩基ID is >= Consts.塩基ID.A and <= Consts.塩基ID.T;
                var l_コドン = (UInt128)(l_Is有効 ? l_塩基ID - 1 : 0);
                l_順鎖 = ((l_順鎖 << 2) | l_コドン) & l_マスク;
                l_逆鎖 = (l_逆鎖 >> 2) | ((3 - l_コドン) << l_上位シフト);
                if (!l_Is有効)
                {
                    l_直近の曖昧位置 = l_配列の位置;
                }

                var l_開始 = l_配列の位置 - p_k長 + 1;
                if (l_開始 >= 0 && l_直近の曖昧位置 < l_開始)
                {
                    p_覆済み.V_追加(l_順鎖 < l_逆鎖 ? l_順鎖 : l_逆鎖);
                }
            }
        }

        /// <summary>
        /// 開始 k-mer から前進し、元へ戻ってくれば閉路として true を返す (自分の逆相補と同じになる環は、折り返しから向きを保って開始まで戻れれば true を返す)
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_開始kmer"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_覆済み"></param>
        /// <param name="p_歩数の上限">折り返しのあとに進む歩数の上限</param>
        /// <returns>閉路であれば true</returns>
        private static bool Is成功_走査_閉路(TrustedKmerIndex p_kmerインデックス, byte[] p_開始kmer, int p_k長, 正規形集合 p_覆済み, int p_歩数の上限)
        {
            var l_現在 = (byte[])p_開始kmer.Clone();
            var l_次 = new byte[p_k長];
            while (true)
            {
                p_覆済み.V_追加(l_現在);
                if (!Is一本道_次(p_kmerインデックス, l_現在, l_次))
                {
                    return false;
                }

                if (p_覆済み.Haskmer(l_次))
                {
                    if (!Is折り返し(l_現在, l_次, p_k長))
                    {
                        return 正規形集合.Is同一座位(l_次, p_開始kmer, p_k長);
                    }

                    return Is成功_開始まで(p_kmerインデックス, l_次, p_開始kmer, p_覆済み, p_歩数の上限);
                }

                l_次.CopyTo(l_現在, 0);
            }
        }

        /// <summary>
        /// 今の k-mer の次の k-mer が 1 つだけなら、それを p_次 に書いて true を返す
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_現在">今の k-mer</param>
        /// <param name="p_次">次の k-mer の書き込み先</param>
        /// <returns>次が 1 つだけなら true</returns>
        private static bool Is一本道_次(TrustedKmerIndex p_kmerインデックス, byte[] p_現在, byte[] p_次)
        {
            p_現在.AsSpan(1).CopyTo(p_次);
            var l_候補数 = 0;
            byte l_次の塩基 = 0;
            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                p_次[^1] = l_塩基;
                if (p_kmerインデックス.Haskmer(p_次))
                {
                    l_候補数++;
                    l_次の塩基 = l_塩基;
                }
            }

            p_次[^1] = l_次の塩基;
            return l_候補数 == 1;
        }

        /// <summary>
        /// 次の k-mer が今の k-mer の逆相補か (自分の逆相補と同じになる環の折り返し)
        /// </summary>
        /// <param name="p_現在">今の k-mer</param>
        /// <param name="p_次">次の k-mer</param>
        /// <param name="p_k長"></param>
        /// <returns>折り返しなら true</returns>
        private static bool Is折り返し(byte[] p_現在, byte[] p_次, int p_k長)
        {
            return !p_現在.AsSpan().SequenceEqual(p_次) && 正規形集合.Is同一座位(p_現在, p_次, p_k長);
        }

        /// <summary>
        /// 折り返しから向きを保って開始 k-mer まで進み、通った k-mer を覆った印に加える
        /// </summary>
        /// <param name="p_kmerインデックス"></param>
        /// <param name="p_折り返し">折り返しで当たった k-mer</param>
        /// <param name="p_開始kmer"></param>
        /// <param name="p_覆済み"></param>
        /// <param name="p_歩数の上限">進む歩数の上限</param>
        /// <returns>分岐にも行き止まりにも当たらず、上限までに開始 k-mer へ戻れば true</returns>
        private static bool Is成功_開始まで(TrustedKmerIndex p_kmerインデックス, byte[] p_折り返し, byte[] p_開始kmer, 正規形集合 p_覆済み, int p_歩数の上限)
        {
            var l_現在 = (byte[])p_折り返し.Clone();
            var l_次 = new byte[l_現在.Length];
            for (var l_歩数 = 0; l_歩数 < p_歩数の上限; l_歩数++)
            {
                if (l_現在.AsSpan().SequenceEqual(p_開始kmer))
                {
                    return true;
                }

                p_覆済み.V_追加(l_現在);
                if (!Is一本道_次(p_kmerインデックス, l_現在, l_次))
                {
                    return false;
                }

                l_次.CopyTo(l_現在, 0);
            }

            return false;
        }

        #endregion
    }
}
