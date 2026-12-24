using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 配列に出る k-mer の正規形を、混ぜた値の上の桁で組に分けて並べた表 (k &lt;= 64)
    /// </summary>
    internal sealed class 配列のkmer表
    {
        #region 定数

        /// <summary>
        /// 組の番号に使う桁数
        /// </summary>
        private const int C_組の桁数 = 8;

        #endregion

        #region 内部変数

        /// <summary>
        /// 組ごとの、昇順に並べた正規形 (同じ値は出た数だけ並ぶ)
        /// </summary>
        private readonly UInt128[][] _組群;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 配列の k-mer を並列に集めて並べる
        /// </summary>
        /// <param name="p_配列群">調べる配列</param>
        /// <param name="p_k長">k 長 (1〜64)</param>
        /// <param name="p_スレッド数">並列度</param>
        public 配列のkmer表(IReadOnlyList<string> p_配列群, int p_k長, int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            var l_区間群 = SequenceKmerScanner.Get_区間群(p_配列群, p_k長);
            var l_鍵群 = new UInt128[l_区間群.Count][];
            var l_書く位置群 = new int[l_区間群.Count][];
            _ = Parallel.For(0, l_区間群.Count, l_並列, l_番号 =>
            {
                var l_区間 = l_区間群[l_番号];
                l_鍵群[l_番号] = [.. Get_正規形列(p_配列群[l_区間.A_配列番号], l_区間.A_開始, l_区間.A_終了, p_k長).Select(static x => x.A_正規形)];
                l_書く位置群[l_番号] = new int[1 << C_組の桁数];
                foreach (var l_鍵 in l_鍵群[l_番号])
                {
                    l_書く位置群[l_番号][Get_組の番号(l_鍵)]++;
                }
            });
            this._組群 = new UInt128[1 << C_組の桁数][];
            for (var l_組の番号 = 0; l_組の番号 < this._組群.Length; l_組の番号++)
            {
                var l_合計 = 0;
                foreach (var l_書く位置 in l_書く位置群)
                {
                    (l_書く位置[l_組の番号], l_合計) = (l_合計, l_合計 + l_書く位置[l_組の番号]);
                }

                this._組群[l_組の番号] = new UInt128[l_合計];
            }

            _ = Parallel.For(0, l_区間群.Count, l_並列, l_番号 =>
            {
                foreach (var l_鍵 in l_鍵群[l_番号])
                {
                    var l_組の番号 = Get_組の番号(l_鍵);
                    this._組群[l_組の番号][l_書く位置群[l_番号][l_組の番号]++] = l_鍵;
                }
            });
            _ = Parallel.ForEach(this._組群, l_並列, static x => Array.Sort(x));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列に出る数
        /// </summary>
        /// <param name="p_正規形">右詰めに詰めた k-mer の正規形</param>
        /// <returns>出なければ 0</returns>
        public int Get_出現数(UInt128 p_正規形)
        {
            var l_組 = this._組群[Get_組の番号(p_正規形)];
            var l_始まり = Get_下限の位置(l_組, p_正規形);
            return l_始まり == l_組.Length || l_組[l_始まり] != p_正規形 ? 0 : Get_下限の位置(l_組, p_正規形 + 1) - l_始まり;
        }

        /// <summary>
        /// 配列に 1 回以上出るか
        /// </summary>
        /// <param name="p_正規形">右詰めに詰めた k-mer の正規形</param>
        /// <returns></returns>
        public bool Has(UInt128 p_正規形)
        {
            var l_組 = this._組群[Get_組の番号(p_正規形)];
            var l_位置 = Get_下限の位置(l_組, p_正規形);
            return l_位置 < l_組.Length && l_組[l_位置] == p_正規形;
        }

        /// <summary>
        /// 配列の k-mer を先頭から転がし、曖昧塩基を含まないものの位置と正規形を順に返す
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_k長">k 長 (1〜64)</param>
        /// <returns></returns>
        public static IEnumerable<(int A_位置, UInt128 A_正規形)> Get_正規形列(string p_配列, int p_k長)
        {
            return Get_正規形列(p_配列, 0, p_配列.Length - p_k長 + 1, p_k長);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 区間の位置から始まる k-mer を転がし、曖昧塩基を含まないものの位置と正規形を順に返す
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_開始">k-mer の始まる位置の範囲の始まり</param>
        /// <param name="p_終了">k-mer の始まる位置の範囲の終わり (含まない)</param>
        /// <param name="p_k長">k 長 (1〜64)</param>
        /// <returns></returns>
        private static IEnumerable<(int A_位置, UInt128 A_正規形)> Get_正規形列(string p_配列, int p_開始, int p_終了, int p_k長)
        {
            var l_窓 = new RollingKmer(p_k長);
            for (var l_末尾 = p_開始; l_末尾 < p_終了 + p_k長 - 1; l_末尾++)
            {
                if (l_窓.Is成功_追加(p_配列[l_末尾], out var l_キー))
                {
                    yield return (l_末尾 - p_k長 + 1, l_キー.A_下位);
                }
            }
        }

        /// <summary>
        /// 正規形の入る組の番号
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns></returns>
        private static int Get_組の番号(UInt128 p_正規形)
        {
            return (int)(ブルームフィルタ.Get_混合((ulong)p_正規形) >> (64 - C_組の桁数));
        }

        /// <summary>
        /// 並べた値の中で、指定の値以上になる最初の位置
        /// </summary>
        /// <param name="p_組">昇順に並べた値</param>
        /// <param name="p_値"></param>
        /// <returns>すべて指定の値より小さければ値の数</returns>
        private static int Get_下限の位置(UInt128[] p_組, UInt128 p_値)
        {
            var (l_下, l_上) = (0, p_組.Length);
            while (l_下 < l_上)
            {
                var l_中 = (l_下 + l_上) >> 1;
                (l_下, l_上) = p_組[l_中] < p_値 ? (l_中 + 1, l_上) : (l_下, l_中);
            }

            return l_下;
        }

        #endregion
    }
}
