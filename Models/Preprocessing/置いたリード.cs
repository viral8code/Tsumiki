using Tsumiki.Commons;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 配列の片に置いて場所だけを持つリードと、置けずに塩基列で残したリード
    /// </summary>
    internal sealed class 置いたリード
    {
        #region 内部変数

        /// <summary>
        /// 片ごとの、開始位置の順に並べた置き場所
        /// </summary>
        private readonly リードの置き場所[][] _置き場所群;

        /// <summary>
        /// 置いたリードの最長の長さ
        /// </summary>
        private readonly int _最長;

        #endregion

        #region プロパティ

        /// <summary>
        /// 曖昧塩基を含まない配列の片
        /// </summary>
        public IReadOnlyList<string> A_片群 { get; }

        /// <summary>
        /// 元のファイルごとの、置けなかったリードの塩基列の控えの場所
        /// </summary>
        public IReadOnlyList<string> A_残りの控えパス群 { get; }

        /// <summary>
        /// 置いたリードの本数
        /// </summary>
        public int A_置いた本数 { get; }

        /// <summary>
        /// 全部のリードの塩基数のうち、置けずに残った割合
        /// </summary>
        public double A_残りの割合 { get; }

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 置き場所を片ごとに分けて並べる
        /// </summary>
        /// <param name="p_片群"></param>
        /// <param name="p_置き場所群">置いたリードの場所、並びは問わない</param>
        /// <param name="p_残りの控えパス群"></param>
        /// <param name="p_残りの塩基数">置けなかったリードの塩基数の計</param>
        public 置いたリード(IReadOnlyList<string> p_片群, IReadOnlyList<List<リードの置き場所>> p_置き場所群, IReadOnlyList<string> p_残りの控えパス群, long p_残りの塩基数)
        {
            this.A_片群 = p_片群;
            this.A_残りの控えパス群 = p_残りの控えパス群;
            var l_本数群 = new int[p_片群.Count];
            var l_置いた塩基数 = 0L;
            foreach (var l_場所 in p_置き場所群.SelectMany(static x => x))
            {
                l_本数群[l_場所.A_片番号]++;
                l_置いた塩基数 += l_場所.A_長さ;
                this._最長 = Math.Max(this._最長, l_場所.A_長さ);
            }

            this._置き場所群 = [.. l_本数群.Select(static x => new リードの置き場所[x])];
            foreach (var l_場所 in p_置き場所群.SelectMany(static x => x))
            {
                this._置き場所群[l_場所.A_片番号][--l_本数群[l_場所.A_片番号]] = l_場所;
            }

            _ = Parallel.ForEach(this._置き場所群, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, static x => Array.Sort(x, static (l_前, l_後) => l_前.A_開始.CompareTo(l_後.A_開始)));
            this.A_置いた本数 = this._置き場所群.Sum(static x => x.Length);
            this.A_残りの割合 = l_置いた塩基数 + p_残りの塩基数 == 0L ? 1D : (double)p_残りの塩基数 / (l_置いた塩基数 + p_残りの塩基数);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 片の k-mer ごとの、その k-mer を丸ごと含む置いたリードの本数
        /// </summary>
        /// <param name="p_片番号"></param>
        /// <param name="p_k長"></param>
        /// <returns>どの k-mer も含まれなければ null</returns>
        public int[]? Get_本数列(int p_片番号, int p_k長)
        {
            int[]? l_本数列 = null;
            foreach (var l_場所 in this._置き場所群[p_片番号])
            {
                if (l_場所.A_長さ < p_k長)
                {
                    continue;
                }

                l_本数列 ??= new int[this.A_片群[p_片番号].Length - p_k長 + 1];
                l_本数列[l_場所.A_開始]++;
                var l_次の位置 = l_場所.A_開始 + l_場所.A_長さ - p_k長 + 1;
                if (l_次の位置 < l_本数列.Length)
                {
                    l_本数列[l_次の位置]--;
                }
            }

            for (var l_位置 = 1; l_位置 < (l_本数列?.Length ?? 0); l_位置++)
            {
                l_本数列![l_位置] += l_本数列[l_位置 - 1];
            }

            return l_本数列;
        }

        /// <summary>
        /// 片の範囲を丸ごと含む置いたリードの本数
        /// </summary>
        /// <param name="p_片番号"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_終了">範囲の終わり (含まない)</param>
        /// <returns></returns>
        public int Get_含む本数(int p_片番号, int p_開始, int p_終了)
        {
            var l_場所群 = this._置き場所群[p_片番号];
            var (l_下, l_上) = (0, l_場所群.Length);
            while (l_下 < l_上)
            {
                var l_中 = (l_下 + l_上) / 2;
                (l_下, l_上) = l_場所群[l_中].A_開始 < p_終了 - this._最長 ? (l_中 + 1, l_上) : (l_下, l_中);
            }

            var l_本数 = 0;
            for (var l_番号 = l_下; l_番号 < l_場所群.Length && l_場所群[l_番号].A_開始 <= p_開始; l_番号++)
            {
                if (l_場所群[l_番号].A_開始 + l_場所群[l_番号].A_長さ >= p_終了)
                {
                    l_本数++;
                }
            }

            return l_本数;
        }

        #endregion
    }
}
