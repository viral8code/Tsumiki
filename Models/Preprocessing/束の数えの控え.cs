namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 1 つのワーカーが数えた k-mer の、シャードごとの控えと度数
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    /// <param name="p_シャード数"></param>
    internal sealed class 束の数えの控え<T>(int p_シャード数)
    {
        #region 定数

        /// <summary>
        /// 度数を配列で数える出現回数の上限 (これ以上は辞書で数える)
        /// </summary>
        private const int C_配列で数える出現回数の上限 = 1 << 10;

        #endregion

        #region 内部変数

        /// <summary>
        /// シャードごと、出現回数ごとの種類数
        /// </summary>
        private readonly long[][] _度数群 = [.. Enumerable.Range(0, p_シャード数).Select(static _ => new long[C_配列で数える出現回数の上限])];

        /// <summary>
        /// シャードごとの、配列で数えない出現回数ごとの種類数
        /// </summary>
        private readonly Dictionary<uint, long>[] _大きい回数の度数群 = [.. Enumerable.Range(0, p_シャード数).Select(static _ => new Dictionary<uint, long>())];

        #endregion

        #region プロパティ

        /// <summary>
        /// シャードごとの鍵
        /// </summary>
        public List<T>[] A_鍵群 { get; } = [.. Enumerable.Range(0, p_シャード数).Select(static _ => new List<T>())];

        /// <summary>
        /// シャードごとの出現回数、鍵と同じ順
        /// </summary>
        public List<uint>[] A_回数群 { get; } = [.. Enumerable.Range(0, p_シャード数).Select(static _ => new List<uint>())];

        /// <summary>
        /// 束の並びを読む作業域
        /// </summary>
        public 束の並び A_並び { get; } = new();

        /// <summary>
        /// 1 回しか出ないので残さなかった k-mer の種類数
        /// </summary>
        public long A_残さなかった数 { get; set; }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵を控えに残さずに、出現回数だけを度数に足す
        /// </summary>
        /// <param name="p_シャード"></param>
        /// <param name="p_回数"></param>
        public void V_足す_度数(int p_シャード, uint p_回数)
        {
            if (p_回数 < C_配列で数える出現回数の上限)
            {
                this._度数群[p_シャード][p_回数]++;
            }
            else
            {
                this._大きい回数の度数群[p_シャード][p_回数] = this._大きい回数の度数群[p_シャード].GetValueOrDefault(p_回数) + 1L;
            }
        }

        /// <summary>
        /// 鍵を残さずに数えた度数を、別の配列に足す
        /// </summary>
        /// <param name="p_シャード"></param>
        /// <param name="p_足す先">出現回数ごとの種類数、度数に足したどの出現回数よりも長い</param>
        public void V_足し込む_度数(int p_シャード, long[] p_足す先)
        {
            for (var l_回数 = 0; l_回数 < C_配列で数える出現回数の上限; l_回数++)
            {
                p_足す先[l_回数] += this._度数群[p_シャード][l_回数];
            }

            foreach (var (l_回数, l_種類数) in this._大きい回数の度数群[p_シャード])
            {
                p_足す先[l_回数] += l_種類数;
            }
        }

        #endregion
    }
}
