using System.Collections;

namespace Tsumiki.Models.Mapping
{
    /// <summary>
    /// 挿入も欠失も無い整列の位置群 (リードの全長が参照の続いた区間と対になる)
    /// </summary>
    /// <param name="p_照合リード">参照の向きに合わせたリード</param>
    /// <param name="p_開始">リードの端に当たる参照の位置</param>
    /// <param name="p_Is逆鎖">リードを逆相補にして置いたか</param>
    internal sealed class 対角線の整列位置群(string p_照合リード, int p_開始, bool p_Is逆鎖) : IReadOnlyList<整列位置>
    {
        #region プロパティ

        /// <summary>
        /// 参照の向きに合わせたリード
        /// </summary>
        public string A_照合リード => p_照合リード;

        /// <summary>
        /// リードの端に当たる参照の位置
        /// </summary>
        public int A_開始 => p_開始;

        /// <summary>
        /// 対になる位置の数
        /// </summary>
        public int Count => p_照合リード.Length;

        /// <summary>
        /// 参照の順の番号の位置
        /// </summary>
        /// <param name="p_番号"></param>
        /// <returns></returns>
        public 整列位置 this[int p_番号] => (uint)p_番号 < (uint)p_照合リード.Length
            ? new 整列位置(p_Is逆鎖 ? p_照合リード.Length - 1 - p_番号 : p_番号, p_開始 + p_番号)
            : throw new ArgumentOutOfRangeException(nameof(p_番号));

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 参照の順に位置を返す
        /// </summary>
        /// <returns></returns>
        public IEnumerator<整列位置> GetEnumerator()
        {
            for (var l_番号 = 0; l_番号 < this.Count; l_番号++)
            {
                yield return this[l_番号];
            }
        }

        /// <summary>
        /// 参照の順に位置を返す
        /// </summary>
        /// <returns></returns>
        IEnumerator IEnumerable.GetEnumerator()
        {
            return this.GetEnumerator();
        }

        #endregion
    }
}
