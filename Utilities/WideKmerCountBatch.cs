using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// ワーカーごとに k &gt; 128 の k-mer のパック済みバイト列をシャード単位で溜め、まとめてカウンタへ渡す
    /// </summary>
    internal sealed class WideKmerCountBatch
    {
        #region 定数

        /// <summary>
        /// 1 シャードぶん溜める件数
        /// </summary>
        private const int C_束の件数 = 4_096;

        /// <summary>
        /// 振り分けの前に詰めた値を書く作業域をスタックに置くバイト数の上限
        /// </summary>
        private const int C_スタックに置くバイト数の上限 = 256;

        #endregion

        #region 内部変数

        /// <summary>
        /// 渡し先の索引
        /// </summary>
        private readonly TrustedKmerIndex _索引;

        /// <summary>
        /// 1 件のバイト数
        /// </summary>
        private readonly int _パック長;

        /// <summary>
        /// シャードごとに、パック長ずつ詰めて溜めたパック済みバイト列
        /// </summary>
        private readonly byte[][] _束;

        /// <summary>
        /// シャードごとに溜めた件数
        /// </summary>
        private readonly int[] _件数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 索引のシャード数ぶんの束を用意する
        /// </summary>
        /// <param name="p_索引"></param>
        public WideKmerCountBatch(TrustedKmerIndex p_索引)
        {
            this._索引 = p_索引;
            this._パック長 = (p_索引.A_k長 + 3) / 4;
            var l_シャード数 = Math.Max(1, p_索引.A_シャード数);
            this._束 = [.. Enumerable.Range(0, l_シャード数).Select(_ => new byte[C_束の件数 * this._パック長])];
            this._件数 = new int[l_シャード数];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 正準キーを詰めた値にして振り分け先の束に足し、束が満ちたら渡す
        /// </summary>
        /// <param name="p_正準キー">正規形の向きのキー (呼んだあとで書き換わってよい)</param>
        public void V_追加(KmerKey p_正準キー)
        {
            var l_詰めた値 = this._パック長 <= C_スタックに置くバイト数の上限 ? stackalloc byte[this._パック長] : new byte[this._パック長];
            TrustedKmerIndex.V_書く_パック済み(p_正準キー, l_詰めた値);
            var l_シャード = TrustedKmerIndex.Get_シャード番号(l_詰めた値, this._束.Length);
            l_詰めた値.CopyTo(this._束[l_シャード].AsSpan(this._件数[l_シャード] * this._パック長, this._パック長));
            if (++this._件数[l_シャード] == C_束の件数)
            {
                this._索引.V_登録_パック済み群(l_シャード, this._束[l_シャード], this._件数[l_シャード], this._パック長);
                this._件数[l_シャード] = 0;
            }
        }

        /// <summary>
        /// 溜めている束をすべて渡す
        /// </summary>
        public void V_吐き出し()
        {
            for (var l_束の番号 = 0; l_束の番号 < this._束.Length; l_束の番号++)
            {
                if (this._件数[l_束の番号] > 0)
                {
                    this._索引.V_登録_パック済み群(l_束の番号, this._束[l_束の番号], this._件数[l_束の番号], this._パック長);
                    this._件数[l_束の番号] = 0;
                }
            }
        }

        #endregion
    }
}
