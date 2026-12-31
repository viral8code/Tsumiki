using System.Runtime.InteropServices;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 1 つの束の、語の並びの k-mer (k &gt; 128) を数える開番地法の表 (束ごとに空にして使い回す)
    /// </summary>
    /// <param name="p_語数">k-mer 1 つの語の数</param>
    internal sealed class 束の表_大(int p_語数)
    {
        #region 定数

        /// <summary>
        /// 初めの大きさ (2 の冪)
        /// </summary>
        private const int C_初めの大きさ = 1 << 12;

        #endregion

        #region 内部変数

        /// <summary>
        /// 場所ごとの、鍵の番号に 1 を足した値、0 は空き
        /// </summary>
        private int[] _番号群 = new int[C_初めの大きさ];

        /// <summary>
        /// 入れた順に並べた鍵の語
        /// </summary>
        private readonly List<ulong> _語群 = [];

        /// <summary>
        /// 入れた順の、鍵のハッシュ
        /// </summary>
        private readonly List<ulong> _ハッシュ群 = [];

        /// <summary>
        /// 入れた順の出現回数
        /// </summary>
        private readonly List<uint> _回数群 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 入れた鍵の数
        /// </summary>
        public int A_件数 => this._回数群.Count;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <param name="p_語群">鍵の語の並び</param>
        /// <returns></returns>
        public static ulong Get_ハッシュ(ReadOnlySpan<ulong> p_語群)
        {
            var l_ハッシュ = 0UL;
            foreach (var l_語 in p_語群)
            {
                l_ハッシュ = ブルームフィルタ.Get_混合(l_ハッシュ ^ l_語);
            }

            return l_ハッシュ;
        }

        /// <summary>
        /// 鍵を数える
        /// </summary>
        /// <param name="p_語群">鍵の語の並び</param>
        /// <param name="p_ハッシュ">鍵のハッシュ</param>
        /// <param name="p_回数">足す回数 (1 以上)</param>
        public void V_数える(ReadOnlySpan<ulong> p_語群, ulong p_ハッシュ, uint p_回数 = 1U)
        {
            var l_マスク = this._番号群.Length - 1;
            var l_場所 = (int)p_ハッシュ & l_マスク;
            while (this._番号群[l_場所] != 0)
            {
                var l_番号 = this._番号群[l_場所] - 1;
                if (this._ハッシュ群[l_番号] == p_ハッシュ && this.Get_語群(l_番号).SequenceEqual(p_語群))
                {
                    this._回数群[l_番号] += p_回数;
                    return;
                }

                l_場所 = (l_場所 + 1) & l_マスク;
            }

            this._語群.AddRange(p_語群);
            this._ハッシュ群.Add(p_ハッシュ);
            this._回数群.Add(p_回数);
            this._番号群[l_場所] = this._回数群.Count;
            if (this._回数群.Count * 2L > this._番号群.Length)
            {
                this.V_広げる();
            }
        }

        /// <summary>
        /// 鍵の語の並び
        /// </summary>
        /// <param name="p_番号">入れた順の番号</param>
        /// <returns></returns>
        public ReadOnlySpan<ulong> Get_語群(int p_番号)
        {
            return CollectionsMarshal.AsSpan(this._語群).Slice(p_番号 * p_語数, p_語数);
        }

        /// <summary>
        /// 鍵の出現回数
        /// </summary>
        /// <param name="p_番号">入れた順の番号</param>
        /// <returns></returns>
        public uint Get_回数(int p_番号)
        {
            return this._回数群[p_番号];
        }

        /// <summary>
        /// 空にする
        /// </summary>
        public void V_空にする()
        {
            Array.Clear(this._番号群);
            this._語群.Clear();
            this._ハッシュ群.Clear();
            this._回数群.Clear();
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 場所の数を 2 倍に広げる
        /// </summary>
        private void V_広げる()
        {
            this._番号群 = new int[checked(this._番号群.Length * 2)];
            var l_マスク = this._番号群.Length - 1;
            for (var l_番号 = 0; l_番号 < this._ハッシュ群.Count; l_番号++)
            {
                var l_場所 = (int)this._ハッシュ群[l_番号] & l_マスク;
                while (this._番号群[l_場所] != 0)
                {
                    l_場所 = (l_場所 + 1) & l_マスク;
                }

                this._番号群[l_場所] = l_番号 + 1;
            }
        }

        #endregion
    }
}
