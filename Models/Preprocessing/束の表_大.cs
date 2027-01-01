using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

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

        /// <summary>
        /// ハッシュの乗数 (奇数)
        /// </summary>
        private const ulong C_ハッシュの乗数 = 0x9E37_79B9_7F4A_7C15UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 場所ごとの、鍵の番号に 1 を足した値 (下位 32 bit) とハッシュの下位 32 bit (上位 32 bit)、0 は空き
        /// </summary>
        private ulong[] _場所群 = new ulong[C_初めの大きさ];

        /// <summary>
        /// 入れた順に並べた鍵の語
        /// </summary>
        private readonly List<ulong> _語群 = [];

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
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_ハッシュ(ReadOnlySpan<ulong> p_語群)
        {
            var l_ハッシュ = 0UL;
            foreach (var l_語 in p_語群)
            {
                l_ハッシュ = (l_ハッシュ ^ (l_ハッシュ >> 32) ^ l_語) * C_ハッシュの乗数;
            }

            return l_ハッシュ ^ (l_ハッシュ >> 32);
        }

        /// <summary>
        /// 鍵を数える
        /// </summary>
        /// <param name="p_語群">鍵の語の並び</param>
        /// <param name="p_ハッシュ">鍵のハッシュ</param>
        /// <param name="p_回数">足す回数 (1 以上)</param>
        public void V_数える(ReadOnlySpan<ulong> p_語群, ulong p_ハッシュ, uint p_回数 = 1U)
        {
            var l_場所群 = this._場所群;
            var l_場所 = (int)p_ハッシュ & (l_場所群.Length - 1);
            for (; l_場所群[l_場所] != 0UL; l_場所 = (l_場所 + 1) & (l_場所群.Length - 1))
            {
                if ((uint)(l_場所群[l_場所] >> 32) != (uint)p_ハッシュ)
                {
                    continue;
                }

                var l_番号 = (int)(uint)l_場所群[l_場所] - 1;
                if (this.Get_語群(l_番号).SequenceEqual(p_語群))
                {
                    CollectionsMarshal.AsSpan(this._回数群)[l_番号] += p_回数;
                    return;
                }
            }

            this._語群.AddRange(p_語群);
            this._回数群.Add(p_回数);
            l_場所群[l_場所] = (p_ハッシュ << 32) | (uint)this._回数群.Count;
            if (this._回数群.Count * 2L > l_場所群.Length)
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
            Array.Clear(this._場所群);
            this._語群.Clear();
            this._回数群.Clear();
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 場所の数を 2 倍に広げる
        /// </summary>
        private void V_広げる()
        {
            var l_元の場所群 = this._場所群;
            var l_場所群 = new ulong[checked(l_元の場所群.Length * 2)];
            foreach (var l_値 in l_元の場所群)
            {
                if (l_値 == 0UL)
                {
                    continue;
                }

                var l_場所 = (int)(l_値 >> 32) & (l_場所群.Length - 1);
                while (l_場所群[l_場所] != 0UL)
                {
                    l_場所 = (l_場所 + 1) & (l_場所群.Length - 1);
                }

                l_場所群[l_場所] = l_値;
            }

            this._場所群 = l_場所群;
        }

        #endregion
    }
}
