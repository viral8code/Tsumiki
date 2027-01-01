using System.Buffers.Binary;
using System.Runtime.InteropServices;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 束に溜めた並び 1 本を、両方の向きに詰めて読む作業域
    /// </summary>
    internal sealed class 束の並び
    {
        #region 内部変数

        /// <summary>
        /// k-mer ごとの重み (使う分より長いことがある)
        /// </summary>
        private uint[] _重み群 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 並び
        /// </summary>
        public ulong[] A_順 { get; private set; } = [];

        /// <summary>
        /// 並びの逆相補
        /// </summary>
        public ulong[] A_逆 { get; private set; } = [];

        /// <summary>
        /// 並びにある k-mer の延べ数
        /// </summary>
        public int A_kmer数 { get; private set; }

        /// <summary>
        /// k-mer ごとの重み、重みが付いていなければ前の中身のまま
        /// </summary>
        public ReadOnlySpan<uint> A_重み群 => this._重み群;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 塊の先頭の並びを読む
        /// </summary>
        /// <param name="p_残り">まだ読んでいない塊</param>
        /// <param name="p_k長"></param>
        /// <param name="p_Is重み付き">並びのあとに k-mer ごとの重みが付いているか</param>
        /// <returns>読んだバイト数</returns>
        public int Get_読んだバイト数(ReadOnlySpan<byte> p_残り, int p_k長, bool p_Is重み付き)
        {
            var l_塩基数 = BinaryPrimitives.ReadUInt16LittleEndian(p_残り);
            var l_語数 = 詰めた塩基.Get_語数(l_塩基数);
            if (this.A_順.Length < l_語数)
            {
                this.A_順 = new ulong[l_語数];
                this.A_逆 = new ulong[l_語数];
            }

            var l_並びの終わり = SuperKmerSplitter.C_塩基数のバイト数 + ((l_塩基数 + 3) >> 2);
            詰めた塩基.V_読む_バイト列(p_残り[SuperKmerSplitter.C_塩基数のバイト数..l_並びの終わり], this.A_順);
            詰めた塩基.V_逆相補(this.A_順, l_塩基数, this.A_逆);
            this.A_kmer数 = l_塩基数 - p_k長 + 1;
            if (!p_Is重み付き)
            {
                return l_並びの終わり;
            }

            if (this._重み群.Length < this.A_kmer数)
            {
                this._重み群 = new uint[this.A_kmer数];
            }

            var l_重み群 = MemoryMarshal.Cast<byte, uint>(p_残り.Slice(l_並びの終わり, this.A_kmer数 * SuperKmerSplitter.C_重みのバイト数));
            l_重み群.CopyTo(this._重み群);
            return l_並びの終わり + (l_重み群.Length * SuperKmerSplitter.C_重みのバイト数);
        }

        #endregion
    }
}
