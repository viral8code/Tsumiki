using System.Collections.Concurrent;
using System.Runtime.CompilerServices;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer の順鎖と逆相補に現れる、決まった長さの短い並びを持つビットの表
    /// </summary>
    internal sealed class 部分kmerの表
    {
        #region 定数

        /// <summary>
        /// 短い並びの長さ
        /// </summary>
        public const int C_部分長 = 14;

        /// <summary>
        /// 短い並びのパック値を残すマスク
        /// </summary>
        public const uint C_マスク = (1u << (2 * C_部分長)) - 1u;

        /// <summary>
        /// 逆相補の並びで、入ってくる塩基を置く位置
        /// </summary>
        private const int C_最上位への移動 = 2 * (C_部分長 - 1);

        #endregion

        #region 内部変数

        /// <summary>
        /// 並びごとに 1 ビット
        /// </summary>
        private readonly ulong[] _語 = new ulong[(1L << (2 * C_部分長)) / 64];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 右詰めの 2 bit パック値の k-mer 群から表を作る
        /// </summary>
        /// <param name="p_パック値群">信頼できる k-mer (どちらの向きでもよい)</param>
        /// <param name="p_k長">k 長 (C_部分長 以上 64 以下)</param>
        /// <param name="p_スレッド数">並列の数</param>
        /// <returns>作った表</returns>
        public static 部分kmerの表 Get_作成(IEnumerable<UInt128> p_パック値群, int p_k長, int p_スレッド数)
        {
            var l_表 = new 部分kmerの表();
            _ = Parallel.ForEach(Partitioner.Create(p_パック値群), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, x => l_表.V_登録(x, p_k長));
            return l_表;
        }

        /// <summary>
        /// 1 つの k-mer の短い並びを、順鎖と逆相補の両方で表に載せる (同時に呼んでよい)
        /// </summary>
        /// <param name="p_パック値">右詰めの 2 bit パック値 (先頭の塩基が上位)</param>
        /// <param name="p_k長">k 長</param>
        public void V_登録(UInt128 p_パック値, int p_k長)
        {
            var l_上位 = (ulong)(p_パック値 >> 64);
            var l_下位 = (ulong)p_パック値;
            var l_順 = 0u;
            var l_逆 = 0u;
            for (var l_位置 = 0; l_位置 < p_k長; l_位置++)
            {
                var l_移動 = 2 * (p_k長 - 1 - l_位置);
                var l_コドン = (uint)((l_移動 >= 64 ? l_上位 >> (l_移動 - 64) : l_下位 >> l_移動) & 3UL);
                l_順 = ((l_順 << 2) | l_コドン) & C_マスク;
                l_逆 = (l_逆 >> 2) | ((3u - l_コドン) << C_最上位への移動);
                if (l_位置 >= C_部分長 - 1)
                {
                    this.V_立てる(l_順);
                    this.V_立てる(l_逆);
                }
            }
        }

        /// <summary>
        /// 2 bit の並びの範囲に、順鎖と逆相補で現れる短い並びをすべて登録する
        /// </summary>
        /// <param name="p_語">先頭の塩基が上位の 2 bit の並び</param>
        /// <param name="p_開始">範囲の最初の塩基</param>
        /// <param name="p_長さ">範囲の塩基数</param>
        public void V_登録_並び(ReadOnlySpan<ulong> p_語, int p_開始, int p_長さ)
        {
            var l_順 = 0u;
            var l_逆 = 0u;
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_塩基の位置 = p_開始 + l_位置;
                var l_コドン = (uint)(p_語[l_塩基の位置 >> 5] >> (62 - ((l_塩基の位置 & 31) << 1))) & 3u;
                l_順 = ((l_順 << 2) | l_コドン) & C_マスク;
                l_逆 = (l_逆 >> 2) | ((3u - l_コドン) << C_最上位への移動);
                if (l_位置 >= C_部分長 - 1)
                {
                    this.V_立てる(l_順);
                    this.V_立てる(l_逆);
                }
            }
        }

        /// <summary>
        /// 短い並びが表にあるか
        /// </summary>
        /// <param name="p_並び">右詰めの 2 bit パック値</param>
        /// <returns>あれば true</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Has並び(uint p_並び)
        {
            return ((this._語[p_並び >> 6] >> (int)(p_並び & 63u)) & 1UL) != 0UL;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 並びのビットを立てる
        /// </summary>
        /// <param name="p_並び">右詰めの 2 bit パック値</param>
        private void V_立てる(uint p_並び)
        {
            var l_ビット = 1UL << (int)(p_並び & 63u);
            ref var l_r_語 = ref this._語[p_並び >> 6];
            if ((Volatile.Read(ref l_r_語) & l_ビット) == 0UL)
            {
                _ = Interlocked.Or(ref l_r_語, l_ビット);
            }
        }

        #endregion
    }
}
