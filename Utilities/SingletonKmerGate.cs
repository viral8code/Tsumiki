using System.Numerics;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer のハッシュの位置に 1 回と 2 回以上の印を付け、2 回以上出た見込みのある k-mer だけを通す門
    /// </summary>
    internal sealed class SingletonKmerGate
    {
        #region 定数

        /// <summary>
        /// 1 語に詰める位置の数 (1 位置 2 bit)
        /// </summary>
        private const int C_語あたりの位置数 = 32;

        /// <summary>
        /// 1 つの塊の位置の数 (8 語、64 バイト)
        /// </summary>
        private const int C_塊の位置数 = 256;

        /// <summary>
        /// 位置の数の下限
        /// </summary>
        private const long C_位置数の下限 = 1L << 16;

        /// <summary>
        /// 位置の数の上限
        /// </summary>
        private const long C_位置数の上限 = 1L << 31;

        /// <summary>
        /// k-mer の延べ数の見込みに対する位置の数の倍率
        /// </summary>
        private const long C_延べ数に対する倍率 = 2L;

        /// <summary>
        /// 1 回の印のビット
        /// </summary>
        private const ulong C_1回の印 = 1UL;

        /// <summary>
        /// 2 回以上の印のビット
        /// </summary>
        private const ulong C_2回以上の印 = 2UL;

        /// <summary>
        /// 塊の中の位置を取り出すマスク
        /// </summary>
        private const ulong C_塊の中のマスク = C_塊の位置数 - 1;

        /// <summary>
        /// 2 つ目の位置を取り出すずらし幅
        /// </summary>
        private const int C_2つ目のずらし幅 = 8;

        /// <summary>
        /// 塊を選ぶずらし幅
        /// </summary>
        private const int C_塊のずらし幅 = 16;

        /// <summary>
        /// 1 位置のビット数
        /// </summary>
        private const int C_位置のビット数 = 2;

        /// <summary>
        /// splitmix64 の足す値
        /// </summary>
        private const ulong C_混ぜの足す値 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// splitmix64 の 1 つ目の掛ける値
        /// </summary>
        private const ulong C_混ぜの掛ける値_前 = 0xBF58_476D_1CE4_E5B9UL;

        /// <summary>
        /// splitmix64 の 2 つ目の掛ける値
        /// </summary>
        private const ulong C_混ぜの掛ける値_後 = 0x94D0_49BB_1331_11EBUL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 2 bit の数え (0、1 回、2 回以上) を詰めた語
        /// </summary>
        private readonly ulong[] _語群;

        /// <summary>
        /// 塊の数 − 1
        /// </summary>
        private readonly ulong _塊のマスク;

        #endregion

        #region プロパティ

        /// <summary>
        /// 位置の数
        /// </summary>
        public long A_位置数 => (long)this._語群.Length * C_語あたりの位置数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 位置の数ぶんの数えを 0 で用意する
        /// </summary>
        /// <param name="p_位置数">位置の数 (1 つの塊の位置数以上の 2 の冪)</param>
        public SingletonKmerGate(long p_位置数)
        {
            if (p_位置数 < C_塊の位置数 || !BitOperations.IsPow2(p_位置数))
            {
                throw new ArgumentOutOfRangeException(nameof(p_位置数));
            }

            this._語群 = new ulong[p_位置数 / C_語あたりの位置数];
            this._塊のマスク = (ulong)(p_位置数 / C_塊の位置数) - 1UL;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer の延べ数の見込みとメモリ予算から、位置の数を決める
        /// </summary>
        /// <param name="p_延べ数の見込み">数える k-mer の延べ数の見込み</param>
        /// <param name="p_メモリ予算バイト数">k-mer を数えるときのメモリ予算 (門の大きさはこの 1/4 以下)</param>
        /// <returns>延べ数の見込みの 2 倍以上の 2 の冪を、下限・上限・予算で抑えた位置の数</returns>
        public static long Get_位置数(long p_延べ数の見込み, long p_メモリ予算バイト数)
        {
            var l_望む数 = (long)BitOperations.RoundUpToPowerOf2((ulong)Math.Max(1L, p_延べ数の見込み * C_延べ数に対する倍率));
            var l_予算の数 = p_メモリ予算バイト数 > 0L ? 1L << (63 - BitOperations.LeadingZeroCount((ulong)p_メモリ予算バイト数)) : C_位置数の下限;
            return Math.Max(C_位置数の下限, Math.Min(l_望む数, Math.Min(C_位置数の上限, l_予算の数)));
        }

        /// <summary>
        /// 正規形のパック値 (k &lt;= 128) のハッシュ
        /// </summary>
        /// <param name="p_上位">正規形のパック値の上位</param>
        /// <param name="p_下位">正規形のパック値の下位</param>
        /// <returns>64 bit のハッシュ</returns>
        public static ulong Get_ハッシュ(UInt128 p_上位, UInt128 p_下位)
        {
            var l_値 = Get_混ぜ((ulong)p_下位);
            l_値 = Get_混ぜ(l_値 ^ (ulong)(p_下位 >> 64));
            l_値 = Get_混ぜ(l_値 ^ (ulong)p_上位);
            return Get_混ぜ(l_値 ^ (ulong)(p_上位 >> 64));
        }

        /// <summary>
        /// 正準キー (k &gt; 128) のハッシュ
        /// </summary>
        /// <param name="p_正準キー">正規形の向きのキー</param>
        /// <returns>64 bit のハッシュ</returns>
        public static ulong Get_ハッシュ(KmerKey p_正準キー)
        {
            var l_値 = 0UL;
            foreach (var l_語 in p_正準キー.A_パック済みデータ)
            {
                l_値 = Get_混ぜ(l_値 ^ l_語);
            }

            return l_値;
        }

        /// <summary>
        /// ハッシュの 2 つの位置に、出た印を 1 回ぶん付ける (2 回目からは 2 回以上の印)
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        public void V_印(ulong p_ハッシュ)
        {
            var (l_位置1, l_位置2) = this.Get_位置群(p_ハッシュ);
            this.V_印_位置(l_位置1);
            this.V_印_位置(l_位置2);
        }

        /// <summary>
        /// ハッシュの 2 つの位置のどちらにも 2 回以上の印があるか
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        /// <returns>2 回以上出た見込みがあれば真 (2 回以上出た k-mer は必ず真)</returns>
        public bool Is通す(ulong p_ハッシュ)
        {
            var (l_位置1, l_位置2) = this.Get_位置群(p_ハッシュ);
            return this.Is2回以上(l_位置1) && this.Is2回以上(l_位置2);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// splitmix64 の混ぜ
        /// </summary>
        /// <param name="p_値">混ぜる値</param>
        /// <returns>混ぜた値</returns>
        private static ulong Get_混ぜ(ulong p_値)
        {
            var l_値 = p_値 + C_混ぜの足す値;
            l_値 = (l_値 ^ (l_値 >> 30)) * C_混ぜの掛ける値_前;
            l_値 = (l_値 ^ (l_値 >> 27)) * C_混ぜの掛ける値_後;
            return l_値 ^ (l_値 >> 31);
        }

        /// <summary>
        /// ハッシュから、同じ塊の中の 2 つの別の位置を選ぶ
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        /// <returns>2 つの位置</returns>
        private (long A_位置1, long A_位置2) Get_位置群(ulong p_ハッシュ)
        {
            var l_塊の先頭 = (long)((p_ハッシュ >> C_塊のずらし幅) & this._塊のマスク) * C_塊の位置数;
            var l_中1 = p_ハッシュ & C_塊の中のマスク;
            var l_中2 = (p_ハッシュ >> C_2つ目のずらし幅) & C_塊の中のマスク;
            l_中2 = l_中2 == l_中1 ? l_中2 ^ 1UL : l_中2;
            return (l_塊の先頭 + (long)l_中1, l_塊の先頭 + (long)l_中2);
        }

        /// <summary>
        /// 1 つの位置に、出た印を 1 回ぶん付ける
        /// </summary>
        /// <param name="p_位置">位置</param>
        private void V_印_位置(long p_位置)
        {
            ref var l_語 = ref this._語群[p_位置 / C_語あたりの位置数];
            var l_ずらし幅 = (int)(p_位置 % C_語あたりの位置数) * C_位置のビット数;
            if (((Volatile.Read(ref l_語) >> l_ずらし幅) & C_2回以上の印) != 0UL)
            {
                return;
            }

            var l_前の値 = Interlocked.Or(ref l_語, C_1回の印 << l_ずらし幅);
            if (((l_前の値 >> l_ずらし幅) & C_1回の印) != 0UL)
            {
                _ = Interlocked.Or(ref l_語, C_2回以上の印 << l_ずらし幅);
            }
        }

        /// <summary>
        /// 1 つの位置に 2 回以上の印があるか
        /// </summary>
        /// <param name="p_位置">位置</param>
        /// <returns>2 回以上の印があれば真</returns>
        private bool Is2回以上(long p_位置)
        {
            return ((this._語群[p_位置 / C_語あたりの位置数] >> ((int)(p_位置 % C_語あたりの位置数) * C_位置のビット数)) & C_2回以上の印) != 0UL;
        }

        #endregion
    }
}
