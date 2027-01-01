using System.Collections.Concurrent;
using System.Diagnostics.CodeAnalysis;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 固定の語数の k-mer の鍵から 64 bit の値を引く表<br/>
    /// 鍵と値を 1 本の配列に並べて置き、番地の表には件の番号だけを持つ。件の並びは <see cref="Dictionary{TKey, TValue}"/> と同じ (足した順、外した所は最後に空いた所から埋める)
    /// </summary>
    internal sealed class 信頼kmer表
    {
        #region 定数

        /// <summary>
        /// 無いことを表す件の番号
        /// </summary>
        public const int C_無し = -1;

        /// <summary>
        /// 外した件の値に置く印 (値としては使わない)
        /// </summary>
        private const ulong C_外した件の印 = ulong.MaxValue;

        /// <summary>
        /// 番地の表の大きさを決める、件数に掛ける数の分子
        /// </summary>
        private const long C_番地の余裕の分子 = 5L;

        /// <summary>
        /// 番地の表の大きさを決める、件数に掛ける数の分母
        /// </summary>
        private const long C_番地の余裕の分母 = 3L;

        /// <summary>
        /// 番地の表の最小の大きさ
        /// </summary>
        private const int C_番地の数の下限 = 16;

        /// <summary>
        /// ハッシュを混ぜる乗数
        /// </summary>
        private const ulong C_乗数1 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// ハッシュを混ぜる乗数
        /// </summary>
        private const ulong C_乗数2 = 0xC2B2_AE3D_27D4_EB4FUL;

        /// <summary>
        /// 並列に作るときの、1 回に受け持つ件数
        /// </summary>
        private const int C_並列の区切り = 1 << 15;

        /// <summary>
        /// いっぱいになるたびに倍に広げる件数の上限
        /// </summary>
        private const int C_倍に広げる件数の上限 = 1 << 20;

        #endregion

        #region 内部変数

        /// <summary>
        /// 鍵の語数
        /// </summary>
        private readonly int _語数;

        /// <summary>
        /// 1 件の語数 (鍵と値)
        /// </summary>
        private readonly int _幅;

        /// <summary>
        /// 件の番号順に、鍵の語と値を並べたもの
        /// </summary>
        private ulong[] _件群;

        /// <summary>
        /// 番地ごとの、ハッシュの一部と、件の番号 + 1 を詰めた値 (0 は空き、番号の桁だけが 0 なら外した跡)
        /// </summary>
        private uint[] _番地群;

        /// <summary>
        /// 番地の値のうち、件の番号 + 1 を置く桁数
        /// </summary>
        private int _番号の桁数;

        /// <summary>
        /// 使ったことのある件の数
        /// </summary>
        private int _使った件数;

        /// <summary>
        /// 空きではない番地の数 (外した跡を含む)
        /// </summary>
        private int _埋まった番地数;

        /// <summary>
        /// 最後に外した件の番号 (無ければ C_無し)
        /// </summary>
        private int _空いた件 = C_無し;

        #endregion

        #region プロパティ

        /// <summary>
        /// 入っている件数
        /// </summary>
        public int Count { get; private set; }

        /// <summary>
        /// 件の番号の上限 (この番号未満を見れば、すべての件を見たことになる)
        /// </summary>
        public int A_番号の上限 => this._使った件数;

        /// <summary>
        /// 鍵の語数
        /// </summary>
        public int A_語数 => this._語数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の表を作る
        /// </summary>
        /// <param name="p_語数">鍵の語数</param>
        /// <param name="p_件数の見込み">入れる件数の見込み</param>
        public 信頼kmer表(int p_語数, long p_件数の見込み)
        {
            this._語数 = p_語数;
            this._幅 = p_語数 + 1;
            var l_件数 = Math.Max(1L, p_件数の見込み);
            this._件群 = new ulong[l_件数 * this._幅];
            this.V_用意_番地(l_件数);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵の語と値を並べた塊を順につないで表を作る (同じ鍵の値は足し合わせ、初めに出た所に置く)
        /// </summary>
        /// <param name="p_語数">鍵の語数</param>
        /// <param name="p_塊群">件を並べた塊と、その語数 (使い終えた塊から手放す)</param>
        /// <param name="p_値の上限">足し合わせた値の上限</param>
        /// <param name="p_スレッド数">並列に作るスレッド数</param>
        /// <returns>作った表</returns>
        public static 信頼kmer表 Get_作成(int p_語数, List<(ulong[]? A_塊, int A_語数)> p_塊群, ulong p_値の上限, int p_スレッド数)
        {
            var l_幅 = p_語数 + 1;
            var l_件数 = p_塊群.Sum(static x => (long)x.A_語数) / l_幅;
            var l_表 = new 信頼kmer表(p_語数, l_件数);
            var l_開始群 = new long[p_塊群.Count];
            for (var l_番号 = 1; l_番号 < p_塊群.Count; l_番号++)
            {
                l_開始群[l_番号] = l_開始群[l_番号 - 1] + p_塊群[l_番号 - 1].A_語数;
            }

            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            _ = Parallel.For(0, p_塊群.Count, l_並列, i =>
            {
                Array.Copy(p_塊群[i].A_塊!, 0L, l_表._件群, l_開始群[i], p_塊群[i].A_語数);
                p_塊群[i] = (null, 0);
            });
            l_表._使った件数 = (int)l_件数;
            l_表.Count = (int)l_件数;
            l_表._埋まった番地数 = (int)l_件数;
            if (!l_表.Is成功_番地へ入れる(l_並列))
            {
                l_表.V_まとめ直す_重なり(p_値の上限);
            }

            return l_表;
        }

        /// <summary>
        /// 鍵の件の番号を引く
        /// </summary>
        /// <param name="p_鍵">鍵の語</param>
        /// <returns>無ければ C_無し</returns>
        public int Get_番号(ReadOnlySpan<ulong> p_鍵)
        {
            return this.Get_番号(ref MemoryMarshal.GetReference(p_鍵), this.Get_ハッシュ(ref MemoryMarshal.GetReference(p_鍵)));
        }

        /// <summary>
        /// 1 語の鍵の件の番号を引く
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <returns>無ければ C_無し</returns>
        public int Get_番号(ulong p_鍵)
        {
            return this.Get_番号(ref p_鍵, Get_ハッシュ1(p_鍵));
        }

        /// <summary>
        /// 右詰めの詰めた値の鍵の件の番号を引く
        /// </summary>
        /// <param name="p_上位">128 bit を超える側</param>
        /// <param name="p_下位"></param>
        /// <returns>無ければ C_無し</returns>
        public int Get_番号(UInt128 p_上位, UInt128 p_下位)
        {
            Span<ulong> l_鍵 = stackalloc ulong[4];
            V_書く_鍵(p_上位, p_下位, l_鍵[..this._語数]);
            return this.Get_番号(ref MemoryMarshal.GetReference(l_鍵), this.Get_ハッシュ(ref MemoryMarshal.GetReference(l_鍵)));
        }

        /// <summary>
        /// 右詰めの詰めた値を、鍵の語の並び (上位から) に書く
        /// </summary>
        /// <param name="p_上位">128 bit を超える側</param>
        /// <param name="p_下位"></param>
        /// <param name="p_書く先">鍵の語数の長さ (1〜4)</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static void V_書く_鍵(UInt128 p_上位, UInt128 p_下位, Span<ulong> p_書く先)
        {
            var l_末尾 = p_書く先.Length - 1;
            p_書く先[l_末尾] = (ulong)p_下位;
            if (l_末尾 >= 1)
            {
                p_書く先[l_末尾 - 1] = (ulong)(p_下位 >> 64);
            }

            if (l_末尾 >= 2)
            {
                p_書く先[l_末尾 - 2] = (ulong)p_上位;
            }

            if (l_末尾 >= 3)
            {
                p_書く先[0] = (ulong)(p_上位 >> 64);
            }
        }

        /// <summary>
        /// 件の鍵の語
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns></returns>
        public ReadOnlySpan<ulong> Get_鍵(int p_番号)
        {
            return this._件群.AsSpan(p_番号 * this._幅, this._語数);
        }

        /// <summary>
        /// 件の鍵を、右詰めの詰めた値で返す (鍵が 4 語まで)
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns></returns>
        public (UInt128 A_上位, UInt128 A_下位) Get_詰めた値(int p_番号)
        {
            ref var l_r_件 = ref this.Get_件の参照(p_番号);
            return this._語数 switch
            {
                1 => (UInt128.Zero, l_r_件),
                2 => (UInt128.Zero, new UInt128(l_r_件, Unsafe.Add(ref l_r_件, 1))),
                3 => (l_r_件, new UInt128(Unsafe.Add(ref l_r_件, 1), Unsafe.Add(ref l_r_件, 2))),
                _ => (new UInt128(l_r_件, Unsafe.Add(ref l_r_件, 1)), new UInt128(Unsafe.Add(ref l_r_件, 2), Unsafe.Add(ref l_r_件, 3))),
            };
        }

        /// <summary>
        /// 件の値の置き場所
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns></returns>
        public ref ulong Get_値の参照(int p_番号)
        {
            return ref Unsafe.Add(ref this.Get_件の参照(p_番号), this._語数);
        }

        /// <summary>
        /// 番号の件が入っているか (外していないか)
        /// </summary>
        /// <param name="p_番号">上限未満の件の番号</param>
        /// <returns></returns>
        public bool Is使用中(int p_番号)
        {
            return this.Get_値の参照(p_番号) != C_外した件の印;
        }

        /// <summary>
        /// 鍵が無ければ足す
        /// </summary>
        /// <param name="p_鍵">鍵の語</param>
        /// <param name="p_値">値</param>
        /// <returns>足したら true</returns>
        public bool Is成功_追加(ReadOnlySpan<ulong> p_鍵, ulong p_値)
        {
            ref var l_r_鍵 = ref MemoryMarshal.GetReference(p_鍵);
            var l_ハッシュ = this.Get_ハッシュ(ref l_r_鍵);
            if (this.Get_番号(ref l_r_鍵, l_ハッシュ) != C_無し)
            {
                return false;
            }

            int l_番号;
            if (this._空いた件 != C_無し)
            {
                l_番号 = this._空いた件;
                this._空いた件 = (int)(long)this.Get_件の参照(l_番号);
            }
            else
            {
                if ((this._使った件数 + 1L) * this._幅 > this._件群.Length)
                {
                    this.V_広げる_件群();
                }

                l_番号 = this._使った件数++;
            }

            ref var l_r_件 = ref this.Get_件の参照(l_番号);
            p_鍵[..this._語数].CopyTo(MemoryMarshal.CreateSpan(ref l_r_件, this._語数));
            Unsafe.Add(ref l_r_件, this._語数) = p_値;
            this.Count++;
            if ((this._埋まった番地数 + 1L) * 4L > this._番地群.Length * 3L || this._使った件数 >= this.A_番号の限り)
            {
                this.V_用意_番地(this.Count + Math.Max(Get_広げる件数(this.Count), this.Count / 4L));
                this.V_入れ直す();
                return true;
            }

            this.V_入れる_番地(l_番号, l_ハッシュ);
            return true;
        }

        /// <summary>
        /// 鍵があれば外す
        /// </summary>
        /// <param name="p_鍵">鍵の語</param>
        /// <returns>外したら true</returns>
        public bool Is成功_除去(ReadOnlySpan<ulong> p_鍵)
        {
            ref var l_r_鍵 = ref MemoryMarshal.GetReference(p_鍵);
            var l_ハッシュ = this.Get_ハッシュ(ref l_r_鍵);
            var l_番号 = this.Get_番号(ref l_r_鍵, l_ハッシュ);
            if (l_番号 == C_無し)
            {
                return false;
            }

            var l_番地 = this.Get_番地(l_ハッシュ);
            var l_探す値 = this.Get_番地の値(l_ハッシュ, l_番号);
            while (this._番地群[l_番地] != l_探す値)
            {
                l_番地 = l_番地 + 1 == this._番地群.Length ? 0 : l_番地 + 1;
            }

            this._番地群[l_番地] = 1U << this._番号の桁数;
            ref var l_r_件 = ref this.Get_件の参照(l_番号);
            l_r_件 = (ulong)(long)this._空いた件;
            Unsafe.Add(ref l_r_件, this._語数) = C_外した件の印;
            this._空いた件 = l_番号;
            this.Count--;
            return true;
        }

        /// <summary>
        /// 並べた鍵の件の番号をまとめて引く (番地と件をそれぞれ続けて読み、メモリの待ちを重ねる)
        /// </summary>
        /// <param name="p_鍵群">鍵の語を続けて並べたもの</param>
        /// <param name="p_番号群">鍵ごとの件の番号の書く先 (無ければ C_無し)</param>
        public void V_引く_まとめて(ReadOnlySpan<ulong> p_鍵群, Span<int> p_番号群)
        {
            var l_番地 = p_番号群.Length <= 512 ? stackalloc int[p_番号群.Length] : new int[p_番号群.Length];
            var l_目印 = p_番号群.Length <= 512 ? stackalloc uint[p_番号群.Length] : new uint[p_番号群.Length];
            ref var l_r_鍵群 = ref MemoryMarshal.GetReference(p_鍵群);
            ref var l_r_番地群 = ref MemoryMarshal.GetArrayDataReference(this._番地群);
            var l_番号のマスク = this.A_番号のマスク;
            for (var l_i = 0; l_i < p_番号群.Length; l_i++)
            {
                var l_ハッシュ = this.Get_ハッシュ(ref Unsafe.Add(ref l_r_鍵群, l_i * this._語数));
                l_番地[l_i] = this.Get_番地(l_ハッシュ);
                l_目印[l_i] = (uint)l_ハッシュ << this._番号の桁数;
            }

            for (var l_i = 0; l_i < p_番号群.Length; l_i++)
            {
                var l_今 = l_番地[l_i];
                var l_探す = l_目印[l_i];
                var l_値 = Unsafe.Add(ref l_r_番地群, l_今);
                while (l_値 != 0U && ((l_値 ^ l_探す) > l_番号のマスク || (l_値 & l_番号のマスク) == 0U))
                {
                    l_今 = l_今 + 1 == this._番地群.Length ? 0 : l_今 + 1;
                    l_値 = Unsafe.Add(ref l_r_番地群, l_今);
                }

                p_番号群[l_i] = (int)(l_値 & l_番号のマスク) - 1;
            }

            for (var l_i = 0; l_i < p_番号群.Length; l_i++)
            {
                if (p_番号群[l_i] >= 0 && !this.Is同じ鍵(ref this.Get_件の参照(p_番号群[l_i]), ref Unsafe.Add(ref l_r_鍵群, l_i * this._語数)))
                {
                    p_番号群[l_i] = this.Get_番号(p_鍵群.Slice(l_i * this._語数, this._語数));
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 番地の値のうち、件の番号 + 1 を置く桁
        /// </summary>
        private uint A_番号のマスク => (1U << this._番号の桁数) - 1U;

        /// <summary>
        /// 今の桁数で置ける件の番号の限り
        /// </summary>
        private int A_番号の限り => (1 << this._番号の桁数) - 1;

        /// <summary>
        /// 件の先頭の置き場所
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private ref ulong Get_件の参照(int p_番号)
        {
            return ref Unsafe.Add(ref MemoryMarshal.GetArrayDataReference(this._件群), (nint)p_番号 * this._幅);
        }

        /// <summary>
        /// 鍵のハッシュから件の番号を引く
        /// </summary>
        /// <param name="p_r_鍵">鍵の先頭の語</param>
        /// <param name="p_ハッシュ">鍵のハッシュ</param>
        /// <returns>無ければ C_無し</returns>
        private int Get_番号(ref ulong p_r_鍵, ulong p_ハッシュ)
        {
            ref var l_r_番地群 = ref MemoryMarshal.GetArrayDataReference(this._番地群);
            var l_大きさ = this._番地群.Length;
            var l_番号のマスク = this.A_番号のマスク;
            var l_探す = (uint)p_ハッシュ << this._番号の桁数;
            for (var l_番地 = this.Get_番地(p_ハッシュ); ; l_番地 = l_番地 + 1 == l_大きさ ? 0 : l_番地 + 1)
            {
                var l_値 = Unsafe.Add(ref l_r_番地群, l_番地);
                if (l_値 == 0U)
                {
                    return C_無し;
                }

                if ((l_値 ^ l_探す) <= l_番号のマスク && (l_値 & l_番号のマスク) is > 0U and var l_番号 && this.Is同じ鍵(ref this.Get_件の参照((int)l_番号 - 1), ref p_r_鍵))
                {
                    return (int)l_番号 - 1;
                }
            }
        }

        /// <summary>
        /// 2 つの鍵が同じか
        /// </summary>
        /// <param name="p_r_左">鍵の先頭の語</param>
        /// <param name="p_r_右">鍵の先頭の語</param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private bool Is同じ鍵(ref ulong p_r_左, ref ulong p_r_右)
        {
            for (var l_語 = this._語数 - 1; l_語 >= 0; l_語--)
            {
                if (Unsafe.Add(ref p_r_左, l_語) != Unsafe.Add(ref p_r_右, l_語))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 鍵のハッシュ
        /// </summary>
        /// <param name="p_r_鍵">鍵の先頭の語</param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private ulong Get_ハッシュ(ref ulong p_r_鍵)
        {
            if (this._語数 == 1)
            {
                return Get_ハッシュ1(p_r_鍵);
            }

            var l_ハッシュ = Get_混ぜた積(p_r_鍵 ^ C_乗数1, Unsafe.Add(ref p_r_鍵, 1) ^ C_乗数2);
            for (var l_語 = 2; l_語 < this._語数; l_語++)
            {
                l_ハッシュ = Get_混ぜた積(l_ハッシュ ^ C_乗数1, Unsafe.Add(ref p_r_鍵, l_語) ^ C_乗数2);
            }

            return Get_混ぜた積(l_ハッシュ, C_乗数1);
        }

        /// <summary>
        /// 1 語の鍵のハッシュ
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_ハッシュ1(ulong p_鍵)
        {
            return Get_混ぜた積(p_鍵 ^ C_乗数2, C_乗数1);
        }

        /// <summary>
        /// 128 bit の積の上位と下位を混ぜる
        /// </summary>
        /// <param name="p_左"></param>
        /// <param name="p_右"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_混ぜた積(ulong p_左, ulong p_右)
        {
            var l_上位 = Math.BigMul(p_左, p_右, out var l_下位);
            return l_上位 ^ l_下位;
        }

        /// <summary>
        /// ハッシュから最初に見る番地を求める
        /// </summary>
        /// <param name="p_ハッシュ"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int Get_番地(ulong p_ハッシュ)
        {
            return (int)(((p_ハッシュ >> 32) * (ulong)this._番地群.Length) >> 32);
        }

        /// <summary>
        /// 件を指す番地の値
        /// </summary>
        /// <param name="p_ハッシュ">鍵のハッシュ</param>
        /// <param name="p_番号">件の番号</param>
        /// <returns></returns>
        private uint Get_番地の値(ulong p_ハッシュ, int p_番号)
        {
            return ((uint)p_ハッシュ << this._番号の桁数) | (uint)(p_番号 + 1);
        }

        /// <summary>
        /// 件数に見合う空の番地の表を用意する
        /// </summary>
        /// <param name="p_件数">入れる件数の見込み</param>
        [MemberNotNull(nameof(_番地群))]
        private void V_用意_番地(long p_件数)
        {
            this._番地群 = [];
            this._番地群 = new uint[Math.Max(C_番地の数の下限, p_件数 * C_番地の余裕の分子 / C_番地の余裕の分母)];
            this._番号の桁数 = 64 - System.Numerics.BitOperations.LeadingZeroCount((ulong)Math.Max(p_件数, this._使った件数) + 1UL);
            this._埋まった番地数 = 0;
        }

        /// <summary>
        /// 件を、空きの番地に入れる
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <param name="p_ハッシュ">鍵のハッシュ</param>
        private void V_入れる_番地(int p_番号, ulong p_ハッシュ)
        {
            var l_番地 = this.Get_番地(p_ハッシュ);
            while (this._番地群[l_番地] != 0U)
            {
                l_番地 = l_番地 + 1 == this._番地群.Length ? 0 : l_番地 + 1;
            }

            this._番地群[l_番地] = this.Get_番地の値(p_ハッシュ, p_番号);
            this._埋まった番地数++;
        }

        /// <summary>
        /// 使っている件を、空の番地の表に入れ直す
        /// </summary>
        private void V_入れ直す()
        {
            for (var l_番号 = 0; l_番号 < this._使った件数; l_番号++)
            {
                if (this.Is使用中(l_番号))
                {
                    this.V_入れる_番地(l_番号, this.Get_ハッシュ(ref this.Get_件の参照(l_番号)));
                }
            }
        }

        /// <summary>
        /// すべての件を並列に番地の表へ入れる (確保したばかりの場所を先に読むと、書くときに全スレッドの番地の控えを捨てさせることになるので、初めに 0 で書く)
        /// </summary>
        /// <param name="p_並列">並列の設定</param>
        /// <returns>同じ鍵の件があれば false (番地の表は途中までになる)</returns>
        private bool Is成功_番地へ入れる(ParallelOptions p_並列)
        {
            var l_重なりの数 = 0;
            _ = Parallel.ForEach(Partitioner.Create(0, this._番地群.Length), p_並列, x => this._番地群.AsSpan(x.Item1, x.Item2 - x.Item1).Clear());
            _ = Parallel.For(0, (this._使った件数 + C_並列の区切り - 1) / C_並列の区切り, p_並列, l_区切り =>
            {
                var l_終わり = Math.Min(this._使った件数, (l_区切り + 1) * C_並列の区切り);
                for (var l_番号 = l_区切り * C_並列の区切り; l_番号 < l_終わり; l_番号++)
                {
                    if (!this.Is成功_番地へ入れる_競う(l_番号))
                    {
                        _ = Interlocked.Increment(ref l_重なりの数);
                    }
                }
            });
            return l_重なりの数 == 0;
        }

        /// <summary>
        /// ほかのスレッドと競いながら、件を空きの番地に入れる
        /// </summary>
        /// <param name="p_番号">件の番号</param>
        /// <returns>同じ鍵の件が既にあれば false</returns>
        private bool Is成功_番地へ入れる_競う(int p_番号)
        {
            ref var l_r_鍵 = ref this.Get_件の参照(p_番号);
            var l_ハッシュ = this.Get_ハッシュ(ref l_r_鍵);
            var l_入れる値 = this.Get_番地の値(l_ハッシュ, p_番号);
            var l_番号のマスク = this.A_番号のマスク;
            for (var l_番地 = this.Get_番地(l_ハッシュ); ; l_番地 = l_番地 + 1 == this._番地群.Length ? 0 : l_番地 + 1)
            {
                var l_値 = Volatile.Read(ref this._番地群[l_番地]);
                if (l_値 == 0U)
                {
                    l_値 = Interlocked.CompareExchange(ref this._番地群[l_番地], l_入れる値, 0U);
                    if (l_値 == 0U)
                    {
                        return true;
                    }
                }

                if ((l_値 ^ l_入れる値) <= l_番号のマスク && this.Is同じ鍵(ref this.Get_件の参照((int)(l_値 & l_番号のマスク) - 1), ref l_r_鍵))
                {
                    return false;
                }
            }
        }

        /// <summary>
        /// 同じ鍵の件の値を、初めに出た件に足し合わせて詰め直す
        /// </summary>
        /// <param name="p_値の上限">足し合わせた値の上限</param>
        private void V_まとめ直す_重なり(ulong p_値の上限)
        {
            var l_件数 = this._使った件数;
            var l_元 = this._件群;
            this._件群 = new ulong[l_元.Length];
            this._使った件数 = 0;
            this.Count = 0;
            this.V_用意_番地(l_件数);
            for (var l_番号 = 0; l_番号 < l_件数; l_番号++)
            {
                var l_鍵 = l_元.AsSpan(l_番号 * this._幅, this._語数);
                var l_値 = l_元[(l_番号 * this._幅) + this._語数];
                if (!this.Is成功_追加(l_鍵, Math.Min(l_値, p_値の上限)))
                {
                    ref var l_r_値 = ref this.Get_値の参照(this.Get_番号(l_鍵));
                    l_r_値 = Math.Min(p_値の上限, l_r_値 + l_値);
                }
            }
        }

        /// <summary>
        /// いっぱいになったときに足す件数 (小さいうちは倍にし、大きくなったらメモリの余りを抑える)
        /// </summary>
        /// <param name="p_件数">今の件数</param>
        /// <returns></returns>
        private static long Get_広げる件数(int p_件数)
        {
            return p_件数 < C_倍に広げる件数の上限 ? p_件数 + 16L : p_件数 / 8L;
        }

        /// <summary>
        /// 件を置く配列を広げる
        /// </summary>
        private void V_広げる_件群()
        {
            var l_件数 = Math.Min(Array.MaxLength / this._幅, this._使った件数 + Get_広げる件数(this._使った件数));
            var l_先 = new ulong[l_件数 * this._幅];
            Array.Copy(this._件群, l_先, (long)this._使った件数 * this._幅);
            this._件群 = l_先;
        }

        #endregion
    }
}
