using System.Buffers.Binary;
using System.Collections.Concurrent;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer (k &lt;= 64) を、どれも 1 回ずつ現れるように繋いだ 2 bit / 塩基の並び<br/>
    /// 1 つの窓の場所が分かれば、続く窓は並びとの一致でまとめて調べられる
    /// </summary>
    internal sealed class 信頼kmerの並び
    {
        #region 定数

        /// <summary>
        /// 並びの前後に置く、どの k-mer も無い塩基の数
        /// </summary>
        private const int C_端の余白 = 128;

        /// <summary>
        /// k-mer 1 つあたりの表の場所の数
        /// </summary>
        private const double C_1件あたりの場所の数 = 1.6D;

        /// <summary>
        /// 1 つのスレッドが一度に受け持つ起点の数
        /// </summary>
        private const int C_一度に受け持つ起点の数 = 4_096;

        /// <summary>
        /// 並べられる塩基の数の上限
        /// </summary>
        private const long C_塩基数の上限 = 1L << 31;

        /// <summary>
        /// 短い並びの長さ
        /// </summary>
        private const int C_部分長 = 部分kmerの表.C_部分長;

        /// <summary>
        /// ハッシュで上位の語に掛ける奇数
        /// </summary>
        private const ulong C_上位に掛ける数 = 0x9E37_79B9_7F4A_7C15UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 繋いだ並び (先頭の塩基が語の上位)
        /// </summary>
        private readonly ulong[] _語;

        /// <summary>
        /// 繋いだ並びのうち、前の塩基と続いていない塩基の印 (先頭の塩基が語の上位)
        /// </summary>
        private readonly ulong[] _区切り;

        /// <summary>
        /// k-mer のハッシュから場所を引く開番地法の表 (下位に始まりの位置、上位にハッシュの一部、0 は空き)
        /// </summary>
        private readonly uint[] _表;

        /// <summary>
        /// 表の値のうち、位置に使う桁の数
        /// </summary>
        private readonly int _位置の桁数;

        /// <summary>
        /// 信頼できる k-mer の短い並びの表、使わなければ null
        /// </summary>
        private readonly 部分kmerの表? _部分表;

        #endregion

        #region プロパティ

        /// <summary>
        /// k 長
        /// </summary>
        public int A_k長 => this._k長;

        /// <summary>
        /// 信頼できる k-mer の短い並びの表、使わなければ null
        /// </summary>
        public 部分kmerの表? A_部分表 => this._部分表;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 繋いだ並びから表を作る
        /// </summary>
        /// <param name="p_k長"></param>
        /// <param name="p_件数">k-mer の数</param>
        /// <param name="p_並び群">塩基の 2 bit 値と、並びごとの長さ</param>
        /// <param name="p_Is部分表を作る"></param>
        /// <param name="p_部分表">作らずに使う短い並びの表</param>
        /// <param name="p_スレッド数"></param>
        private 信頼kmerの並び(int p_k長, int p_件数, IReadOnlyList<(List<byte> A_塩基群, List<int> A_長さ群)> p_並び群, bool p_Is部分表を作る, 部分kmerの表? p_部分表, int p_スレッド数)
        {
            this._k長 = p_k長;
            var l_塩基数 = p_並び群.Sum(static x => (long)x.A_塩基群.Count) + (2L * C_端の余白);
            if (l_塩基数 >= C_塩基数の上限)
            {
                throw new InvalidOperationException(nameof(C_塩基数の上限));
            }

            this._語 = new ulong[(l_塩基数 >> 5) + 2L];
            this._区切り = new ulong[(l_塩基数 >> 6) + 2L];
            this._位置の桁数 = BitOperations.Log2((ulong)l_塩基数) + 1;
            this._表 = new uint[Math.Max(1_024L, (long)(p_件数 * C_1件あたりの場所の数))];
            this._部分表 = p_Is部分表を作る ? new 部分kmerの表() : p_部分表;
            List<(int A_開始, int A_長さ)> l_範囲群 = [];
            var l_位置 = C_端の余白;
            foreach (var (l_塩基群, l_長さ群) in p_並び群)
            {
                foreach (var l_塩基 in CollectionsMarshal.AsSpan(l_塩基群))
                {
                    this._語[l_位置 >> 5] |= (ulong)l_塩基 << (62 - ((l_位置 & 31) << 1));
                    l_位置++;
                }

                l_位置 -= l_塩基群.Count;
                foreach (var l_長さ in l_長さ群)
                {
                    this._区切り[l_位置 >> 6] |= 1UL << (63 - (l_位置 & 63));
                    l_範囲群.Add((l_位置, l_長さ));
                    l_位置 += l_長さ;
                }

                l_塩基群.Clear();
                l_塩基群.TrimExcess();
            }

            this._区切り[l_位置 >> 6] |= 1UL << (63 - (l_位置 & 63));
            if (l_範囲群.Count == 0)
            {
                return;
            }

            _ = Parallel.ForEach(Partitioner.Create(0, l_範囲群.Count), new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, x =>
            {
                for (var l_番号 = x.Item1; l_番号 < x.Item2; l_番号++)
                {
                    this.V_登録_範囲(l_範囲群[l_番号].A_開始, l_範囲群[l_番号].A_長さ);
                    if (p_Is部分表を作る)
                    {
                        this._部分表!.V_登録_並び(this._語, l_範囲群[l_番号].A_開始, l_範囲群[l_番号].A_長さ);
                    }
                }
            });
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 信頼できる k-mer を繋いで並びを作る
        /// </summary>
        /// <param name="p_正規形群">信頼できる k-mer の正規形 (右詰め、重複なし)</param>
        /// <param name="p_k長">k 長 (64 以下)</param>
        /// <param name="p_Is部分表を作る">短い並びの表も作るか</param>
        /// <param name="p_部分表">作らずに使う短い並びの表、無ければ null</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <returns>繋いだ並び (繋ぎ方はスレッドの進み方で変わるが、どの k-mer があるかの答えは変わらない)</returns>
        public static 信頼kmerの並び Get_作成(UInt128[] p_正規形群, int p_k長, bool p_Is部分表を作る, 部分kmerの表? p_部分表, int p_スレッド数)
        {
            var l_件数 = p_正規形群.Length;
            return new 信頼kmerの並び(p_k長, l_件数, Get_繋いだ並び群(p_正規形群, p_k長, p_スレッド数), p_Is部分表を作る, p_部分表, p_スレッド数);
        }

        /// <summary>
        /// リードの塩基 ID 列を、2 bit の並びと曖昧塩基の印に詰める
        /// </summary>
        /// <param name="p_塩基列"></param>
        /// <param name="p_語">2 bit の並びの書き込み先 (曖昧塩基は 0)、Get_詰める語数 より長いこと</param>
        /// <param name="p_曖昧">曖昧塩基の印の書き込み先 (リードより後ろも印を付ける)、Get_詰める語数 より長いこと</param>
        public static void V_詰める(ReadOnlySpan<byte> p_塩基列, Span<ulong> p_語, Span<ulong> p_曖昧)
        {
            p_曖昧.Clear();
            var l_語 = 0UL;
            for (var l_位置 = 0; l_位置 < p_塩基列.Length; l_位置++)
            {
                var l_値 = (uint)(p_塩基列[l_位置] - 1);
                if (l_値 > 3U)
                {
                    l_値 = 0U;
                    p_曖昧[l_位置 >> 6] |= 1UL << (63 - (l_位置 & 63));
                }

                l_語 = (l_語 << 2) | l_値;
                if ((l_位置 & 31) == 31)
                {
                    p_語[l_位置 >> 5] = l_語;
                }
            }

            var l_終わり = p_塩基列.Length;
            p_語[(l_終わり >> 5)..].Clear();
            if ((l_終わり & 31) != 0)
            {
                p_語[l_終わり >> 5] = l_語 << (64 - ((l_終わり & 31) << 1));
            }

            p_曖昧[l_終わり >> 6] |= ulong.MaxValue >> (l_終わり & 63);
            p_曖昧[((l_終わり >> 6) + 1)..].Fill(ulong.MaxValue);
        }

        /// <summary>
        /// リードを詰めるのに要る語の数
        /// </summary>
        /// <param name="p_塩基数"></param>
        /// <returns></returns>
        public static int Get_詰める語数(int p_塩基数)
        {
            return (p_塩基数 >> 5) + 4;
        }

        /// <summary>
        /// 詰めた並びの 1 塩基を置き換える
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_値">塩基の 2 bit 値</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static void V_置き換える(Span<ulong> p_語, int p_位置, ulong p_値)
        {
            var l_ずらし = 62 - ((p_位置 & 31) << 1);
            ref var l_r_語 = ref p_語[p_位置 >> 5];
            l_r_語 = (l_r_語 & ~(3UL << l_ずらし)) | (p_値 << l_ずらし);
        }

        /// <summary>
        /// 窓から始まる、信頼できるか信頼できないかが同じ窓の続きを返す
        /// </summary>
        /// <param name="p_語">リードの 2 bit の並び</param>
        /// <param name="p_曖昧">リードの曖昧塩基の印</param>
        /// <param name="p_窓">調べる最初の窓</param>
        /// <param name="p_最後の窓">調べる最後の窓</param>
        /// <param name="p_Is信頼">続きの窓が信頼できるか</param>
        /// <returns>続きの最後の窓 (次の窓も同じ答えのことがある)</returns>
        public int Get_続きの最後(ReadOnlySpan<ulong> p_語, ReadOnlySpan<ulong> p_曖昧, int p_窓, int p_最後の窓, out bool p_Is信頼)
        {
            p_Is信頼 = false;
            var l_窓の曖昧 = Get_64個の印(p_曖昧, p_窓) & (ulong.MaxValue << (64 - this._k長));
            if (l_窓の曖昧 != 0UL)
            {
                return Math.Min(p_最後の窓, p_窓 + 63 - BitOperations.TrailingZeroCount(l_窓の曖昧));
            }

            var l_場所 = this.Get_場所(Get_kmer(p_語, p_窓, this._k長), out var l_Is逆);
            if (l_場所 >= 0)
            {
                p_Is信頼 = true;
                return p_窓 + (p_窓 == p_最後の窓 ? 0 : l_Is逆 ? this.Get_続く数_逆(p_語, p_曖昧, p_窓, p_最後の窓 - p_窓, l_場所) : this.Get_続く数_順(p_語, p_曖昧, p_窓, p_最後の窓 - p_窓, l_場所));
            }

            return this._部分表 is null || p_窓 == p_最後の窓 ? p_窓 : Math.Min(p_最後の窓, this.Get_欠けた並びの始まり(p_語, p_窓));
        }

        /// <summary>
        /// 信頼できる k-mer か
        /// </summary>
        /// <param name="p_kmer">右詰めの 2 語</param>
        /// <returns></returns>
        public bool Has信頼((ulong A_上位, ulong A_下位) p_kmer)
        {
            return this.Get_場所(p_kmer, out _) >= 0;
        }

        /// <summary>
        /// 64 塩基ぶんの印
        /// </summary>
        /// <param name="p_印"></param>
        /// <param name="p_位置">最初の塩基</param>
        /// <returns>最初の塩基が最上位</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_64個の印(ReadOnlySpan<ulong> p_印, int p_位置)
        {
            var l_ずらし = p_位置 & 63;
            return (p_印[p_位置 >> 6] << l_ずらし) | ((p_印[(p_位置 >> 6) + 1] >> 1) >> (63 - l_ずらし));
        }

        /// <summary>
        /// 32 塩基ぶんの並び
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置">最初の塩基</param>
        /// <returns>最初の塩基が最上位</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static ulong Get_32塩基(ReadOnlySpan<ulong> p_語, int p_位置)
        {
            var l_ずらし = (p_位置 & 31) << 1;
            return (p_語[p_位置 >> 5] << l_ずらし) | ((p_語[(p_位置 >> 5) + 1] >> 1) >> (63 - l_ずらし));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 位置から始まる k-mer を右詰めで取り出す
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static (ulong A_上位, ulong A_下位) Get_kmer(ReadOnlySpan<ulong> p_語, int p_位置, int p_k長)
        {
            var l_前 = Get_32塩基(p_語, p_位置);
            return p_k長 <= 32 ? (0UL, l_前 >> (64 - (2 * p_k長))) : Get_右詰め(l_前, Get_32塩基(p_語, p_位置 + 32), 128 - (2 * p_k長));
        }

        /// <summary>
        /// 128 bit を 64 未満の桁だけ右へずらす
        /// </summary>
        /// <param name="p_上位"></param>
        /// <param name="p_下位"></param>
        /// <param name="p_桁数"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static (ulong A_上位, ulong A_下位) Get_右詰め(ulong p_上位, ulong p_下位, int p_桁数)
        {
            return (p_上位 >> p_桁数, (p_下位 >> p_桁数) | ((p_上位 << 1) << (63 - p_桁数)));
        }

        /// <summary>
        /// 32 塩基の逆相補
        /// </summary>
        /// <param name="p_値"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_逆相補_32塩基(ulong p_値)
        {
            var l_値 = BinaryPrimitives.ReverseEndianness(~p_値);
            l_値 = ((l_値 >> 4) & 0x0F0F_0F0F_0F0F_0F0FUL) | ((l_値 & 0x0F0F_0F0F_0F0F_0F0FUL) << 4);
            return ((l_値 >> 2) & 0x3333_3333_3333_3333UL) | ((l_値 & 0x3333_3333_3333_3333UL) << 2);
        }

        /// <summary>
        /// 右詰めの k-mer の逆相補
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static (ulong A_上位, ulong A_下位) Get_逆相補((ulong A_上位, ulong A_下位) p_kmer, int p_k長)
        {
            return p_k長 <= 32 ? (0UL, Get_逆相補_32塩基(p_kmer.A_下位) >> (64 - (2 * p_k長))) : Get_右詰め(Get_逆相補_32塩基(p_kmer.A_下位), Get_逆相補_32塩基(p_kmer.A_上位), 128 - (2 * p_k長));
        }

        /// <summary>
        /// k-mer のハッシュ
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong Get_ハッシュ((ulong A_上位, ulong A_下位) p_正規形)
        {
            return ブルームフィルタ.Get_混合(p_正規形.A_下位 ^ BitOperations.RotateLeft(p_正規形.A_上位 * C_上位に掛ける数, 32));
        }

        /// <summary>
        /// 2 つの k-mer の小さい方
        /// </summary>
        /// <param name="p_kmer1"></param>
        /// <param name="p_kmer2"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static (ulong A_上位, ulong A_下位) Get_小さい方((ulong A_上位, ulong A_下位) p_kmer1, (ulong A_上位, ulong A_下位) p_kmer2)
        {
            return p_kmer1.A_上位 < p_kmer2.A_上位 || (p_kmer1.A_上位 == p_kmer2.A_上位 && p_kmer1.A_下位 < p_kmer2.A_下位) ? p_kmer1 : p_kmer2;
        }

        /// <summary>
        /// k-mer が並びのどこから始まるか
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <param name="p_Is逆">並びには逆相補で載っているか</param>
        /// <returns>並びでの最初の塩基の位置、無ければ -1</returns>
        private int Get_場所((ulong A_上位, ulong A_下位) p_kmer, out bool p_Is逆)
        {
            var l_逆相補 = Get_逆相補(p_kmer, this._k長);
            var l_ハッシュ = Get_ハッシュ(Get_小さい方(p_kmer, l_逆相補));
            var l_表 = this._表;
            var l_印 = (uint)l_ハッシュ >> this._位置の桁数;
            for (var l_場所 = (int)Math.BigMul(l_ハッシュ, (ulong)l_表.Length, out _); ; l_場所 = l_場所 + 1 == l_表.Length ? 0 : l_場所 + 1)
            {
                var l_値 = l_表[l_場所];
                if (l_値 == 0U)
                {
                    p_Is逆 = false;
                    return -1;
                }

                if (l_値 >> this._位置の桁数 != l_印)
                {
                    continue;
                }

                var l_位置 = (int)(l_値 & ((1U << this._位置の桁数) - 1U));
                var l_載っている = Get_kmer(this._語, l_位置, this._k長);
                if (l_載っている == p_kmer)
                {
                    p_Is逆 = false;
                    return l_位置;
                }

                if (l_載っている == l_逆相補)
                {
                    p_Is逆 = true;
                    return l_位置;
                }
            }
        }

        /// <summary>
        /// 並びに順の向きで載っている窓のあとに、並びと一致して続く窓の数
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_曖昧"></param>
        /// <param name="p_窓"></param>
        /// <param name="p_上限">これより多くは数えない</param>
        /// <param name="p_場所">窓の最初の塩基の、並びでの位置</param>
        /// <returns></returns>
        private int Get_続く数_順(ReadOnlySpan<ulong> p_語, ReadOnlySpan<ulong> p_曖昧, int p_窓, int p_上限, int p_場所)
        {
            var l_続く数 = 0;
            while (l_続く数 < p_上限)
            {
                var l_リードの位置 = p_窓 + this._k長 + l_続く数;
                var l_並びの位置 = p_場所 + this._k長 + l_続く数;
                var l_一致 = BitOperations.LeadingZeroCount(Get_32塩基(p_語, l_リードの位置) ^ Get_32塩基(this._語, l_並びの位置)) >> 1;
                var l_切れ目 = BitOperations.LeadingZeroCount(Get_64個の印(this._区切り, l_並びの位置) | Get_64個の印(p_曖昧, l_リードの位置));
                var l_進む数 = Math.Min(l_一致, l_切れ目);
                l_続く数 += l_進む数;
                if (l_進む数 < 32)
                {
                    break;
                }
            }

            return Math.Min(l_続く数, p_上限);
        }

        /// <summary>
        /// 並びに逆相補で載っている窓のあとに、並びと一致して続く窓の数
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_曖昧"></param>
        /// <param name="p_窓"></param>
        /// <param name="p_上限">これより多くは数えない</param>
        /// <param name="p_場所">窓の最後の塩基の、並びでの位置</param>
        /// <returns></returns>
        private int Get_続く数_逆(ReadOnlySpan<ulong> p_語, ReadOnlySpan<ulong> p_曖昧, int p_窓, int p_上限, int p_場所)
        {
            var l_続く数 = 0;
            while (l_続く数 < p_上限)
            {
                var l_リードの位置 = p_窓 + this._k長 + l_続く数;
                var l_並びの終わり = p_場所 - l_続く数;
                var l_一致 = BitOperations.LeadingZeroCount(Get_32塩基(p_語, l_リードの位置) ^ Get_逆相補_32塩基(Get_32塩基(this._語, l_並びの終わり - 32))) >> 1;
                var l_並びの切れ目 = BitOperations.TrailingZeroCount(Get_64個の印(this._区切り, l_並びの終わり - 63));
                var l_曖昧までの数 = BitOperations.LeadingZeroCount(Get_64個の印(p_曖昧, l_リードの位置));
                var l_進む数 = Math.Min(l_一致, Math.Min(l_並びの切れ目, l_曖昧までの数));
                l_続く数 += l_進む数;
                if (l_進む数 < 32)
                {
                    break;
                }
            }

            return Math.Min(l_続く数, p_上限);
        }

        /// <summary>
        /// 信頼できない窓の中で、信頼できる k-mer のどれにも無い短い並びを後ろから探す (それを含む窓は、どれも信頼できない)
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_窓">曖昧塩基を含まない窓</param>
        /// <returns>見つけた短い並びの始まり、無ければ p_窓</returns>
        private int Get_欠けた並びの始まり(ReadOnlySpan<ulong> p_語, int p_窓)
        {
            var l_最後の始まり = p_窓 + this._k長 - C_部分長;
            for (var l_始まり = l_最後の始まり; l_始まり >= p_窓; l_始まり -= C_部分長)
            {
                if (this.Has並び(p_語, l_始まり))
                {
                    continue;
                }

                var l_ある始まり = Math.Min(l_始まり + C_部分長, l_最後の始まり + 1);
                while (l_ある始まり - l_始まり > 1)
                {
                    var l_中 = (l_始まり + l_ある始まり) >> 1;
                    if (this.Has並び(p_語, l_中))
                    {
                        l_ある始まり = l_中;
                    }
                    else
                    {
                        l_始まり = l_中;
                    }
                }

                return l_始まり;
            }

            return p_窓;
        }

        /// <summary>
        /// 位置から始まる短い並びが、信頼できる k-mer のどれかにあるか
        /// </summary>
        /// <param name="p_語"></param>
        /// <param name="p_位置"></param>
        /// <returns></returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private bool Has並び(ReadOnlySpan<ulong> p_語, int p_位置)
        {
            return this._部分表!.Has並び((uint)(Get_32塩基(p_語, p_位置) >> (64 - (2 * C_部分長))));
        }

        /// <summary>
        /// 並びの範囲にある k-mer の場所を表に入れる
        /// </summary>
        /// <param name="p_開始"></param>
        /// <param name="p_長さ"></param>
        private void V_登録_範囲(int p_開始, int p_長さ)
        {
            for (var l_位置 = p_開始; l_位置 <= p_開始 + p_長さ - this._k長; l_位置++)
            {
                var l_kmer = Get_kmer(this._語, l_位置, this._k長);
                var l_ハッシュ = Get_ハッシュ(Get_小さい方(l_kmer, Get_逆相補(l_kmer, this._k長)));
                V_入れる(this._表, l_ハッシュ, (uint)l_位置, this._位置の桁数);
            }
        }

        /// <summary>
        /// 値を表の空いている場所に入れる (ほかのスレッドと同時に入れてよい)
        /// </summary>
        /// <param name="p_表"></param>
        /// <param name="p_ハッシュ"></param>
        /// <param name="p_値">1 以上</param>
        /// <param name="p_値の桁数"></param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static void V_入れる(uint[] p_表, ulong p_ハッシュ, uint p_値, int p_値の桁数)
        {
            var l_入れる値 = p_値 | ((uint)p_ハッシュ >> p_値の桁数 << p_値の桁数);
            var l_場所 = (int)Math.BigMul(p_ハッシュ, (ulong)p_表.Length, out _);
            while (p_表[l_場所] != 0U || Interlocked.CompareExchange(ref p_表[l_場所], l_入れる値, 0U) != 0U)
            {
                l_場所 = l_場所 + 1 == p_表.Length ? 0 : l_場所 + 1;
            }
        }

        /// <summary>
        /// k-mer をどれも 1 回ずつ通る道に分け、道ごとの塩基を並べる
        /// </summary>
        /// <param name="p_正規形群"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_スレッド数"></param>
        /// <returns>スレッドごとの、塩基の 2 bit 値と、道ごとの長さ</returns>
        private static List<(List<byte> A_塩基群, List<int> A_長さ群)> Get_繋いだ並び群(UInt128[] p_正規形群, int p_k長, int p_スレッド数)
        {
            List<(List<byte> A_塩基群, List<int> A_長さ群)> l_並び群 = [];
            if (p_正規形群.Length == 0)
            {
                return l_並び群;
            }

            var l_探し = new kmerの道探し(p_正規形群, p_k長, p_スレッド数);
            _ = Parallel.ForEach(Partitioner.Create(0, p_正規形群.Length, C_一度に受け持つ起点の数), new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, static () => (A_塩基群: new List<byte>(), A_長さ群: new List<int>()), (l_範囲, _, l_並び) =>
            {
                for (var l_番号 = l_範囲.Item1; l_番号 < l_範囲.Item2; l_番号++)
                {
                    l_探し.V_辿る(l_番号, l_並び.A_塩基群, l_並び.A_長さ群);
                }

                return l_並び;
            }, l_並び =>
            {
                lock (l_並び群)
                {
                    l_並び群.Add(l_並び);
                }
            });
            return l_並び群;
        }

        #endregion

        #region 内部クラス

        /// <summary>
        /// 信頼できる k-mer を、隣どうし繋がる限り辿る
        /// </summary>
        private sealed class kmerの道探し
        {
            #region 内部変数

            /// <summary>
            /// k-mer の正規形
            /// </summary>
            private readonly UInt128[] _正規形群;

            /// <summary>
            /// k 長
            /// </summary>
            private readonly int _k長;

            /// <summary>
            /// 使う桁 (上位と下位)
            /// </summary>
            private readonly (ulong A_上位, ulong A_下位) _マスク;

            /// <summary>
            /// 正規形のハッシュから、番号に 1 を足した値を引く表 (上位にハッシュの一部)
            /// </summary>
            private readonly uint[] _表;

            /// <summary>
            /// 表の値のうち、番号に使う桁の数
            /// </summary>
            private readonly int _番号の桁数;

            /// <summary>
            /// 並べた k-mer の印
            /// </summary>
            private readonly uint[] _並べた印;

            #endregion

            #region コンストラクタ

            /// <summary>
            /// 番号を引く表を作る
            /// </summary>
            /// <param name="p_正規形群"></param>
            /// <param name="p_k長"></param>
            /// <param name="p_スレッド数"></param>
            public kmerの道探し(UInt128[] p_正規形群, int p_k長, int p_スレッド数)
            {
                this._正規形群 = p_正規形群;
                this._k長 = p_k長;
                this._マスク = p_k長 <= 32 ? (0UL, ulong.MaxValue >> (64 - (2 * p_k長))) : (ulong.MaxValue >> (128 - (2 * p_k長)), ulong.MaxValue);
                this._番号の桁数 = BitOperations.Log2((uint)p_正規形群.Length) + 1;
                this._表 = new uint[Math.Max(16L, (long)(p_正規形群.Length * C_1件あたりの場所の数))];
                this._並べた印 = new uint[(p_正規形群.Length >> 5) + 1];
                _ = Parallel.ForEach(Partitioner.Create(0, p_正規形群.Length), new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, x =>
                {
                    for (var l_番号 = x.Item1; l_番号 < x.Item2; l_番号++)
                    {
                        V_入れる(this._表, Get_ハッシュ(this.Get_正規形(l_番号)), (uint)l_番号 + 1U, this._番号の桁数);
                    }
                });
            }

            #endregion

            #region 公開メソッド

            /// <summary>
            /// まだ並べていない k-mer から両側へ辿り、通った塩基を並べる
            /// </summary>
            /// <param name="p_番号">起点の k-mer の番号</param>
            /// <param name="p_塩基群">塩基の 2 bit 値を足す先</param>
            /// <param name="p_長さ群">道の長さを足す先</param>
            public void V_辿る(int p_番号, List<byte> p_塩基群, List<int> p_長さ群)
            {
                if (!this.Is成功_印を付ける(p_番号))
                {
                    return;
                }

                var l_始まり = p_塩基群.Count;
                var l_起点 = this.Get_正規形(p_番号);
                var l_起点の逆 = Get_逆相補(l_起点, this._k長);
                this.V_伸ばす(l_起点の逆, l_起点, p_塩基群);
                var l_左 = CollectionsMarshal.AsSpan(p_塩基群)[l_始まり..];
                l_左.Reverse();
                foreach (ref var l_塩基 in l_左)
                {
                    l_塩基 ^= 3;
                }

                for (var l_位置 = this._k長 - 1; l_位置 >= 0; l_位置--)
                {
                    p_塩基群.Add((byte)((l_位置 >= 32 ? l_起点.A_上位 >> (2 * (l_位置 - 32)) : l_起点.A_下位 >> (2 * l_位置)) & 3UL));
                }

                this.V_伸ばす(l_起点, l_起点の逆, p_塩基群);
                p_長さ群.Add(p_塩基群.Count - l_始まり);
            }

            #endregion

            #region 内部メソッド

            /// <summary>
            /// 番号の k-mer の正規形
            /// </summary>
            /// <param name="p_番号"></param>
            /// <returns></returns>
            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            private (ulong A_上位, ulong A_下位) Get_正規形(int p_番号)
            {
                var l_値 = this._正規形群[p_番号];
                return ((ulong)(l_値 >> 64), (ulong)l_値);
            }

            /// <summary>
            /// 並べた印を付ける
            /// </summary>
            /// <param name="p_番号"></param>
            /// <returns>まだ付いていなければ true</returns>
            private bool Is成功_印を付ける(int p_番号)
            {
                var l_ビット = 1U << (p_番号 & 31);
                ref var l_r_印 = ref this._並べた印[p_番号 >> 5];
                return (Volatile.Read(ref l_r_印) & l_ビット) == 0U && (Interlocked.Or(ref l_r_印, l_ビット) & l_ビット) == 0U;
            }

            /// <summary>
            /// 続く k-mer がある限り後ろへ辿り、足した塩基を並べる
            /// </summary>
            /// <param name="p_順"></param>
            /// <param name="p_逆">p_順 の逆相補</param>
            /// <param name="p_塩基群"></param>
            private void V_伸ばす((ulong A_上位, ulong A_下位) p_順, (ulong A_上位, ulong A_下位) p_逆, List<byte> p_塩基群)
            {
                var l_先頭の桁 = 2 * ((this._k長 - 1) & 31);
                var l_Is先頭が上位 = this._k長 > 32;
                Span<(ulong A_上位, ulong A_下位)> l_候補群 = stackalloc (ulong A_上位, ulong A_下位)[4];
                Span<ulong> l_ハッシュ群 = stackalloc ulong[4];
                Span<uint> l_初めの値群 = stackalloc uint[4];
                while (true)
                {
                    var l_順 = (A_上位: ((p_順.A_上位 << 2) | (p_順.A_下位 >> 62)) & this._マスク.A_上位, A_下位: (p_順.A_下位 << 2) & this._マスク.A_下位);
                    var l_逆 = (A_上位: p_逆.A_上位 >> 2, A_下位: (p_逆.A_下位 >> 2) | (p_逆.A_上位 << 62));
                    for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
                    {
                        var l_値 = (ulong)(uint)l_塩基;
                        var l_足す = (3UL - l_値) << l_先頭の桁;
                        l_候補群[l_塩基] = Get_小さい方((l_順.A_上位, l_順.A_下位 | l_値), l_Is先頭が上位 ? (l_逆.A_上位 | l_足す, l_逆.A_下位) : (l_逆.A_上位, l_逆.A_下位 | l_足す));
                        l_ハッシュ群[l_塩基] = Get_ハッシュ(l_候補群[l_塩基]);
                        l_初めの値群[l_塩基] = this._表[(int)Math.BigMul(l_ハッシュ群[l_塩基], (ulong)this._表.Length, out _)];
                    }

                    var l_次の塩基 = 0;
                    while (l_次の塩基 < 4 && (l_初めの値群[l_次の塩基] == 0U || this.Get_番号(l_候補群[l_次の塩基], l_ハッシュ群[l_次の塩基]) is not (>= 0 and var l_番号) || !this.Is成功_印を付ける(l_番号)))
                    {
                        l_次の塩基++;
                    }

                    if (l_次の塩基 == 4)
                    {
                        return;
                    }

                    var l_次の値 = (ulong)(uint)l_次の塩基;
                    var l_足した = (3UL - l_次の値) << l_先頭の桁;
                    p_順 = (l_順.A_上位, l_順.A_下位 | l_次の値);
                    p_逆 = l_Is先頭が上位 ? (l_逆.A_上位 | l_足した, l_逆.A_下位) : (l_逆.A_上位, l_逆.A_下位 | l_足した);
                    p_塩基群.Add((byte)l_次の塩基);
                }
            }

            /// <summary>
            /// 正規形の番号
            /// </summary>
            /// <param name="p_正規形"></param>
            /// <param name="p_ハッシュ"></param>
            /// <returns>無ければ -1</returns>
            private int Get_番号((ulong A_上位, ulong A_下位) p_正規形, ulong p_ハッシュ)
            {
                var l_印 = (uint)p_ハッシュ >> this._番号の桁数;
                for (var l_場所 = (int)Math.BigMul(p_ハッシュ, (ulong)this._表.Length, out _); ; l_場所 = l_場所 + 1 == this._表.Length ? 0 : l_場所 + 1)
                {
                    var l_値 = this._表[l_場所];
                    if (l_値 == 0U)
                    {
                        return -1;
                    }

                    if (l_値 >> this._番号の桁数 == l_印)
                    {
                        var l_番号 = (int)(l_値 & ((1U << this._番号の桁数) - 1U)) - 1;
                        if (this.Get_正規形(l_番号) == p_正規形)
                        {
                            return l_番号;
                        }
                    }
                }
            }

            #endregion
        }

        #endregion
    }
}
