using Tsumiki.Commons;

namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// k-mer をパックした固定長キー
    /// </summary>
    internal readonly struct KmerKey : IEquatable<KmerKey>
    {
        #region 定数

        /// <summary>
        /// ハッシュの初めの値 (長さと混ぜる)
        /// </summary>
        internal const ulong C_ハッシュの初期値 = 1_469_598_103_934_665_603UL;

        /// <summary>
        /// ハッシュに語を混ぜるたびに掛ける数
        /// </summary>
        internal const ulong C_ハッシュの乗数 = 1_099_511_628_211UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 作成時の塩基数
        /// </summary>
        private readonly int _長さ;

        /// <summary>
        /// 先頭の 32 塩基
        /// </summary>
        private readonly ulong _先頭語;

        /// <summary>
        /// 続く 32 塩基
        /// </summary>
        private readonly ulong _後半語;

        /// <summary>
        /// 64 塩基を超える場合のパック済みデータ
        /// </summary>
        private readonly ulong[]? _長いパック済みデータ;

        #endregion

        #region プロパティ

        /// <summary>
        /// k-mer の長さ
        /// </summary>
        internal int A_長さ => this._長さ;

        /// <summary>
        /// パック済みデータ
        /// </summary>
        public ulong[] A_パック済みデータ => this._長いパック済みデータ ?? (this._長さ <= 32 ? [this._先頭語] : [this._先頭語, this._後半語]);

        #endregion

        #region コンストラクタ

        /// <summary>
        /// char の k-mer 文字列からパック済みデータを構築する
        /// </summary>
        /// <param name="p_kmer">パックする k-mer 文字列</param>
        public KmerKey(ReadOnlySpan<char> p_kmer)
        {
            this._長さ = p_kmer.Length;
            this._先頭語 = 0UL;
            this._後半語 = 0UL;
            this._長いパック済みデータ = p_kmer.Length > 64 ? new ulong[(p_kmer.Length + 31) >> 5] : null;
            for (var l_kmerの位置 = 0; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                var l_要素位置 = l_kmerの位置 >> 5;
                var l_シフト量 = (31 ^ (l_kmerの位置 & 31)) << 1;
                var l_値 = Util.Get_塩基ID(p_kmer[l_kmerの位置]) - 1UL;
                if (this._長いパック済みデータ is not null)
                {
                    this._長いパック済みデータ[l_要素位置] |= l_値 << l_シフト量;
                }
                else if (l_要素位置 == 0)
                {
                    this._先頭語 |= l_値 << l_シフト量;
                }
                else
                {
                    this._後半語 |= l_値 << l_シフト量;
                }
            }
        }

        /// <summary>
        /// 塩基 ID (1=A,2=C,3=G,4=T) のバイト列から直接構築する版
        /// </summary>
        /// <param name="p_kmer">パックする塩基 ID 列</param>
        public KmerKey(ReadOnlySpan<byte> p_kmer)
        {
            this._長さ = p_kmer.Length;
            this._先頭語 = 0UL;
            this._後半語 = 0UL;
            this._長いパック済みデータ = p_kmer.Length > 64 ? new ulong[(p_kmer.Length + 31) >> 5] : null;
            for (var l_kmerの位置 = 0; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                var l_要素位置 = l_kmerの位置 >> 5;
                var l_シフト量 = (31 ^ (l_kmerの位置 & 31)) << 1;
                var l_値 = p_kmer[l_kmerの位置] - 1UL;
                if (this._長いパック済みデータ is not null)
                {
                    this._長いパック済みデータ[l_要素位置] |= l_値 << l_シフト量;
                }
                else if (l_要素位置 == 0)
                {
                    this._先頭語 |= l_値 << l_シフト量;
                }
                else
                {
                    this._後半語 |= l_値 << l_シフト量;
                }
            }
        }

        /// <summary>
        /// 詰め済みの語をそのまま持つ
        /// </summary>
        /// <param name="p_長さ">塩基数</param>
        /// <param name="p_パック済みデータ">塩基を先頭から 2 bit ずつ上位側へ詰めた語、複製せずに参照する</param>
        public KmerKey(int p_長さ, ulong[] p_パック済みデータ)
        {
            this._長さ = p_長さ;
            this._長いパック済みデータ = p_長さ > 64 ? p_パック済みデータ : null;
            this._先頭語 = p_長さ > 64 ? 0UL : p_パック済みデータ[0];
            this._後半語 = p_長さ is > 32 and <= 64 ? p_パック済みデータ[1] : 0UL;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 詰め済みの語を複製した、元の作業領域から切り離されたキー
        /// </summary>
        /// <returns></returns>
        public KmerKey Get_複製()
        {
            return this._長いパック済みデータ is null ? this : new KmerKey(this._長さ, (ulong[])this._長いパック済みデータ.Clone());
        }

        /// <summary>
        /// この k-mer とその逆相補のうち、パック済みデータを辞書式順序で比較して小さい方を返す
        /// </summary>
        /// <returns></returns>
        public KmerKey Get_正規形()
        {
            var l_逆相補 = this.Get_逆相補();
            return Get_比較結果(this, l_逆相補) <= 0 ? this : l_逆相補;
        }

        /// <summary>
        /// 塩基 ID 列から、逆相補と比べた正規形を直接作る (逆相補を組み立てずに向きを決める)
        /// </summary>
        /// <param name="p_kmer">塩基 ID (1=A,2=C,3=G,4=T) の列</param>
        /// <returns>正規形</returns>
        public static KmerKey Get_正規形(ReadOnlySpan<byte> p_kmer)
        {
            var l_長さ = p_kmer.Length;
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                var l_順 = p_kmer[l_位置];
                var l_逆 = (byte)(5 - p_kmer[l_長さ - 1 - l_位置]);
                if (l_順 == l_逆)
                {
                    continue;
                }

                if (l_順 < l_逆)
                {
                    return new KmerKey(p_kmer);
                }

                var l_逆相補 = l_長さ <= 256 ? stackalloc byte[l_長さ] : new byte[l_長さ];
                for (var l_内側の位置 = 0; l_内側の位置 < l_長さ; l_内側の位置++)
                {
                    l_逆相補[l_内側の位置] = (byte)(5 - p_kmer[l_長さ - 1 - l_内側の位置]);
                }

                return new KmerKey(l_逆相補);
            }

            return new KmerKey(p_kmer);
        }

        /// <summary>
        /// 塩基 ID 列へデコードしてから逆相補を取り、再エンコードする
        /// </summary>
        /// <returns></returns>
        public KmerKey Get_逆相補()
        {
            var l_逆相補 = this._長さ <= 128 ? stackalloc byte[this._長さ] : new byte[this._長さ];
            for (var l_位置 = 0; l_位置 < this._長さ; l_位置++)
            {
                l_逆相補[this._長さ - 1 - l_位置] = Util.Get_相補塩基ID(this.Get_塩基ID(l_位置));
            }

            return new KmerKey(l_逆相補);
        }

        /// <summary>
        /// パック済みデータを、塩基 ID (1=A,2=C,3=G,4=T) のバイト列へデコードする
        /// </summary>
        /// <param name="p_長さ">元の k-mer 長 (コンストラクタに渡した長さ)</param>
        /// <returns></returns>
        public byte[] Get_塩基列(int p_長さ)
        {
            if (p_長さ < 0 || p_長さ > this._長さ)
            {
                throw new ArgumentOutOfRangeException(nameof(p_長さ));
            }

            var l_塩基列 = new byte[p_長さ];
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                l_塩基列[l_位置] = this.Get_塩基ID(l_位置);
            }

            return l_塩基列;
        }

        /// <summary>
        /// 同じ k-mer か
        /// </summary>
        /// <param name="p_比較対象">比べる k-mer</param>
        /// <returns>同じなら true</returns>
        public bool Equals(KmerKey p_比較対象)
        {
            if (this._長さ != p_比較対象._長さ)
            {
                return false;
            }

            return this._長いパック済みデータ is { } l_左 && p_比較対象._長いパック済みデータ is { } l_右
                ? l_左.AsSpan(0, (this._長さ + 31) >> 5).SequenceEqual(l_右.AsSpan(0, (this._長さ + 31) >> 5))
                : this._先頭語 == p_比較対象._先頭語 && this._後半語 == p_比較対象._後半語;
        }

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) 同じ k-mer か
        /// </summary>
        /// <param name="p_対象">比べる対象</param>
        /// <returns></returns>
        public override bool Equals(object? p_対象)
        {
            return p_対象 is KmerKey l_比較対象 && this.Equals(l_比較対象);
        }

        /// <summary>
        /// (オーバーライド) ハッシュ値を返す
        /// </summary>
        /// <returns></returns>
        public override int GetHashCode()
        {
            var l_ハッシュ = C_ハッシュの初期値 ^ (ulong)this._長さ;
            if (this._長いパック済みデータ is { } l_語群)
            {
                foreach (var l_語 in l_語群.AsSpan(0, (this._長さ + 31) >> 5))
                {
                    l_ハッシュ ^= l_語;
                    l_ハッシュ *= C_ハッシュの乗数;
                }

                return Get_畳んだハッシュ(l_ハッシュ);
            }

            var l_語数 = (this._長さ + 31) >> 5;
            for (var l_語 = 0; l_語 < l_語数; l_語++)
            {
                l_ハッシュ ^= this.Get_語(l_語);
                l_ハッシュ *= C_ハッシュの乗数;
            }

            return Get_畳んだハッシュ(l_ハッシュ);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// パック済みデータを辞書式順序で比べる
        /// </summary>
        /// <param name="p_左">比べるパック済みデータ</param>
        /// <param name="p_右">比べるパック済みデータ</param>
        /// <returns>左が小さければ -1、大きければ 1、等しければ 0</returns>
        private static int Get_比較結果(KmerKey p_左, KmerKey p_右)
        {
            var l_語数 = (p_左._長さ + 31) >> 5;
            for (var l_語 = 0; l_語 < l_語数; l_語++)
            {
                var l_左語 = p_左.Get_語(l_語);
                var l_右語 = p_右.Get_語(l_語);
                if (l_左語 != l_右語)
                {
                    return l_左語 < l_右語 ? -1 : 1;
                }
            }

            return 0;
        }

        /// <summary>
        /// 64 ビットのハッシュを、GetHashCode の 32 ビットに畳む
        /// </summary>
        /// <param name="p_ハッシュ">語を混ぜ終えたハッシュ</param>
        /// <returns>畳んだハッシュ</returns>
        internal static int Get_畳んだハッシュ(ulong p_ハッシュ)
        {
            return (int)(p_ハッシュ ^ (p_ハッシュ >> 32));
        }

        /// <summary>
        /// 指定位置のパック済み語を返す
        /// </summary>
        /// <param name="p_位置">語の位置</param>
        /// <returns>パック済み語</returns>
        internal ulong Get_語(int p_位置)
        {
            return this._長いパック済みデータ is not null ? this._長いパック済みデータ[p_位置] : p_位置 == 0 ? this._先頭語 : this._後半語;
        }

        /// <summary>
        /// 指定位置の塩基 ID を返す
        /// </summary>
        /// <param name="p_位置">塩基の位置</param>
        /// <returns>塩基 ID</returns>
        private byte Get_塩基ID(int p_位置)
        {
            var l_シフト量 = (31 ^ (p_位置 & 31)) << 1;
            return (byte)(((this.Get_語(p_位置 >> 5) >> l_シフト量) & 0x3UL) + 1UL);
        }

        #endregion
    }
}
