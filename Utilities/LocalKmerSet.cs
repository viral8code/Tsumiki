using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 局所アセンブリ用の、ディスクを使わないインメモリの k-mer 集合<br/>
    /// 同じ場所を読んだリードを何百本も入れるので、初めに出た配列と位置を覚えておき、その先が一致する間は 1 つずつ引かずに飛ばす
    /// </summary>
    /// <param name="p_k長">k 長</param>
    internal sealed class LocalKmerSet(int p_k長) : IKmerLookup
    {
        #region 定数

        /// <summary>
        /// 表の値のうち、配列の番号 + 1 を置く桁 (その下は、始まる位置の 2 倍と、配列の向きが正規形なら 1)
        /// </summary>
        private const int C_配列の番号の桁 = 32;

        #endregion

        #region 内部変数

        /// <summary>
        /// 正規形の k-mer (先頭の塩基を上位にした語の並び) を鍵に、初めに出た場所を値に持つ表 (配列から入れたのでなければ 0)
        /// </summary>
        private readonly 信頼kmer表 _表 = new((p_k長 + 塩基の詰め込み.C_語の塩基数 - 1) / 塩基の詰め込み.C_語の塩基数, 0L);

        /// <summary>
        /// 新しい k-mer を入れた配列と、その逆相補 (使うまで null)
        /// </summary>
        private readonly List<(string A_順, string? A_逆)> _配列群 = [];

        /// <summary>
        /// 登録中の配列を詰めたもの
        /// </summary>
        private readonly 両向きに詰めた配列 _詰めた配列 = new();

        #endregion

        #region プロパティ

        /// <summary>
        /// k-mer の種類数
        /// </summary>
        public int A_種類数 => this._表.Count;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer を 1 件登録する
        /// </summary>
        /// <param name="p_kmer"></param>
        public void V_登録(ReadOnlySpan<byte> p_kmer)
        {
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            V_書く_鍵(p_kmer, l_鍵);
            _ = this._表.Is成功_追加(l_鍵, 0UL);
        }

        /// <summary>
        /// 配列の、曖昧塩基を含まない k-mer をすべて覚える
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        public void V_登録_配列(string p_配列)
        {
            if (塩基の詰め込み.Is詰められる(p_配列))
            {
                this.V_登録_区間(p_配列);
                return;
            }

            for (var (l_開始, l_長さ) = 塩基の詰め込み.Get_詰められる範囲(p_配列, 0); l_長さ > 0; (l_開始, l_長さ) = 塩基の詰め込み.Get_詰められる範囲(p_配列, l_開始 + l_長さ))
            {
                this.V_登録_区間(p_配列.Substring(l_開始, l_長さ));
            }
        }

        /// <summary>
        /// 入れた順の、正規形の k-mer (先頭の塩基を上位にした語の並び)
        /// </summary>
        /// <param name="p_番号">種類数未満の番号</param>
        /// <returns></returns>
        public ReadOnlySpan<ulong> Get_鍵(int p_番号)
        {
            return this._表.Get_鍵(p_番号);
        }

        /// <summary>
        /// kmer (順鎖・逆鎖いずれの向きでもよい) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public bool Haskmer(Span<byte> p_kmer)
        {
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            V_書く_鍵(p_kmer, l_鍵);
            return this._表.Get_番号(l_鍵) != 信頼kmer表.C_無し;
        }

        /// <summary>
        /// 正規形の右詰めパック値 (k &lt;= 128) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns></returns>
        public bool Haskmer_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            V_書く_鍵(p_上位, p_下位, p_k長, l_鍵);
            return this._表.Get_番号(l_鍵) != 信頼kmer表.C_無し;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基 ID 列の正規形を、表の鍵の並びで書く
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <param name="p_書く先">k-mer の語数の長さ</param>
        private static void V_書く_鍵(ReadOnlySpan<byte> p_kmer, Span<ulong> p_書く先)
        {
            if (p_kmer.Length > TrustedKmerIndex.C_パック値のk上限)
            {
                KmerKey.Get_正規形(p_kmer).A_パック済みデータ.CopyTo(p_書く先);
                return;
            }

            var (l_上位, l_下位) = TrustedKmerIndex.Get_正規形_値(p_kmer);
            V_書く_鍵(l_上位, l_下位, p_kmer.Length, p_書く先);
        }

        /// <summary>
        /// 右詰めのパック値を、先頭の塩基が最上位に来るように左へ寄せて書く
        /// </summary>
        /// <param name="p_上位">128 bit を超える側</param>
        /// <param name="p_下位"></param>
        /// <param name="p_長さ">k 長 (128 以下)</param>
        /// <param name="p_書く先">k-mer の語数の長さ</param>
        private static void V_書く_鍵(UInt128 p_上位, UInt128 p_下位, int p_長さ, Span<ulong> p_書く先)
        {
            信頼kmer表.V_書く_鍵(p_上位, p_下位, p_書く先);
            var l_ずれ = 2 * ((p_書く先.Length * 塩基の詰め込み.C_語の塩基数) - p_長さ);
            for (var l_語 = 0; l_語 < p_書く先.Length; l_語++)
            {
                p_書く先[l_語] = (p_書く先[l_語] << l_ずれ) | (l_語 + 1 < p_書く先.Length ? p_書く先[l_語 + 1] >> 1 >> (63 - l_ずれ) : 0UL);
            }
        }

        /// <summary>
        /// A・C・G・T だけの配列の k-mer を登録する
        /// </summary>
        /// <param name="p_配列">A・C・G・T だけの配列</param>
        private void V_登録_区間(string p_配列)
        {
            if (p_配列.Length < p_k長)
            {
                return;
            }

            this._詰めた配列.V_詰める(p_配列);
            this._配列群.Add((p_配列, null));
            var l_前の種類数 = this._表.Count;
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            for (var l_位置 = 0; l_位置 + p_k長 <= p_配列.Length; l_位置++)
            {
                var l_Is順 = this._詰めた配列.Is順が正規_書く(l_位置, p_k長, l_鍵);
                var l_番号 = this._表.Get_番号(l_鍵);
                if (l_番号 == 信頼kmer表.C_無し)
                {
                    _ = this._表.Is成功_追加(l_鍵, ((ulong)this._配列群.Count << C_配列の番号の桁) | ((ulong)l_位置 << 1) | (l_Is順 ? 1UL : 0UL));
                    continue;
                }

                l_位置 += this.Get_飛ばせる数(this._表.Get_値の参照(l_番号), l_Is順, p_配列.AsSpan(l_位置 + p_k長));
            }

            if (this._表.Count == l_前の種類数)
            {
                this._配列群.RemoveAt(this._配列群.Count - 1);
            }
        }

        /// <summary>
        /// 初めに出た場所から先と塩基が一致し、すでに集合にあると分かる k-mer の数
        /// </summary>
        /// <param name="p_値">表の値</param>
        /// <param name="p_Is順">今の配列の向きが正規形か</param>
        /// <param name="p_続き">今の k-mer の次からの塩基</param>
        /// <returns></returns>
        private int Get_飛ばせる数(ulong p_値, bool p_Is順, ReadOnlySpan<char> p_続き)
        {
            var l_配列の番号 = (int)(p_値 >> C_配列の番号の桁) - 1;
            if (l_配列の番号 < 0)
            {
                return 0;
            }

            var l_位置 = (int)((uint)p_値 >> 1);
            var (l_順, l_逆) = this._配列群[l_配列の番号];
            if ((p_値 & 1UL) != 0UL == p_Is順)
            {
                return p_続き.CommonPrefixLength(l_順.AsSpan(l_位置 + p_k長));
            }

            if (l_逆 is null)
            {
                l_逆 = Util.V_逆相補(l_順);
                this._配列群[l_配列の番号] = (l_順, l_逆);
            }

            return p_続き.CommonPrefixLength(l_逆.AsSpan(l_順.Length - l_位置));
        }

        #endregion
    }
}
