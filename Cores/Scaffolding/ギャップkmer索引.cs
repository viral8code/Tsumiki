using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列の k-mer (正準形) から、その k-mer を端に持つギャップの番号を引く索引 (キーごとに一覧を持たず、ギャップが 1 つならその番号を値に持つ)
    /// </summary>
    internal sealed class ギャップkmer索引
    {
        #region 定数

        /// <summary>
        /// 1 語に収まる k 長の上限 (これ以下は 1 語目だけをキーにする)
        /// </summary>
        private const int C_1語のk長の上限 = 32;

        /// <summary>
        /// 鍵の語数の上限
        /// </summary>
        private const int C_鍵の語数の上限 = 2;

        /// <summary>
        /// リードの k-mer を引くとき、まとめて引く件数
        /// </summary>
        private const int C_まとめて引く件数 = 128;

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 鍵から、ギャップの番号 (0 以上) か一覧の番号のビット反転 (負) を引く表<br/>
        /// 鍵は、k が 32 以下なら 1 語、それより長ければ 128 bit に詰めるか混ぜた値の 2 語
        /// </summary>
        private readonly 信頼kmer表 _表;

        /// <summary>
        /// ギャップが 2 つ以上あるキーの番号の一覧 (値はこの番号のビット反転)
        /// </summary>
        private readonly List<List<int>> _複数の一覧 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 登録したキーの数
        /// </summary>
        public int A_キー数 => this._表.Count;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の索引を作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        public ギャップkmer索引(int p_k長)
        {
            this._k長 = p_k長;
            this._表 = new 信頼kmer表(p_k長 <= C_1語のk長の上限 ? 1 : C_鍵の語数の上限, 0L);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列の k-mer を、どのギャップの端かと一緒に登録する (同じキーに同じギャップは 1 回だけ、番号は入れた順)
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        public void V_登録_配列(string p_配列, int p_ギャップ番号)
        {
            var l_集合 = new LocalKmerSet(this._k長);
            l_集合.V_登録_配列(p_配列);
            this.V_登録_集合(l_集合, p_ギャップ番号);
        }

        /// <summary>
        /// 集合の k-mer を、どのギャップの端かと一緒に登録する (同じキーに同じギャップは 1 回だけ、番号は入れた順)
        /// </summary>
        /// <param name="p_集合">同じ k の集合</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        public void V_登録_集合(LocalKmerSet p_集合, int p_ギャップ番号)
        {
            for (var l_番号 = 0; l_番号 < p_集合.A_種類数; l_番号++)
            {
                this.V_登録(p_集合.Get_鍵(l_番号), p_ギャップ番号);
            }
        }

        /// <summary>
        /// リードの k-mer が端に当たるギャップの番号を、見つけた順に返す (登録の途中で呼ばないこと)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns>当たったギャップの番号、無ければ null</returns>
        public HashSet<int>? Get_一致するギャップ(string p_リード)
        {
            HashSet<int>? l_見つかった = null;
            var l_語数 = this._表.A_語数;
            Span<ulong> l_鍵群 = stackalloc ulong[C_まとめて引く件数 * C_鍵の語数の上限];
            Span<int> l_番号群 = stackalloc int[C_まとめて引く件数];
            var l_溜めた数 = 0;
            Span<ulong> l_正規形 = stackalloc ulong[(this._k長 + 塩基の詰め込み.C_語の塩基数 - 1) / 塩基の詰め込み.C_語の塩基数];
            var l_詰めた配列 = new 両向きに詰めた配列();
            for (var (l_開始, l_長さ) = 塩基の詰め込み.Get_詰められる範囲(p_リード, 0); l_長さ > 0; (l_開始, l_長さ) = 塩基の詰め込み.Get_詰められる範囲(p_リード, l_開始 + l_長さ))
            {
                if (l_長さ < this._k長)
                {
                    continue;
                }

                l_詰めた配列.V_詰める(p_リード.AsSpan(l_開始, l_長さ));
                for (var l_位置 = 0; l_位置 + this._k長 <= l_長さ; l_位置++)
                {
                    _ = l_詰めた配列.Is順が正規_書く(l_位置, this._k長, l_正規形);
                    V_書く_鍵(l_正規形, l_鍵群.Slice(l_溜めた数++ * l_語数, l_語数));
                    if (l_溜めた数 == C_まとめて引く件数)
                    {
                        this.V_集める(l_鍵群, l_番号群, ref l_見つかった);
                        l_溜めた数 = 0;
                    }
                }
            }

            this.V_集める(l_鍵群, l_番号群[..l_溜めた数], ref l_見つかった);
            return l_見つかった;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 並べた鍵をまとめて引き、当たったギャップの番号を見つけた順に足す
        /// </summary>
        /// <param name="p_鍵群">鍵の語を続けて並べたもの</param>
        /// <param name="p_番号群">引いた件の番号を置く作業域 (鍵の数の長さ)</param>
        /// <param name="p_見つかった">当たったギャップの番号、初めて当たったときに作る</param>
        private void V_集める(ReadOnlySpan<ulong> p_鍵群, Span<int> p_番号群, ref HashSet<int>? p_見つかった)
        {
            this._表.V_引く_まとめて(p_鍵群, p_番号群);
            var l_前の値 = ulong.MaxValue;
            foreach (var l_番号 in p_番号群)
            {
                if (l_番号 == 信頼kmer表.C_無し)
                {
                    continue;
                }

                var l_値 = this._表.Get_値の参照(l_番号);
                if (l_値 == l_前の値)
                {
                    continue;
                }

                l_前の値 = l_値;
                p_見つかった ??= [];
                if ((int)l_値 >= 0)
                {
                    _ = p_見つかった.Add((int)l_値);
                    continue;
                }

                p_見つかった.UnionWith(this._複数の一覧[~(int)l_値]);
            }
        }

        /// <summary>
        /// 1 つのキーにギャップの番号を足す
        /// </summary>
        /// <param name="p_正規形">正規形の k-mer (先頭の塩基を上位にした語の並び)</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        private void V_登録(ReadOnlySpan<ulong> p_正規形, int p_ギャップ番号)
        {
            Span<ulong> l_鍵 = stackalloc ulong[this._表.A_語数];
            V_書く_鍵(p_正規形, l_鍵);
            if (this._表.Is成功_追加(l_鍵, (ulong)p_ギャップ番号))
            {
                return;
            }

            ref var l_r_値 = ref this._表.Get_値の参照(this._表.Get_番号(l_鍵));
            var l_値 = (int)l_r_値;
            if (l_値 >= 0)
            {
                if (l_値 != p_ギャップ番号)
                {
                    this._複数の一覧.Add([l_値, p_ギャップ番号]);
                    l_r_値 = (uint)~(this._複数の一覧.Count - 1);
                }

                return;
            }

            var l_一覧 = this._複数の一覧[~l_値];
            if (!l_一覧.Contains(p_ギャップ番号))
            {
                l_一覧.Add(p_ギャップ番号);
            }
        }

        /// <summary>
        /// 表の鍵の語を書く (k &lt;= 64 はそのままの値、k &gt; 64 は 2 通りに混ぜた 64 bit の値の組)
        /// </summary>
        /// <param name="p_正規形">正規形の k-mer (先頭の塩基を上位にした語の並び)</param>
        /// <param name="p_書く先">表の語数の長さ</param>
        private static void V_書く_鍵(ReadOnlySpan<ulong> p_正規形, Span<ulong> p_書く先)
        {
            if (p_正規形.Length <= p_書く先.Length)
            {
                p_正規形.CopyTo(p_書く先);
                return;
            }

            var l_上位 = KmerKey.C_ハッシュの初期値;
            var l_下位 = KmerKey.C_ハッシュの乗数;
            foreach (var l_語 in p_正規形)
            {
                l_上位 = ブルームフィルタ.Get_混合(l_上位 ^ l_語);
                l_下位 = ブルームフィルタ.Get_混合(l_下位 + (l_語 * KmerKey.C_ハッシュの初期値));
            }

            (p_書く先[0], p_書く先[1]) = (l_上位, l_下位);
        }

        #endregion
    }
}
