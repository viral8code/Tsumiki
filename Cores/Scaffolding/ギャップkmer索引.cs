using System.Runtime.InteropServices;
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

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// k が 32 以下のときの索引 (キーは KmerKey の 1 語目)
        /// </summary>
        private readonly Dictionary<ulong, int>? _短い索引;

        /// <summary>
        /// k が 32 を超えるときの索引
        /// </summary>
        private readonly Dictionary<KmerKey, int>? _長い索引;

        /// <summary>
        /// ギャップが 2 つ以上あるキーの番号の一覧 (値はこの番号のビット反転)
        /// </summary>
        private readonly List<List<int>> _複数の一覧 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 登録したキーの数
        /// </summary>
        public int A_キー数 => this._短い索引?.Count ?? this._長い索引!.Count;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の索引を作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        public ギャップkmer索引(int p_k長)
        {
            this._k長 = p_k長;
            if (p_k長 <= C_1語のk長の上限)
            {
                this._短い索引 = [];
            }
            else
            {
                this._長い索引 = [];
            }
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
            var l_窓 = new WideRollingKmer(this._k長);
            foreach (var l_塩基 in p_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_窓の鍵))
                {
                    this.V_登録(l_窓の鍵, p_ギャップ番号);
                }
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
            var l_窓 = new WideRollingKmer(this._k長);
            foreach (var l_塩基 in p_リード)
            {
                if (!l_窓.Is成功_追加(l_塩基, out var l_鍵) || !this.Is登録済み(l_鍵, out var l_値))
                {
                    continue;
                }

                l_見つかった ??= [];
                if (l_値 >= 0)
                {
                    _ = l_見つかった.Add(l_値);
                    continue;
                }

                foreach (var l_g in this._複数の一覧[~l_値])
                {
                    _ = l_見つかった.Add(l_g);
                }
            }

            return l_見つかった;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 つのキーにギャップの番号を足す
        /// </summary>
        /// <param name="p_窓の鍵">窓の鍵 (k が 64 を超えるときは窓の作業領域を指すので、新しく入れるときだけ写す)</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        private void V_登録(KmerKey p_窓の鍵, int p_ギャップ番号)
        {
            if (!this.Is登録済み(p_窓の鍵, out var l_値))
            {
                if (this._短い索引 is { } l_短い)
                {
                    l_短い[p_窓の鍵.Get_語(0)] = p_ギャップ番号;
                }
                else
                {
                    this._長い索引![p_窓の鍵.Get_複製()] = p_ギャップ番号;
                }

                return;
            }

            if (l_値 >= 0)
            {
                if (l_値 != p_ギャップ番号)
                {
                    this._複数の一覧.Add([l_値, p_ギャップ番号]);
                    this.V_置き換え(p_窓の鍵, ~(this._複数の一覧.Count - 1));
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
        /// キーが登録されていれば値を返す
        /// </summary>
        /// <param name="p_鍵">キー</param>
        /// <param name="p_値">値 (0 以上はギャップの番号、負は一覧の番号のビット反転)</param>
        /// <returns>登録されていれば真</returns>
        private bool Is登録済み(KmerKey p_鍵, out int p_値)
        {
            return this._短い索引 is { } l_短い ? l_短い.TryGetValue(p_鍵.Get_語(0), out p_値) : this._長い索引!.TryGetValue(p_鍵, out p_値);
        }

        /// <summary>
        /// 登録済みのキーの値を置き換える
        /// </summary>
        /// <param name="p_鍵">登録済みのキー</param>
        /// <param name="p_値">新しい値</param>
        private void V_置き換え(KmerKey p_鍵, int p_値)
        {
            if (this._短い索引 is { } l_短い)
            {
                CollectionsMarshal.GetValueRefOrNullRef(l_短い, p_鍵.Get_語(0)) = p_値;
            }
            else
            {
                CollectionsMarshal.GetValueRefOrNullRef(this._長い索引!, p_鍵) = p_値;
            }
        }

        #endregion
    }
}
