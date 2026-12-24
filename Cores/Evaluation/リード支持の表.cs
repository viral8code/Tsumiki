using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 並べた配列の各位置から始まる r-mer が、リードに現れたかを記録する表 (r &lt;= 64)
    /// </summary>
    internal sealed class リード支持の表
    {
        #region 定数

        /// <summary>
        /// r-mer の表を分ける組の数
        /// </summary>
        private const int C_組の数 = 64;

        /// <summary>
        /// 配列と配列の間に挟む、塩基でない文字
        /// </summary>
        private const char C_配列の境 = 'N';

        /// <summary>
        /// 曖昧塩基や配列の境を含む位置の番号
        /// </summary>
        public const int C_無効な番号 = -1;

        #endregion

        #region 内部変数

        /// <summary>
        /// r-mer の長さ
        /// </summary>
        private readonly int _r長;

        /// <summary>
        /// 境を挟んで並べた配列
        /// </summary>
        private readonly string _並べた配列;

        /// <summary>
        /// 並べた配列の逆相補 (塩基でない文字はそのまま)
        /// </summary>
        private readonly string _逆相補;

        /// <summary>
        /// 位置ごとの、同じ r-mer の中で最初の位置
        /// </summary>
        private readonly int[] _番号列;

        /// <summary>
        /// 組ごとの、r-mer の正規形から最初の位置への表
        /// </summary>
        private readonly Dictionary<UInt128, int>[] _組群;

        /// <summary>
        /// 番号ごとの、リードに現れたら 1 になる印
        /// </summary>
        private readonly byte[] _印;

        #endregion

        #region プロパティ

        /// <summary>
        /// 調べられる r-mer が 1 つも無いか
        /// </summary>
        public bool A_Is空 => this._組群.All(static x => x.Count == 0);

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 配列の r-mer に番号を振る
        /// </summary>
        /// <param name="p_配列群">調べる配列</param>
        /// <param name="p_r長">r-mer の長さ (1〜64)</param>
        /// <param name="p_スレッド数">並列度</param>
        public リード支持の表(IReadOnlyList<string> p_配列群, int p_r長, int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            this._r長 = p_r長;
            this._並べた配列 = string.Join(C_配列の境, p_配列群);
            this._逆相補 = Util.V_逆相補_曖昧塩基あり(this._並べた配列);
            this._番号列 = new int[Math.Max(0, this._並べた配列.Length - p_r長 + 1)];
            this._印 = new byte[this._番号列.Length];
            Array.Fill(this._番号列, C_無効な番号);
            var l_鍵列 = new UInt128[this._番号列.Length];
            _ = Parallel.ForEach(SequenceKmerScanner.Get_区間群([this._並べた配列], p_r長), l_並列, l_区間 =>
            {
                var l_窓 = new RollingKmer(p_r長);
                for (var l_末尾 = l_区間.A_開始; l_末尾 < l_区間.A_終了 + p_r長 - 1; l_末尾++)
                {
                    if (l_窓.Is成功_追加(this._並べた配列[l_末尾], out var l_キー))
                    {
                        (this._番号列[l_末尾 - p_r長 + 1], l_鍵列[l_末尾 - p_r長 + 1]) = (l_末尾 - p_r長 + 1, l_キー.A_下位);
                    }
                }
            });
            this._組群 = new Dictionary<UInt128, int>[C_組の数];
            _ = Parallel.For(0, C_組の数, l_並列, l_組の番号 =>
            {
                Dictionary<UInt128, int> l_組 = [];
                for (var l_位置 = 0; l_位置 < l_鍵列.Length; l_位置++)
                {
                    if (this._番号列[l_位置] != C_無効な番号 && Get_組の番号(l_鍵列[l_位置]) == l_組の番号 && !l_組.TryAdd(l_鍵列[l_位置], l_位置))
                    {
                        this._番号列[l_位置] = l_組[l_鍵列[l_位置]];
                    }
                }

                this._組群[l_組の番号] = l_組;
            });
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードに現れる r-mer の番号に印を付ける (同時に呼んでよい)
        /// </summary>
        /// <param name="p_リード">リードの塩基列</param>
        public void V_記録(string p_リード)
        {
            var l_開始 = 0;
            while (l_開始 + this._r長 <= p_リード.Length)
            {
                var l_窓 = new RollingKmer(this._r長);
                var l_次の開始 = p_リード.Length;
                for (var l_末尾 = l_開始; l_末尾 < p_リード.Length; l_末尾++)
                {
                    if (l_窓.Is成功_追加(p_リード[l_末尾], out var l_キー) && this._組群[Get_組の番号(l_キー.A_下位)].TryGetValue(l_キー.A_下位, out var l_位置))
                    {
                        l_次の開始 = l_末尾 - this._r長 + 1 + this.Get_印を付けた数(p_リード.AsSpan(l_末尾 - this._r長 + 1), l_位置);
                        break;
                    }
                }

                l_開始 = l_次の開始;
            }
        }

        /// <summary>
        /// 並べた配列の位置から始まる r-mer が、リードに現れたか
        /// </summary>
        /// <param name="p_位置">並べた配列の位置</param>
        /// <returns>曖昧塩基を含むか配列の境に掛かれば null</returns>
        public bool? Is現れた(int p_位置)
        {
            var l_番号 = this._番号列[p_位置];
            return l_番号 == C_無効な番号 ? null : this._印[l_番号] != 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 当たった位置から、リードと配列の塩基が一致する間、続く r-mer に印を付ける
        /// </summary>
        /// <param name="p_残り">当たった r-mer から後ろのリード</param>
        /// <param name="p_位置">当たった r-mer の、並べた配列の位置</param>
        /// <returns>調べ終えた r-mer の数 (1 以上)</returns>
        private int Get_印を付けた数(ReadOnlySpan<char> p_残り, int p_位置)
        {
            var l_順の一致 = p_残り.CommonPrefixLength(this._並べた配列.AsSpan(p_位置));
            var l_逆の一致 = l_順の一致 >= this._r長 ? 0 : p_残り.CommonPrefixLength(this._逆相補.AsSpan(this._並べた配列.Length - this._r長 - p_位置));
            var l_数 = Math.Max(1, Math.Max(l_順の一致, l_逆の一致) - this._r長 + 1);
            var l_向き = l_順の一致 >= l_逆の一致 ? 1 : -1;
            for (var l_続き = 0; l_続き < l_数; l_続き++)
            {
                var l_番号 = this._番号列[p_位置 + (l_向き * l_続き)];
                if (l_番号 != C_無効な番号 && this._印[l_番号] == 0)
                {
                    this._印[l_番号] = 1;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 正規形の入る組の番号
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns></returns>
        private static int Get_組の番号(UInt128 p_正規形)
        {
            return (int)(ブルームフィルタ.Get_混合((ulong)p_正規形) & (C_組の数 - 1));
        }

        #endregion
    }
}
