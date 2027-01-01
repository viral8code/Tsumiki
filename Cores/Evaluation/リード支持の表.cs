using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Cores.Mapping;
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
        /// 1 語に入る印の数
        /// </summary>
        private const int C_語の桁 = 64;

        /// <summary>
        /// ふるいの、位置 1 つあたりの桁の数の目安
        /// </summary>
        private const int C_位置あたりのふるいの桁 = 8;

        /// <summary>
        /// 配列と配列の間に挟む、塩基でない文字
        /// </summary>
        private const char C_配列の境 = 'N';

        /// <summary>
        /// 1 語に詰まる r-mer の長さの上限
        /// </summary>
        private const int C_ulong_に詰まる長さ = 32;

        /// <summary>
        /// r-mer の無い位置の、組の番号
        /// </summary>
        private const byte C_組の無い番号 = byte.MaxValue;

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
        /// 混ぜた正規形の上の桁ごとの、r-mer があれば 1 の桁 (配列に無い r-mer を、表を引かずに除く)
        /// </summary>
        private readonly ulong[] _ふるい;

        /// <summary>
        /// 混ぜた正規形からふるいの番号を取るために捨てる桁の数
        /// </summary>
        private readonly int _捨てる桁;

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
            var l_ふるいの桁 = Math.Max(BitOperations.Log2(C_語の桁), BitOperations.Log2((uint)Math.Max(1, this._番号列.Length)) + BitOperations.Log2(C_位置あたりのふるいの桁));
            this._捨てる桁 = C_語の桁 - l_ふるいの桁;
            this._ふるい = new ulong[1 << (l_ふるいの桁 - BitOperations.Log2(C_語の桁))];
            var l_鍵列 = new UInt128[this._番号列.Length];
            var l_組の番号列 = new byte[this._番号列.Length];
            Array.Fill(l_組の番号列, C_組の無い番号);
            _ = Parallel.ForEach(SequenceKmerScanner.Get_区間群([this._並べた配列], p_r長), l_並列, l_区間 =>
            {
                var l_窓 = new RollingKmer(p_r長);
                for (var l_末尾 = l_区間.A_開始; l_末尾 < l_区間.A_終了 + p_r長 - 1; l_末尾++)
                {
                    if (l_窓.Is成功_追加(this._並べた配列[l_末尾], out var l_キー))
                    {
                        var l_位置 = l_末尾 - p_r長 + 1;
                        var l_混ぜた値 = ブルームフィルタ.Get_混合((ulong)l_キー.A_下位);
                        (this._番号列[l_位置], l_鍵列[l_位置], l_組の番号列[l_位置]) = (l_位置, l_キー.A_下位, (byte)Get_組の番号(l_混ぜた値));
                        var l_ふるいの番号 = l_混ぜた値 >> this._捨てる桁;
                        _ = Interlocked.Or(ref this._ふるい[l_ふるいの番号 / C_語の桁], 1UL << (int)(l_ふるいの番号 % C_語の桁));
                    }
                }
            });
            this._組群 = new Dictionary<UInt128, int>[C_組の数];
            _ = Parallel.For(0, C_組の数, l_並列, l_組の番号 =>
            {
                Dictionary<UInt128, int> l_組 = [];
                for (var l_位置 = Array.IndexOf(l_組の番号列, (byte)l_組の番号); l_位置 >= 0; l_位置 = Array.IndexOf(l_組の番号列, (byte)l_組の番号, l_位置 + 1))
                {
                    if (!l_組.TryAdd(l_鍵列[l_位置], l_位置))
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
                var (l_当たり, l_位置) = this._r長 <= C_ulong_に詰まる長さ ? this.Get_次の当たり_短い窓(p_リード, l_開始) : this.Get_次の当たり(p_リード, l_開始);
                l_開始 = l_当たり < 0 ? p_リード.Length : l_当たり + this.Get_印を付けた数(p_リード.AsSpan(l_当たり), l_位置);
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
        /// 配列にある最初の r-mer を探す
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_開始">探し始める位置</param>
        /// <returns>リードの位置と、並べた配列で同じ r-mer の最初の位置、無ければリードの位置が -1</returns>
        private (int A_リードの位置, int A_配列の位置) Get_次の当たり(string p_リード, int p_開始)
        {
            var l_窓 = new RollingKmer(this._r長);
            for (var l_末尾 = p_開始; l_末尾 < p_リード.Length; l_末尾++)
            {
                if (l_窓.Is成功_追加(p_リード[l_末尾], out var l_キー) && this.Is成功_引く(l_キー.A_下位, out var l_位置))
                {
                    return (l_末尾 - this._r長 + 1, l_位置);
                }
            }

            return (-1, 0);
        }

        /// <summary>
        /// 配列にある最初の r-mer を、両方の鎖を 1 語ずつに詰めて探す (r &lt;= 32、<see cref="Get_次の当たり"/> と同じ結果)
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_開始">探し始める位置</param>
        /// <returns>リードの位置と、並べた配列で同じ r-mer の最初の位置、無ければリードの位置が -1</returns>
        private (int A_リードの位置, int A_配列の位置) Get_次の当たり_短い窓(string p_リード, int p_開始)
        {
            var l_マスク = ulong.MaxValue >> (C_語の桁 - (2 * this._r長));
            var l_逆の桁 = 2 * (this._r長 - 1);
            var (l_順, l_逆, l_有効数) = (0UL, 0UL, 0);
            for (var l_末尾 = p_開始; l_末尾 < p_リード.Length; l_末尾++)
            {
                var l_値 = (ulong)塩基の詰め替え.Get_値(p_リード[l_末尾]);
                if (l_値 == 塩基の詰め替え.C_無効な値)
                {
                    l_有効数 = 0;
                    continue;
                }

                l_順 = ((l_順 << 2) | l_値) & l_マスク;
                l_逆 = (l_逆 >> 2) | ((l_値 ^ 3UL) << l_逆の桁);
                if (++l_有効数 >= this._r長 && this.Is成功_引く(Math.Min(l_順, l_逆), out var l_位置))
                {
                    return (l_末尾 - this._r長 + 1, l_位置);
                }
            }

            return (-1, 0);
        }

        /// <summary>
        /// 正規形の r-mer の、並べた配列での最初の位置を引く
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <param name="p_位置"></param>
        /// <returns>配列に無ければ false</returns>
        private bool Is成功_引く(UInt128 p_正規形, out int p_位置)
        {
            p_位置 = 0;
            var l_混ぜた値 = ブルームフィルタ.Get_混合((ulong)p_正規形);
            var l_ふるいの番号 = l_混ぜた値 >> this._捨てる桁;
            return ((this._ふるい[l_ふるいの番号 / C_語の桁] >> (int)(l_ふるいの番号 % C_語の桁)) & 1UL) != 0UL && this._組群[Get_組の番号(l_混ぜた値)].TryGetValue(p_正規形, out p_位置);
        }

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
        /// <param name="p_混ぜた値">正規形の下位を混ぜた値</param>
        /// <returns></returns>
        private static int Get_組の番号(ulong p_混ぜた値)
        {
            return (int)(p_混ぜた値 & (C_組の数 - 1));
        }

        #endregion
    }
}
