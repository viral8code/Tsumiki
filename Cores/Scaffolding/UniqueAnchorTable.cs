using System.Numerics;
using System.Runtime.CompilerServices;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 配列群の錨 (C_錨長 の k-mer の正準形) ごとに、両鎖を通して 1 回だけ出るものの場所を引く表<br/>
    /// 鍵は持たず、全配列を通した位置だけを 1 項目 4 バイトで持ち、引くときは 2 bit に詰めた配列と照らす
    /// </summary>
    internal sealed class UniqueAnchorTable
    {
        #region 定数

        /// <summary>
        /// 錨の長さ
        /// </summary>
        private const int C_錨長 = OtherKRepeatReplacer.C_錨長;

        /// <summary>
        /// 1 語に詰める塩基の数
        /// </summary>
        private const int C_語あたりの塩基数 = 32;

        /// <summary>
        /// 表の枠の数の、配列の長さに対する比の下限の分子
        /// </summary>
        private const long C_枠の比の分子 = 3L;

        /// <summary>
        /// 表の枠の数の、配列の長さに対する比の下限の分母
        /// </summary>
        private const long C_枠の比の分母 = 2L;

        /// <summary>
        /// 2 回以上出る錨の枠に立てる印
        /// </summary>
        private const uint C_重複の印 = 1U << 31;

        /// <summary>
        /// 枠から位置を取り出すマスク (位置は 1 始まりで、0 は空き)
        /// </summary>
        private const uint C_位置のマスク = C_重複の印 - 1U;

        /// <summary>
        /// 錨の値のマスク
        /// </summary>
        private const ulong C_錨のマスク = (1UL << (2 * C_錨長)) - 1UL;

        /// <summary>
        /// 錨の値を混ぜる乗数
        /// </summary>
        private const ulong C_乗数 = 0x9E37_79B9_7F4A_7C15UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 2 bit で詰めた全配列 (A・C・G・T 以外は 0 を入れる。錨はその所に掛からない)
        /// </summary>
        private readonly ulong[] _語;

        /// <summary>
        /// 配列ごとの、全配列を通した位置の始まり (最後は合計の長さ)
        /// </summary>
        private readonly int[] _始まり;

        /// <summary>
        /// 表の枠 (位置 + 1 と、重複の印)
        /// </summary>
        private readonly uint[] _枠;

        /// <summary>
        /// 1 回だけ出る錨の始まりの位置の印 (全配列を通した位置)
        /// </summary>
        private readonly ulong[] _一意の印;

        /// <summary>
        /// 枠の番号を求めるときに右へずらすビット数
        /// </summary>
        private readonly int _ずらし;

        #endregion

        #region プロパティ

        /// <summary>
        /// 錨の場所を返す
        /// </summary>
        /// <param name="p_正準">錨の正準形</param>
        /// <returns>場所 (TryGetValue と同じ形)</returns>
        public long this[ulong p_正準] => this.TryGetValue(p_正準, out var l_場所) ? l_場所 : throw new KeyNotFoundException();

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 配列群の錨をすべて登録する
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        public UniqueAnchorTable(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            this._始まり = new int[p_配列群.Count + 1];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                this._始まり[l_番号 + 1] = checked(this._始まり[l_番号] + p_配列群[l_番号].A_配列.Length);
            }

            var l_長さ = this._始まり[^1];
            var l_枠の数 = Math.Max(2UL, BitOperations.RoundUpToPowerOf2((ulong)(l_長さ * C_枠の比の分子 / C_枠の比の分母)));
            this._語 = new ulong[(l_長さ / C_語あたりの塩基数) + 2];
            this._枠 = new uint[l_枠の数];
            this._ずらし = 64 - BitOperations.Log2(l_枠の数);
            this._一意の印 = new ulong[(l_長さ / 64) + 1];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                this.V_登録(p_配列群[l_番号].A_配列, this._始まり[l_番号]);
            }

            foreach (var l_枠 in this._枠)
            {
                if (l_枠 is not 0U and < C_重複の印)
                {
                    var l_位置 = (int)(l_枠 - 1U);
                    this._一意の印[l_位置 / 64] |= 1UL << (l_位置 % 64);
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 錨の場所を引く
        /// </summary>
        /// <param name="p_正準">錨の正準形</param>
        /// <param name="p_場所">(配列番号 &lt;&lt; 32) | (位置 &lt;&lt; 1) | (順向きが正準形なら 1)。2 回以上出るものは C_一意でない</param>
        /// <returns>配列群に出れば true</returns>
        public bool TryGetValue(ulong p_正準, out long p_場所)
        {
            p_場所 = 0L;
            var l_枠 = this._枠[this.Get_枠の番号(p_正準)];
            if (l_枠 == 0U)
            {
                return false;
            }

            if (l_枠 >= C_重複の印)
            {
                p_場所 = OtherKRepeatReplacer.C_一意でない;
                return true;
            }

            var l_位置 = (int)(l_枠 - 1U);
            var l_番号 = Array.BinarySearch(this._始まり, l_位置);
            l_番号 = l_番号 < 0 ? ~l_番号 - 1 : this.Get_中身のある番号(l_番号);
            p_場所 = ((long)l_番号 << 32) | ((long)(l_位置 - this._始まり[l_番号]) << 1) | (this.Get_順向きの値(l_位置) == p_正準 ? 1L : 0L);
            return true;
        }

        /// <summary>
        /// その位置から始まる錨が、配列群の両鎖を通して 1 回だけ出るものか
        /// </summary>
        /// <param name="p_番号">配列の番号</param>
        /// <param name="p_位置">配列の中の位置</param>
        /// <returns>1 回だけ出る錨なら true (A・C・G・T 以外に掛かる所は false)</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Is一意(int p_番号, int p_位置)
        {
            var l_位置 = this._始まり[p_番号] + p_位置;
            return (this._一意の印[l_位置 / 64] & (1UL << (l_位置 % 64))) != 0UL;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列 1 本を詰めながら、錨を登録する
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_始まり">全配列を通した位置の始まり</param>
        private void V_登録(string p_配列, int p_始まり)
        {
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(p_配列[l_配列の位置]);
                if (l_値 < 0)
                {
                    l_連続 = 0;
                    continue;
                }

                var l_全体の位置 = p_始まり + l_配列の位置;
                this._語[l_全体の位置 / C_語あたりの塩基数] |= (ulong)l_値 << (62 - (2 * (l_全体の位置 % C_語あたりの塩基数)));
                l_順 = ((l_順 << 2) | (uint)l_値) & C_錨のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_錨長 - 1)));
                l_連続++;
                if (l_連続 < C_錨長)
                {
                    continue;
                }

                ref var l_枠 = ref this._枠[this.Get_枠の番号(Math.Min(l_順, l_逆))];
                l_枠 = l_枠 == 0U ? (uint)(l_全体の位置 - C_錨長 + 2) : l_枠 | C_重複の印;
            }
        }

        /// <summary>
        /// 錨が入っている枠か、無ければ入れられる空きの枠の番号
        /// </summary>
        /// <param name="p_正準">錨の正準形</param>
        /// <returns>枠の番号</returns>
        private int Get_枠の番号(ulong p_正準)
        {
            var l_番号 = (int)((p_正準 * C_乗数) >> this._ずらし);
            while (true)
            {
                var l_枠 = this._枠[l_番号];
                if (l_枠 == 0U)
                {
                    return l_番号;
                }

                var l_値 = this.Get_順向きの値((int)((l_枠 & C_位置のマスク) - 1U));
                if (l_値 == p_正準 || TrustedKmerIndex.Get_逆相補_小(l_値, C_錨長) == p_正準)
                {
                    return l_番号;
                }

                l_番号 = (l_番号 + 1) & (this._枠.Length - 1);
            }
        }

        /// <summary>
        /// その位置から始まる錨の、順向きの値
        /// </summary>
        /// <param name="p_位置">全配列を通した位置</param>
        /// <returns>順向きの値</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private ulong Get_順向きの値(int p_位置)
        {
            var l_語番号 = p_位置 / C_語あたりの塩基数;
            var l_ずれ = 2 * (p_位置 % C_語あたりの塩基数);
            var l_値 = this._語[l_語番号] << l_ずれ;
            if (l_ずれ != 0)
            {
                l_値 |= this._語[l_語番号 + 1] >> (64 - l_ずれ);
            }

            return l_値 >> (64 - (2 * C_錨長));
        }

        /// <summary>
        /// 長さ 0 の配列が並ぶと始まりが同じになるので、その位置を含む最後の配列の番号にそろえる
        /// </summary>
        /// <param name="p_番号">始まりが一致した番号</param>
        /// <returns>中身のある配列の番号</returns>
        private int Get_中身のある番号(int p_番号)
        {
            while (this._始まり[p_番号 + 1] == this._始まり[p_番号])
            {
                p_番号++;
            }

            return p_番号;
        }

        #endregion
    }
}
