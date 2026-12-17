using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Tsumiki.Commons;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// ほかの k の contig を区切りで連結した配列と、錨を探す窓の 31-mer がその中に出る位置の表<br/>
    /// 連結配列を 1 回だけ流して表を作り、錨を探すたびに連結配列を頭から探し直さずに済ませる。表に載せていない文字列は、連結配列を頭から探す
    /// </summary>
    internal sealed class OtherKAnchorIndex
    {
        #region 定数

        /// <summary>
        /// ほかの k の contig を連結するときの区切りの文字 (塩基にもギャップ文字にもない文字)
        /// </summary>
        private const char C_区切り = '#';

        /// <summary>
        /// 表に載せる錨の長さ (2 bit ずつ詰めて 64 bit に収まる長さ)
        /// </summary>
        private const int C_錨長 = OtherKRepeatReplacer.C_錨長;

        /// <summary>
        /// 錨の長さぶんの 2 bit の塩基を取り出すマスク
        /// </summary>
        private const ulong C_マスク = (1UL << (2 * C_錨長)) - 1;

        /// <summary>
        /// 逆相補の符号で、新しい塩基を置く位置のシフト量
        /// </summary>
        private const int C_逆相補のシフト量 = 2 * (C_錨長 - 1);

        #endregion

        #region 内部変数

        /// <summary>
        /// ほかの k の contig を区切りで連結した配列
        /// </summary>
        private readonly string _連結配列;

        /// <summary>
        /// 窓の 31-mer (両方の向き) の符号ごとの、連結配列の中に出る位置 (昇順。出なければ null)
        /// </summary>
        private readonly Dictionary<ulong, List<int>?> _位置表 = [];

        #endregion

        #region コンストラクタ

        /// <summary>
        /// ほかの k の contig を連結し、窓の中の A・C・G・T (大文字) だけの 31-mer とその逆相補が連結配列に出る位置を、連結配列を 1 回流して表にする
        /// </summary>
        /// <param name="p_ほかのkの配列群">ほかの k の contig の配列</param>
        /// <param name="p_窓群">錨を探す窓 (この中の 31-mer を表に載せる)</param>
        public OtherKAnchorIndex(IEnumerable<string> p_ほかのkの配列群, IEnumerable<string> p_窓群)
        {
            this._連結配列 = string.Join(C_区切り, p_ほかのkの配列群);
            foreach (var l_窓 in p_窓群)
            {
                ulong l_符号 = 0, l_逆の符号 = 0;
                var l_続いた数 = 0;
                foreach (var l_文字 in l_窓)
                {
                    if (!Is成功_送る(l_文字, ref l_符号, ref l_逆の符号, ref l_続いた数))
                    {
                        continue;
                    }

                    _ = this._位置表.TryAdd(l_符号, null);
                    _ = this._位置表.TryAdd(l_逆の符号, null);
                }
            }

            if (this._位置表.Count == 0)
            {
                return;
            }

            ulong l_連結の符号 = 0, l_連結の逆の符号 = 0;
            var l_連結の続いた数 = 0;
            for (var l_連結配列の位置 = 0; l_連結配列の位置 < this._連結配列.Length; l_連結配列の位置++)
            {
                if (!Is成功_送る(this._連結配列[l_連結配列の位置], ref l_連結の符号, ref l_連結の逆の符号, ref l_連結の続いた数))
                {
                    continue;
                }

                ref var l_位置群 = ref CollectionsMarshal.GetValueRefOrNullRef(this._位置表, l_連結の符号);
                if (!Unsafe.IsNullRef(ref l_位置群))
                {
                    (l_位置群 ??= []).Add(l_連結配列の位置 - C_錨長 + 1);
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 錨か、その逆相補が、連結配列にあるか
        /// </summary>
        /// <param name="p_錨">錨</param>
        /// <returns>あれば真</returns>
        public bool Isある(string p_錨)
        {
            return this.Get_位置群(p_錨).Count > 0 || this.Get_位置群(Util.V_逆相補(p_錨)).Count > 0;
        }

        /// <summary>
        /// 連結配列で、左の錨のあと OtherKGapFiller.C_埋める長さの上限 以内に右の錨が続く所ごとに、錨の間の配列を候補に足す (OtherKGapFiller.V_集める_錨の間 と同じ結果)<br/>
        /// 左の錨は出る位置を全部、右の錨は間の始めから後ろの最初の位置を使う。間に区切りか A・C・G・T 以外を含むものは除く。逆相補の向きで探したときは、間の配列を逆相補にして足す
        /// </summary>
        /// <param name="p_左">探す左の錨</param>
        /// <param name="p_右">探す右の錨</param>
        /// <param name="p_Is逆相補">逆相補の向きで探したか</param>
        /// <param name="p_候補">候補を足す先</param>
        public void V_集める_錨の間(string p_左, string p_右, bool p_Is逆相補, HashSet<string> p_候補)
        {
            var l_右の位置群 = this.Get_位置のリスト(p_右);
            foreach (var l_左の位置 in this.Get_位置のリスト(p_左))
            {
                var l_間の始め = l_左の位置 + p_左.Length;
                var l_探す長さ = Math.Min(this._連結配列.Length - l_間の始め, OtherKGapFiller.C_埋める長さの上限 + p_右.Length);
                var l_右の位置 = Get_最初の位置(l_右の位置群, l_間の始め);
                if (l_右の位置 < 0 || l_右の位置 + p_右.Length > l_間の始め + l_探す長さ)
                {
                    continue;
                }

                var l_間 = this._連結配列.AsSpan(l_間の始め, l_右の位置 - l_間の始め);
                if (l_間.IndexOfAnyExcept(Consts.塩基文字) >= 0)
                {
                    continue;
                }

                _ = p_候補.Add(p_Is逆相補 ? Util.V_逆相補(l_間.ToString()) : l_間.ToString());
            }
        }

        /// <summary>
        /// 錨が連結配列に出る位置を昇順に返す (重なって出る位置も含む)<br/>
        /// 表に載せた 31-mer は表から引き、載せていない文字列は連結配列を頭から探す
        /// </summary>
        /// <param name="p_錨">錨</param>
        /// <returns>出る位置 (昇順)</returns>
        public IReadOnlyList<int> Get_位置群(string p_錨)
        {
            return this.Get_位置のリスト(p_錨);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 錨が連結配列に出る位置を昇順に返す (重なって出る位置も含む。表のリストをそのまま返すので書き換えない)<br/>
        /// 表に載せた 31-mer は表から引き、載せていない文字列は連結配列を頭から探す
        /// </summary>
        /// <param name="p_錨">錨</param>
        /// <returns>出る位置 (昇順)</returns>
        private List<int> Get_位置のリスト(string p_錨)
        {
            if (Is成功_符号化(p_錨, out var l_符号) && this._位置表.TryGetValue(l_符号, out var l_位置群))
            {
                return l_位置群 ?? [];
            }

            List<int> l_探した位置群 = [];
            for (var l_位置 = this._連結配列.IndexOf(p_錨, StringComparison.Ordinal); l_位置 >= 0; l_位置 = this._連結配列.IndexOf(p_錨, l_位置 + 1, StringComparison.Ordinal))
            {
                l_探した位置群.Add(l_位置);
            }

            return l_探した位置群;
        }

        /// <summary>
        /// 1 文字送り、直前の 31 文字の符号とその逆相補の符号を更新する (A・C・G・T の大文字以外で途切れる)
        /// </summary>
        /// <param name="p_文字">送る文字</param>
        /// <param name="p_符号">直前の 31 文字の符号</param>
        /// <param name="p_逆の符号">直前の 31 文字の逆相補の符号</param>
        /// <param name="p_続いた数">途切れてから続けて送った塩基の数</param>
        /// <returns>31 文字そろったら真</returns>
        private static bool Is成功_送る(char p_文字, ref ulong p_符号, ref ulong p_逆の符号, ref int p_続いた数)
        {
            var l_値 = Get_塩基の値(p_文字);
            if (l_値 < 0)
            {
                p_続いた数 = 0;
                return false;
            }

            p_符号 = ((p_符号 << 2) | (uint)l_値) & C_マスク;
            p_逆の符号 = (p_逆の符号 >> 2) | ((ulong)(3 - l_値) << C_逆相補のシフト量);
            p_続いた数 = Math.Min(C_錨長, p_続いた数 + 1);
            return p_続いた数 == C_錨長;
        }

        /// <summary>
        /// 錨長の A・C・G・T (大文字) だけの文字列を符号にする
        /// </summary>
        /// <param name="p_錨">錨</param>
        /// <param name="p_符号">符号</param>
        /// <returns>符号にできれば真</returns>
        private static bool Is成功_符号化(string p_錨, out ulong p_符号)
        {
            p_符号 = 0;
            if (p_錨.Length != C_錨長)
            {
                return false;
            }

            foreach (var l_文字 in p_錨)
            {
                var l_値 = Get_塩基の値(l_文字);
                if (l_値 < 0)
                {
                    return false;
                }

                p_符号 = (p_符号 << 2) | (uint)l_値;
            }

            return true;
        }

        /// <summary>
        /// A・C・G・T (大文字) の 2 bit の値
        /// </summary>
        /// <param name="p_文字">文字</param>
        /// <returns>A=0、C=1、G=2、T=3。それ以外は -1</returns>
        private static int Get_塩基の値(char p_文字)
        {
            return p_文字 switch
            {
                Consts.塩基コード.A => 0,
                Consts.塩基コード.C => 1,
                Consts.塩基コード.G => 2,
                Consts.塩基コード.T => 3,
                _ => -1,
            };
        }

        /// <summary>
        /// 昇順の位置群で、下限以上の最初の位置
        /// </summary>
        /// <param name="p_位置群">昇順の位置群</param>
        /// <param name="p_下限">下限</param>
        /// <returns>位置、無ければ -1</returns>
        private static int Get_最初の位置(List<int> p_位置群, int p_下限)
        {
            var l_番号 = p_位置群.BinarySearch(p_下限);
            l_番号 = l_番号 < 0 ? ~l_番号 : l_番号;
            return l_番号 < p_位置群.Count ? p_位置群[l_番号] : -1;
        }

        #endregion
    }
}
