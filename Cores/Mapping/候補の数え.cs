using System.Runtime.InteropServices;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 1 本のリードの配置の候補と、それを支持する種の数 (スレッドごとに使い回す)
    /// </summary>
    internal sealed class 候補の数え
    {
        #region 定数

        /// <summary>
        /// 損失 1 つ分の誤りで、当たりを失う種の数の上限 (不一致 1 つで種長の数の窓が失われ、窓の続きが 1 つ増えて、間隔に足りない端が 間隔 − 1 増える) を、不一致の損失で割る前の値
        /// </summary>
        private const int C_誤りで失う種 = ReadMapper.C_種長 + ReadMapper.C_種間隔 - 1;

        #endregion

        #region 内部変数

        /// <summary>
        /// 錨のほかの候補とその数、登録した順
        /// </summary>
        private readonly Dictionary<(int A_配列番号, bool A_Is逆鎖, int A_対角線), int> _ほかの候補 = new(配置候補比較器.C_既定);

        /// <summary>
        /// 錨を支持する種の数、0 なら錨が無い
        /// </summary>
        private int _錨の数;

        /// <summary>
        /// 当たりを数え落とした種か、種にならない塩基があるか
        /// </summary>
        private bool _Has数えない種;

        /// <summary>
        /// リードの逆相補、まだ要らなければ null
        /// </summary>
        private string? _逆相補;

        #endregion

        #region プロパティ

        /// <summary>
        /// 最初に当たった候補
        /// </summary>
        public (int A_配列番号, bool A_Is逆鎖, int A_対角線) A_錨 { get; private set; }

        /// <summary>
        /// 錨の対角線に置いたリードを調べた結果
        /// </summary>
        public リードの見立て A_見立て { get; } = new();

        /// <summary>
        /// 整列せずに配置を見分ける場所
        /// </summary>
        public 損失の前線 A_前線 { get; } = new();

        /// <summary>
        /// 候補が錨 1 つだけか
        /// </summary>
        public bool A_Is錨だけ => this._錨の数 > 0 && this._ほかの候補.Count == 0;

        /// <summary>
        /// 錨の対角線の上で、挿入も欠失も無い整列が選ばれると言えるか
        /// </summary>
        public bool A_Is錨の対角線が最良 => this.A_見立て.A_Is参照の中 && this.A_見立て.A_Is散らばる && this.A_見立て.A_食い違いの数 < this.A_見立て.A_組の数;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 次のリードのために空にする
        /// </summary>
        public void V_空にする()
        {
            this._ほかの候補.Clear();
            this._錨の数 = 0;
            this._Has数えない種 = false;
            this._逆相補 = null;
        }

        /// <summary>
        /// 種の当たりを 1 つ足す (最初に足した候補が錨になる)
        /// </summary>
        /// <param name="p_候補"></param>
        public void V_足す((int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補)
        {
            if (this._錨の数 == 0)
            {
                this.A_錨 = p_候補;
            }

            if (p_候補 == this.A_錨)
            {
                this._錨の数++;
                return;
            }

            CollectionsMarshal.GetValueRefOrAddDefault(this._ほかの候補, p_候補, out _)++;
        }

        /// <summary>
        /// 当たりが上限で切れている種か、種にならない塩基があったことを覚える
        /// </summary>
        public void V_覚える_数えない種()
        {
            this._Has数えない種 = true;
        }

        /// <summary>
        /// 候補の整列の損失の下限を、整列が通りうる対角線に当たった種の数から求める (当たりが少なければ、それだけ誤りが要る)
        /// </summary>
        /// <param name="p_候補"></param>
        /// <param name="p_リード長"></param>
        /// <returns>下限、言えることが無ければ 0</returns>
        public int Get_損失の下限((int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補, int p_リード長)
        {
            if (this._Has数えない種)
            {
                return 0;
            }

            var l_当たり = Has同じ帯(p_候補, this.A_錨) ? (long)this._錨の数 : 0L;
            foreach (var (l_候補, l_数) in this._ほかの候補)
            {
                l_当たり += Has同じ帯(p_候補, l_候補) ? l_数 : 0;
            }

            var l_足りない種 = p_リード長 - ReadMapper.C_種長 + 1 - (ReadMapper.C_種間隔 - 1) - (ReadMapper.C_種間隔 * l_当たり);
            return l_足りない種 <= 0L ? 0 : (int)((l_足りない種 * 損失の前線.C_不一致の損失 + C_誤りで失う種 - 1) / C_誤りで失う種);
        }

        /// <summary>
        /// 錨にしか当たらないと分かっている種の数を、引かずに足す
        /// </summary>
        /// <param name="p_引いた位置">もう引いて足した種の、照合リードでの位置</param>
        public void V_足す_一意な種(int p_引いた位置)
        {
            this._錨の数 += this.A_見立て.Get_取った種の数(this.A_錨.A_対角線) - (this.A_見立て.Is一意(p_引いた位置) ? 1 : 0);
        }

        /// <summary>
        /// 候補を登録した順に返す
        /// </summary>
        /// <returns>種の数、登録した順の番号、候補</returns>
        public (int A_数, int A_順, (int A_配列番号, bool A_Is逆鎖, int A_対角線) A_候補)[] Get_登録順の候補群()
        {
            if (this._錨の数 == 0)
            {
                return [];
            }

            var l_候補群 = new (int A_数, int A_順, (int A_配列番号, bool A_Is逆鎖, int A_対角線) A_候補)[this._ほかの候補.Count + 1];
            l_候補群[0] = (this._錨の数, 0, this.A_錨);
            var l_書いた数 = 1;
            foreach (var (l_候補, l_数) in this._ほかの候補)
            {
                l_候補群[l_書いた数] = (l_数, l_書いた数, l_候補);
                l_書いた数++;
            }

            return l_候補群;
        }

        /// <summary>
        /// 錨の対角線を使わない整列の得点が、錨の得点より p_組の差 × 食い違い 1 つ分以上低いと言えるか
        /// </summary>
        /// <param name="p_組の差"></param>
        /// <returns></returns>
        public bool Is錨が十分に良い(int p_組の差)
        {
            return this.A_見立て.A_Is参照の中 && this.A_見立て.A_組の数 - this.A_見立て.A_食い違いの数 >= p_組の差;
        }

        /// <summary>
        /// 候補の整列の帯が、錨の対角線に触れることがあるか
        /// </summary>
        /// <param name="p_候補"></param>
        /// <returns></returns>
        public bool Is錨に触れうる((int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補)
        {
            return Has同じ帯(p_候補, this.A_錨);
        }

        /// <summary>
        /// 候補の向きに合わせたリード
        /// </summary>
        /// <param name="p_リード">数えているリード</param>
        /// <param name="p_Is逆鎖"></param>
        /// <returns></returns>
        public string Get_照合リード(string p_リード, bool p_Is逆鎖)
        {
            return p_Is逆鎖 ? this.Get_逆相補(p_リード) : p_リード;
        }

        /// <summary>
        /// リードの逆相補 (1 本につき 1 回だけ作る)
        /// </summary>
        /// <param name="p_リード">数えているリード</param>
        /// <returns></returns>
        public string Get_逆相補(string p_リード)
        {
            return this._逆相補 ??= 塩基の詰め替え.Get_逆相補(p_リード);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 候補の整列の帯が、もう 1 つの候補の対角線に触れることがあるか
        /// </summary>
        /// <param name="p_候補"></param>
        /// <param name="p_相手"></param>
        /// <returns></returns>
        private static bool Has同じ帯((int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_相手)
        {
            return p_候補.A_配列番号 == p_相手.A_配列番号 && p_候補.A_Is逆鎖 == p_相手.A_Is逆鎖 && Math.Abs((long)p_候補.A_対角線 - p_相手.A_対角線) <= 4L * ReadMapper.C_帯域幅;
        }

        #endregion
    }
}
