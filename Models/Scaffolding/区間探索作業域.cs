namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 分岐の無い区間ごとに進む経路探索の作業領域を、スレッドごとに使い回して持つ
    /// </summary>
    internal sealed class 区間探索作業域
    {
        #region 定数

        /// <summary>
        /// 使い回さずに作り直す状態数
        /// </summary>
        public const int C_作り直す状態数 = 8_192;

        /// <summary>
        /// 状態が無いことを表す番号
        /// </summary>
        public const int C_無し = -1;

        #endregion

        #region 内部変数

        /// <summary>
        /// 向きつきの区間と深さから、最初に着いた状態を引く
        /// </summary>
        private readonly Dictionary<(int, int), int> _到達済み = new(256);

        /// <summary>
        /// 深さごとの、最後に足した状態
        /// </summary>
        private int[] _深さごとの先頭 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 状態ごとの親、向きつきの区間、区間の中の開始位置、深さ、同じ深さの次の状態
        /// </summary>
        public List<(int A_親, int A_区間, int A_位置, int A_深さ, int A_次)> A_状態群 { get; } = new(256);

        /// <summary>
        /// 状態ごとの、別経路からも到達されたかの印
        /// </summary>
        public List<bool> A_多重到達 { get; } = new(256);

        /// <summary>
        /// 深さごとの、そこで終わる状態の数
        /// </summary>
        public int[] A_終わる数 { get; private set; } = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 次の探索に備えて空にする
        /// </summary>
        /// <param name="p_最大深さ">探索する深さの上限</param>
        public void V_初期化(int p_最大深さ)
        {
            this._到達済み.Clear();
            this.A_状態群.Clear();
            this.A_多重到達.Clear();
            if (this._深さごとの先頭.Length <= p_最大深さ)
            {
                this._深さごとの先頭 = new int[p_最大深さ + 1];
                this.A_終わる数 = new int[p_最大深さ + 1];
            }

            Array.Fill(this._深さごとの先頭, C_無し);
            Array.Clear(this.A_終わる数);
        }

        /// <summary>
        /// この深さから始まる状態の 1 つ (続きは状態の A_次 で辿る)
        /// </summary>
        /// <param name="p_深さ">継ぎ足した塩基数</param>
        /// <returns>無ければ C_無し</returns>
        public int Get_先頭(int p_深さ)
        {
            return this._深さごとの先頭[p_深さ];
        }

        /// <summary>
        /// 探索を始める状態を足す
        /// </summary>
        /// <param name="p_区間">向きつきの区間</param>
        /// <param name="p_位置">区間の中の開始位置</param>
        public void V_追加_起点(int p_区間, int p_位置)
        {
            this.V_追加(C_無し, p_区間, p_位置, 0);
        }

        /// <summary>
        /// 区間の先頭に着いた状態を足し、同じ深さで既に着いていれば別経路の印だけを付ける
        /// </summary>
        /// <param name="p_親">直前の状態</param>
        /// <param name="p_区間">向きつきの区間</param>
        /// <param name="p_深さ">区間の先頭の k-mer の深さ</param>
        public void V_到達(int p_親, int p_区間, int p_深さ)
        {
            if (this._到達済み.TryGetValue((p_区間, p_深さ), out var l_既存))
            {
                this.A_多重到達[l_既存] = true;
                return;
            }

            this._到達済み[(p_区間, p_深さ)] = this.A_状態群.Count;
            this.V_追加(p_親, p_区間, 0, p_深さ);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 状態を足し、その深さの列の先頭に繋ぐ
        /// </summary>
        /// <param name="p_親">直前の状態</param>
        /// <param name="p_区間">向きつきの区間</param>
        /// <param name="p_位置">区間の中の開始位置</param>
        /// <param name="p_深さ">開始位置の k-mer の深さ</param>
        private void V_追加(int p_親, int p_区間, int p_位置, int p_深さ)
        {
            this.A_状態群.Add((p_親, p_区間, p_位置, p_深さ, this._深さごとの先頭[p_深さ]));
            this.A_多重到達.Add(false);
            this._深さごとの先頭[p_深さ] = this.A_状態群.Count - 1;
        }

        #endregion
    }
}
