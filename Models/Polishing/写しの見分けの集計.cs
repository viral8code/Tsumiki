using Tsumiki.Commons;

namespace Tsumiki.Models.Polishing
{
    /// <summary>
    /// 書き換えの候補 1 つについて、書き換える塩基のリードと今の塩基のリードが、ほかの位置で配列と揃って食い違うかを数える
    /// </summary>
    internal sealed class 写しの見分けの集計
    {
        #region 定数

        /// <summary>
        /// 連れた違いとみなすのに要る、同じ塩基で食い違うリードの本数の下限
        /// </summary>
        private const int C_連れた違いの最少本数 = 2;

        /// <summary>
        /// 連れた違いとみなすのに要る、その位置に載った組のリードのうち同じ塩基で食い違う割合の下限
        /// </summary>
        private const double C_連れた違いの最少占有率 = 0.5D;

        /// <summary>
        /// 票が割れた候補で、今の塩基のリードを別の写しとみるのに要る、今の塩基の組の揃った連れた違いの数の下限
        /// </summary>
        private const int C_今の塩基の組に要る連れた違いの数 = 2;

        /// <summary>
        /// 連れた違いの表記で位置を区切る文字
        /// </summary>
        private const string C_表記の区切り = ",";

        #endregion

        #region 内部変数

        /// <summary>
        /// 窓の左端の配列上の位置
        /// </summary>
        private readonly int _起点;

        /// <summary>
        /// 窓の長さ
        /// </summary>
        private readonly int _幅;

        /// <summary>
        /// 組ごと (0: 書き換える塩基、1: 今の塩基) の、窓の位置ごとに載ったリードの本数
        /// </summary>
        private readonly int[][] _深さ;

        /// <summary>
        /// 組ごとの、窓の位置と塩基ごとに配列と食い違ったリードの本数
        /// </summary>
        private readonly int[][] _違い;

        /// <summary>
        /// 組ごとの、候補の位置に載ったリードの本数
        /// </summary>
        private readonly int[] _本数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 候補の位置の両脇 p_窓の片側 を数える集計を作る
        /// </summary>
        /// <param name="p_候補">書き換えの候補</param>
        /// <param name="p_窓の片側">候補の位置から片側に数える長さ</param>
        /// <param name="p_配列の長さ">候補のある配列の長さ</param>
        public 写しの見分けの集計(ポリッシュの書き換え候補 p_候補, int p_窓の片側, int p_配列の長さ)
        {
            this.A_候補 = p_候補;
            this._起点 = Math.Max(0, p_候補.A_位置 - p_窓の片側);
            this._幅 = Math.Min(p_配列の長さ, p_候補.A_位置 + p_窓の片側 + 1) - this._起点;
            this._深さ = [new int[this._幅], new int[this._幅]];
            this._違い = [new int[this._幅 * 4], new int[this._幅 * 4]];
            this._本数 = new int[2];
        }

        #endregion

        #region プロパティ

        /// <summary>
        /// 書き換えの候補
        /// </summary>
        public ポリッシュの書き換え候補 A_候補 { get; }

        /// <summary>
        /// 候補の位置で書き換える塩基を持つリードの本数
        /// </summary>
        public int A_書き換える塩基の本数 => this._本数[0];

        /// <summary>
        /// 候補の位置で今の塩基を持つリードの本数
        /// </summary>
        public int A_今の塩基の本数 => this._本数[1];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列上の位置が窓に入るか
        /// </summary>
        /// <param name="p_位置">配列上の位置</param>
        /// <returns></returns>
        public bool Is窓の中(int p_位置)
        {
            return p_位置 >= this._起点 && p_位置 < this._起点 + this._幅;
        }

        /// <summary>
        /// 候補の位置に載ったリードを 1 本数える
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基のリードなら true、今の塩基のリードなら false</param>
        public void V_加算_本数(bool p_Is書き換える塩基)
        {
            _ = Interlocked.Increment(ref this._本数[Get_組(p_Is書き換える塩基)]);
        }

        /// <summary>
        /// リードが載った窓の中の位置を 1 つ数え、配列と食い違っていればその塩基も数える
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基のリードなら true</param>
        /// <param name="p_位置">配列上の位置 (窓の中)</param>
        /// <param name="p_塩基ID">リードの塩基</param>
        /// <param name="p_Is食い違い">配列の塩基と違うか</param>
        public void V_加算_位置(bool p_Is書き換える塩基, int p_位置, int p_塩基ID, bool p_Is食い違い)
        {
            var l_組 = Get_組(p_Is書き換える塩基);
            var l_窓の位置 = p_位置 - this._起点;
            _ = Interlocked.Increment(ref this._深さ[l_組][l_窓の位置]);
            if (p_Is食い違い)
            {
                _ = Interlocked.Increment(ref this._違い[l_組][(l_窓の位置 * 4) + p_塩基ID - Consts.塩基ID.A]);
            }
        }

        /// <summary>
        /// 候補の位置のほかで、組のリードの半分以上かつ 2 本以上が同じ塩基で配列と食い違う位置と塩基 (位置の昇順)
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基の組なら true</param>
        /// <returns>連れた違いの位置と塩基</returns>
        public List<(int A_位置, char A_塩基)> Get_連れた違い群(bool p_Is書き換える塩基)
        {
            return this.Get_連れた違い群(p_Is書き換える塩基, C_連れた違いの最少本数, C_連れた違いの最少占有率);
        }

        /// <summary>
        /// 候補の位置のほかで、組のリードの p_最少占有率 以上かつ p_最少本数 本以上が同じ塩基で配列と食い違う位置と塩基 (位置の昇順)
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基の組なら true</param>
        /// <param name="p_最少本数">食い違うリードの本数の下限</param>
        /// <param name="p_最少占有率">その位置に載った組のリードのうち、食い違うリードの割合の下限</param>
        /// <returns>連れた違いの位置と塩基</returns>
        public List<(int A_位置, char A_塩基)> Get_連れた違い群(bool p_Is書き換える塩基, int p_最少本数, double p_最少占有率)
        {
            var l_組 = Get_組(p_Is書き換える塩基);
            List<(int A_位置, char A_塩基)> l_違い群 = [];
            for (var l_窓の位置 = 0; l_窓の位置 < this._幅; l_窓の位置++)
            {
                if (this._起点 + l_窓の位置 == this.A_候補.A_位置)
                {
                    continue;
                }

                var l_深さ = this._深さ[l_組][l_窓の位置];
                for (var l_塩基 = 0; l_塩基 < 4; l_塩基++)
                {
                    var l_違い = this._違い[l_組][(l_窓の位置 * 4) + l_塩基];
                    if (l_違い >= p_最少本数 && l_違い >= l_深さ * p_最少占有率)
                    {
                        l_違い群.Add((this._起点 + l_窓の位置, Util.Get_塩基文字((byte)(l_塩基 + Consts.塩基ID.A))));
                    }
                }
            }

            return l_違い群;
        }

        /// <summary>
        /// 候補の位置のほかで、組のリードの半分以上かつ 2 本以上が同じ塩基で配列と食い違う位置の数
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基の組なら true</param>
        /// <returns>連れた違いの数</returns>
        public int Get_連れた違いの数(bool p_Is書き換える塩基)
        {
            return this.Get_連れた違い群(p_Is書き換える塩基).Count;
        }

        /// <summary>
        /// 候補の位置のほかで、組のリードの p_最少占有率 以上かつ p_最少本数 本以上が同じ塩基で配列と食い違う位置の数
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基の組なら true</param>
        /// <param name="p_最少本数">食い違うリードの本数の下限</param>
        /// <param name="p_最少占有率">その位置に載った組のリードのうち、食い違うリードの割合の下限</param>
        /// <returns>連れた違いの数</returns>
        public int Get_連れた違いの数(bool p_Is書き換える塩基, int p_最少本数, double p_最少占有率)
        {
            return this.Get_連れた違い群(p_Is書き換える塩基, p_最少本数, p_最少占有率).Count;
        }

        /// <summary>
        /// 連れた違いを「位置と塩基」の並びで書く (ログ用)
        /// </summary>
        /// <param name="p_Is書き換える塩基">書き換える塩基の組なら true</param>
        /// <returns>連れた違いの表記</returns>
        public string Get_連れた違いの表記(bool p_Is書き換える塩基)
        {
            return string.Join(C_表記の区切り, this.Get_連れた違い群(p_Is書き換える塩基).Select(static x => $"{x.A_位置}{x.A_塩基}"));
        }

        /// <summary>
        /// 書き換える塩基のリードを別の写しのリードとみるか: 今の塩基のリードが p_今の塩基の最少本数 以上あり、そのリードに連れた違いが無く、書き換える塩基のリードに連れた違いがある
        /// </summary>
        /// <param name="p_今の塩基の最少本数">今の塩基のリードに要る本数</param>
        /// <returns></returns>
        public bool Is別の写しのリード(int p_今の塩基の最少本数)
        {
            return this.A_今の塩基の本数 >= p_今の塩基の最少本数 && this.Get_連れた違いの数(false) == 0 && this.Get_連れた違いの数(true) > 0;
        }

        /// <summary>
        /// 今の塩基のリードを別の写しのリードとみるか (票が割れた候補で使う): 書き換える塩基のリードが p_最少本数 以上あり、そのリードに連れた違いが無く、今の塩基のリードに揃った連れた違い (p_最少本数 本以上かつ p_最少占有率 以上が食い違う位置) が C_今の塩基の組に要る連れた違いの数 か所以上ある
        /// </summary>
        /// <param name="p_最少本数">書き換える塩基のリードに要る本数と、揃った連れた違いで食い違うリードに要る本数</param>
        /// <param name="p_最少占有率">揃った連れた違いで、その位置に載った今の塩基のリードのうち食い違うリードに要る割合</param>
        /// <returns></returns>
        public bool Is今の塩基が別の写しのリード(int p_最少本数, double p_最少占有率)
        {
            return this.A_書き換える塩基の本数 >= p_最少本数 && this.Get_連れた違いの数(true) == 0 && this.Get_連れた違いの数(false, p_最少本数, p_最少占有率) >= C_今の塩基の組に要る連れた違いの数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 組の番号 (0: 書き換える塩基、1: 今の塩基)
        /// </summary>
        /// <param name="p_Is書き換える塩基"></param>
        /// <returns></returns>
        private static int Get_組(bool p_Is書き換える塩基)
        {
            return p_Is書き換える塩基 ? 0 : 1;
        }

        #endregion
    }
}
