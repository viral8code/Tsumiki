namespace Tsumiki.Models.ContigBuilding
{
    /// <summary>
    /// リード 1 本を unitig の k-mer 索引で走査した結果を、ワーカーごとに使い回して持つ
    /// </summary>
    internal sealed class リード走査作業域
    {
        #region プロパティ

        /// <summary>
        /// 区間ごとの符号付き unitig ID (隣り合う区間は必ず異なる)
        /// </summary>
        public List<int> A_経路 { get; } = [];

        /// <summary>
        /// 区間ごとのヒット k-mer 数
        /// </summary>
        public List<int> A_票数 { get; } = [];

        /// <summary>
        /// 区間ごとの、unitig の向きに揃えた最後のヒットの終端位置
        /// </summary>
        public List<int> A_終端位置 { get; } = [];

        /// <summary>
        /// 1 塩基 2 bit で詰めたリード
        /// </summary>
        public ulong[] A_詰めたリード { get; private set; } = [];

        /// <summary>
        /// 引く k-mer を詰めた語
        /// </summary>
        public ulong[] A_鍵の語 { get; private set; } = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 次のリードの走査に備えて空にする
        /// </summary>
        public void V_初期化()
        {
            this.A_経路.Clear();
            this.A_票数.Clear();
            this.A_終端位置.Clear();
        }

        /// <summary>
        /// リードと k-mer を詰める場所を用意する
        /// </summary>
        /// <param name="p_リードの語数">リードを詰めるのに要る語数</param>
        /// <param name="p_鍵の語数">k-mer を詰める語数</param>
        public void V_用意_詰める場所(int p_リードの語数, int p_鍵の語数)
        {
            if (this.A_詰めたリード.Length < p_リードの語数)
            {
                this.A_詰めたリード = new ulong[p_リードの語数 * 2];
            }

            if (this.A_鍵の語.Length != p_鍵の語数)
            {
                this.A_鍵の語 = new ulong[p_鍵の語数];
            }
        }

        #endregion
    }
}
