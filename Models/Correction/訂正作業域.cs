using Tsumiki.Utilities;

namespace Tsumiki.Models.Correction
{
    /// <summary>
    /// 1 本の訂正で使う配列を、リードをまたいで使い回す置き場
    /// </summary>
    internal sealed class 訂正作業域
    {
        #region プロパティ

        /// <summary>
        /// リードの塩基を 2 bit に詰めた並び
        /// </summary>
        public ulong[] A_語 { get; private set; } = [];

        /// <summary>
        /// リードの曖昧塩基の印
        /// </summary>
        public ulong[] A_曖昧 { get; private set; } = [];

        /// <summary>
        /// 窓ごとに信頼できるか
        /// </summary>
        public bool[] A_信頼状況 { get; private set; } = [];

        /// <summary>
        /// 信頼できない窓の数の累積
        /// </summary>
        public int[] A_未信頼累積 { get; private set; } = [];

        /// <summary>
        /// 位置と置き換える塩基ごとの、信頼できる窓の純増数の控え (確かな値か、その値以下と分かっている上界)
        /// </summary>
        public int[] A_改善数の控え { get; private set; } = [];

        /// <summary>
        /// 改善数の控えの種類 (0 = 無し、1 = 確かな値、2 = 上界)
        /// </summary>
        public byte[] A_控えの種類 { get; private set; } = [];

        /// <summary>
        /// 短い並びの始まりごとに、その並びが信頼できる k-mer に現れないか (N を含むものも)
        /// </summary>
        public bool[] A_部分の欠け { get; private set; } = [];

        /// <summary>
        /// 位置ごとの、置き換えで信頼になりうる窓の最初
        /// </summary>
        public int[] A_窓の始め { get; private set; } = [];

        /// <summary>
        /// 位置ごとの、置き換えで信頼になりうる窓の最後
        /// </summary>
        public int[] A_窓の終わり { get; private set; } = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 窓数と塩基数ぶんの長さを確保する
        /// </summary>
        /// <param name="p_窓数">窓の数</param>
        /// <param name="p_塩基数">リードの塩基数</param>
        public void V_確保(int p_窓数, int p_塩基数)
        {
            var l_語数 = 信頼kmerの並び.Get_詰める語数(p_塩基数);
            if (this.A_語.Length < l_語数)
            {
                this.A_語 = new ulong[l_語数];
                this.A_曖昧 = new ulong[l_語数];
            }

            if (this.A_信頼状況.Length < p_窓数)
            {
                this.A_信頼状況 = new bool[p_窓数];
                this.A_未信頼累積 = new int[p_窓数 + 1];
            }

            if (this.A_改善数の控え.Length < 4 * p_塩基数)
            {
                this.A_改善数の控え = new int[4 * p_塩基数];
                this.A_控えの種類 = new byte[4 * p_塩基数];
            }

            if (this.A_窓の始め.Length < p_塩基数)
            {
                this.A_部分の欠け = new bool[p_塩基数];
                this.A_窓の始め = new int[p_塩基数];
                this.A_窓の終わり = new int[p_塩基数];
            }
        }

        #endregion
    }
}
