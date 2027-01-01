namespace Tsumiki.Utilities
{
    /// <summary>
    /// A・C・G・T だけの配列とその逆相補を 1 塩基 2 bit で詰め、好きな位置の k-mer の正規形を取り出す (場所は使い回す)
    /// </summary>
    internal sealed class 両向きに詰めた配列
    {
        #region 内部変数

        /// <summary>
        /// 詰めた配列
        /// </summary>
        private ulong[] _順 = [];

        /// <summary>
        /// 詰めた逆相補
        /// </summary>
        private ulong[] _逆 = [];

        /// <summary>
        /// 逆相補を左へ寄せる前の作業域
        /// </summary>
        private ulong[] _寄せる前 = [];

        /// <summary>
        /// 詰めた配列の長さ
        /// </summary>
        private int _長さ;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列を詰め直す
        /// </summary>
        /// <param name="p_配列">A・C・G・T だけの配列</param>
        public void V_詰める(ReadOnlySpan<char> p_配列)
        {
            this._長さ = p_配列.Length;
            var l_語数 = 塩基の詰め込み.Get_語数(p_配列.Length);
            if (this._順.Length < l_語数)
            {
                this._順 = new ulong[l_語数];
                this._逆 = new ulong[l_語数];
                this._寄せる前 = new ulong[l_語数];
            }

            塩基の詰め込み.V_詰める(p_配列, this._順.AsSpan(0, l_語数));
            var l_塩基のある語数 = (p_配列.Length + 塩基の詰め込み.C_語の塩基数 - 1) / 塩基の詰め込み.C_語の塩基数;
            for (var l_語 = 0; l_語 < l_塩基のある語数; l_語++)
            {
                this._寄せる前[l_語] = TrustedKmerIndex.Get_逆相補_小(this._順[l_塩基のある語数 - 1 - l_語], 塩基の詰め込み.C_語の塩基数);
            }

            this._寄せる前[l_塩基のある語数] = 0UL;
            this._逆.AsSpan(0, l_語数).Clear();
            var l_余り = (l_塩基のある語数 * 塩基の詰め込み.C_語の塩基数) - p_配列.Length;
            for (var l_語 = 0; l_語 < l_塩基のある語数; l_語++)
            {
                this._逆[l_語] = 塩基の詰め込み.Get_語(this._寄せる前, l_余り + (l_語 * 塩基の詰め込み.C_語の塩基数));
            }
        }

        /// <summary>
        /// 位置から始まる k-mer の正規形を、先頭の塩基を上位にした語の並びで書く
        /// </summary>
        /// <param name="p_位置">k-mer の始まる位置</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_書く先">k-mer の語数の長さ</param>
        /// <returns>配列の向きが正規形なら true</returns>
        public bool Is順が正規_書く(int p_位置, int p_k長, Span<ulong> p_書く先)
        {
            var l_逆の位置 = this._長さ - p_k長 - p_位置;
            for (var l_語 = 0; l_語 < p_書く先.Length; l_語++)
            {
                var l_順 = this.Get_語(this._順, p_位置, p_k長, l_語);
                var l_逆 = this.Get_語(this._逆, l_逆の位置, p_k長, l_語);
                p_書く先[l_語] = l_順;
                if (l_順 == l_逆)
                {
                    continue;
                }

                var l_Is順 = l_順 < l_逆;
                for (; l_語 < p_書く先.Length; l_語++)
                {
                    p_書く先[l_語] = l_Is順 ? this.Get_語(this._順, p_位置, p_k長, l_語) : this.Get_語(this._逆, l_逆の位置, p_k長, l_語);
                }

                return l_Is順;
            }

            return true;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 位置から始まる k-mer の、何番目かの語 (最後の語は、k を越えた桁を 0 にする)
        /// </summary>
        /// <param name="p_詰めた語群">詰めた配列</param>
        /// <param name="p_位置">k-mer の始まる位置</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_語番号">語の番号</param>
        /// <returns></returns>
        private ulong Get_語(ulong[] p_詰めた語群, int p_位置, int p_k長, int p_語番号)
        {
            var l_前の塩基数 = p_語番号 * 塩基の詰め込み.C_語の塩基数;
            var l_語 = 塩基の詰め込み.Get_語(p_詰めた語群, p_位置 + l_前の塩基数);
            var l_塩基数 = p_k長 - l_前の塩基数;
            return l_塩基数 >= 塩基の詰め込み.C_語の塩基数 ? l_語 : l_語 & (ulong.MaxValue << (2 * (塩基の詰め込み.C_語の塩基数 - l_塩基数)));
        }

        #endregion
    }
}
