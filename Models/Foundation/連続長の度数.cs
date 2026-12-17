using System.Text;
using Tsumiki.Commons;

namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// 持ち越し検証で見つかった、未観測の r-mer が続く長さの度数
    /// </summary>
    internal sealed class 連続長の度数
    {
        #region 定数

        /// <summary>
        /// 項目 name start end windows junction cov in cov flank
        /// </summary>
        private const string C_項目_name_start_end_windows_junction_cov_in_cov_flank = "name\tstart\tend\twindows\tjunction\tcov_in\tcov_flank";

        /// <summary>
        /// 項目 なし
        /// </summary>
        private const string C_項目_なし = "なし";

        /// <summary>
        /// 1 窓ずつ数え、それより長い連続を幅のある区間にまとめる上限
        /// </summary>
        private const int C_個別に数える上限 = 20;

        /// <summary>
        /// 個別に数える上限より長い連続をまとめる区間の上端
        /// </summary>
        private static readonly int[] C_まとめる区間の上端 = [30, 50, 100, int.MaxValue];

        #endregion

        #region 内部変数

        /// <summary>
        /// 継ぎ目に掛からない連続の度数
        /// </summary>
        private readonly long[] _継ぎ目なし = new long[C_個別に数える上限 + C_まとめる区間の上端.Length];

        /// <summary>
        /// 継ぎ目に掛かる連続の度数
        /// </summary>
        private readonly long[] _継ぎ目あり = new long[C_個別に数える上限 + C_まとめる区間の上端.Length];

        /// <summary>
        /// 連続 1 本ごとの位置 (配列名・窓の開始・窓の終了・継ぎ目に掛かるか)
        /// </summary>
        private readonly List<(string A_配列名, int A_開始, int A_終了, bool A_Is継ぎ目, int A_内側, int A_外側)> _明細 = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 連続 1 本を数える
        /// </summary>
        /// <param name="p_配列名">連続が見つかった配列の名前</param>
        /// <param name="p_開始">窓の開始位置</param>
        /// <param name="p_終了">窓の終了位置 (含む)</param>
        /// <param name="p_Is継ぎ目">分岐のある継ぎ目に掛かるか</param>
        /// <param name="p_内側">連続に掛かる k-mer のカバレッジの中央値</param>
        /// <param name="p_外側">連続の前後の k-mer のカバレッジの中央値</param>
        public void V_加算(string p_配列名, int p_開始, int p_終了, bool p_Is継ぎ目, int p_内側 = 0, int p_外側 = 0)
        {
            var l_表 = p_Is継ぎ目 ? this._継ぎ目あり : this._継ぎ目なし;
            l_表[Get_区間番号(p_終了 - p_開始 + 1)]++;
            this._明細.Add((p_配列名, p_開始, p_終了, p_Is継ぎ目, p_内側, p_外側));
        }

        /// <summary>
        /// 別に数えた度数と明細を、この後ろへ足す
        /// </summary>
        /// <param name="p_他">足す度数</param>
        public void V_合算(連続長の度数 p_他)
        {
            for (var l_継ぎ目なしの番号 = 0; l_継ぎ目なしの番号 < this._継ぎ目なし.Length; l_継ぎ目なしの番号++)
            {
                this._継ぎ目なし[l_継ぎ目なしの番号] += p_他._継ぎ目なし[l_継ぎ目なしの番号];
                this._継ぎ目あり[l_継ぎ目なしの番号] += p_他._継ぎ目あり[l_継ぎ目なしの番号];
            }

            this._明細.AddRange(p_他._明細);
        }

        /// <summary>
        /// 連続ごとの位置を TSV に書き出す
        /// </summary>
        /// <param name="p_パス">書き出し先</param>
        public void V_書き出し(string p_パス)
        {
            using var l_書き込み = new StreamWriter(p_パス);
            l_書き込み.WriteLine(C_項目_name_start_end_windows_junction_cov_in_cov_flank);
            foreach (var (l_名前, l_開始, l_終了, l_Is継ぎ目, l_内側, l_外側) in this._明細)
            {
                l_書き込み.WriteLine(FormattableString.Invariant($"{l_名前}\t{l_開始}\t{l_終了}\t{l_終了 - l_開始 + 1}\t{(l_Is継ぎ目 ? 1 : 0)}\t{l_内側}\t{l_外側}"));
            }
        }

        /// <summary>
        /// 度数をログへ出す
        /// </summary>
        /// <param name="p_k長">持ち越し元の k</param>
        public void V_出力(int p_k長)
        {
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 未観測 r-mer の連続長 k={p_k長} 継ぎ目なし: {Get_文字列(this._継ぎ目なし)}"));
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 未観測 r-mer の連続長 k={p_k長} 継ぎ目あり: {Get_文字列(this._継ぎ目あり)}"));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 長さが入る区間の番号
        /// </summary>
        /// <param name="p_長さ">窓の数 (1 以上)</param>
        /// <returns></returns>
        private static int Get_区間番号(int p_長さ)
        {
            if (p_長さ <= C_個別に数える上限)
            {
                return p_長さ - 1;
            }

            for (var l_まとめる区間の上端の番号 = 0; l_まとめる区間の上端の番号 < C_まとめる区間の上端.Length; l_まとめる区間の上端の番号++)
            {
                if (p_長さ <= C_まとめる区間の上端[l_まとめる区間の上端の番号])
                {
                    return C_個別に数える上限 + l_まとめる区間の上端の番号;
                }
            }

            return C_個別に数える上限 + C_まとめる区間の上端.Length - 1;
        }

        /// <summary>
        /// 度数を「長さ:本数」の並びにする (0 本の区間は省く)
        /// </summary>
        /// <param name="p_表"></param>
        /// <returns></returns>
        private static string Get_文字列(long[] p_表)
        {
            var l_文 = new StringBuilder();
            for (var l_表の番号 = 0; l_表の番号 < p_表.Length; l_表の番号++)
            {
                if (p_表[l_表の番号] == 0L)
                {
                    continue;
                }

                string l_ラベル;
                if (l_表の番号 < C_個別に数える上限)
                {
                    l_ラベル = FormattableString.Invariant($"{l_表の番号 + 1}");
                }
                else
                {
                    var l_まとめた区間 = l_表の番号 - C_個別に数える上限;
                    var l_下端 = (l_まとめた区間 == 0 ? C_個別に数える上限 : C_まとめる区間の上端[l_まとめた区間 - 1]) + 1;
                    l_ラベル = C_まとめる区間の上端[l_まとめた区間] == int.MaxValue ? FormattableString.Invariant($"{l_下端}+") : FormattableString.Invariant($"{l_下端}-{C_まとめる区間の上端[l_まとめた区間]}");
                }

                _ = l_文.Append(FormattableString.Invariant($"{l_ラベル}:{p_表[l_表の番号]} "));
            }

            return l_文.Length == 0 ? C_項目_なし : l_文.ToString().TrimEnd();
        }

        #endregion
    }
}
