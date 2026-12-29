using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.IO
{
    /// <summary>
    /// 組み立ての前に、渡されたリードのファイルが使えるものかを確かめる
    /// </summary>
    internal static class InputReadChecker
    {
        #region 定数

        /// <summary>
        /// FASTQ の見出しの印
        /// </summary>
        private const char C_FASTQの印 = '@';

        /// <summary>
        /// FASTA の見出しの印
        /// </summary>
        private const char C_FASTAの印 = '>';

        /// <summary>
        /// ペアの 2 つのファイルが同じ中身かを見る、先頭のリードの本数
        /// </summary>
        private const int C_比べるリード数 = 100;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 使えないファイルがあれば、理由を付けて止める
        /// </summary>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        public static void V_確かめる(IEnumerable<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            foreach (var (l_順リード, l_逆リード) in p_ライブラリ群)
            {
                V_確かめる_形式(l_順リード);
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    continue;
                }

                V_確かめる_形式(l_逆リード);
                if (Is先頭が同じ(l_順リード, l_逆リード))
                {
                    throw new InvalidDataException(Messages.Get_文言(メッセージID.入力_ペアが同じ中身, l_順リード, l_逆リード));
                }
            }
        }

        /// <summary>
        /// ペアの 2 本の名前がそろっているかを確かめ、そろっていなければ例外にする
        /// </summary>
        /// <param name="p_順リードのパス">順リードのパス</param>
        /// <param name="p_逆リードのパス">逆リードのパス</param>
        /// <param name="p_本目">ファイルの先頭から何本目か</param>
        /// <param name="p_順リードのID">順リードの ID</param>
        /// <param name="p_逆リードのID">逆リードの ID</param>
        public static void V_確かめる_名前(string p_順リードのパス, string p_逆リードのパス, long p_本目, string p_順リードのID, string p_逆リードのID)
        {
            if (!Util.Isペアの名前(p_順リードのID, p_逆リードのID))
            {
                throw new InvalidDataException(Messages.Get_文言(メッセージID.入力_ペアの名前が違う, p_順リードのパス, p_逆リードのパス, p_本目, p_順リードのID, p_逆リードのID));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードが 1 本以上ある FASTQ かを、最初の行で確かめる
        /// </summary>
        /// <param name="p_パス">リードのファイル</param>
        private static void V_確かめる_形式(string p_パス)
        {
            using var l_読み込み = new FastqReader(p_パス);
            var l_行 = l_読み込み.Get_最初の行() ?? throw new InvalidDataException(Messages.Get_文言(メッセージID.入力_リードが無い, p_パス));
            if (l_行[0] != C_FASTQの印)
            {
                throw new InvalidDataException(Messages.Get_文言(l_行[0] == C_FASTAの印 ? メッセージID.入力_FASTA : メッセージID.入力_FASTQでない, p_パス));
            }
        }

        /// <summary>
        /// 先頭のリードの配列が、2 つのファイルですべて同じか
        /// </summary>
        /// <param name="p_順リード">リード 1 のファイル</param>
        /// <param name="p_逆リード">リード 2 のファイル</param>
        /// <returns>比べた配列がすべて同じなら true</returns>
        private static bool Is先頭が同じ(string p_順リード, string p_逆リード)
        {
            using var l_読み込み1 = new FastqReader(p_順リード);
            using var l_読み込み2 = new FastqReader(p_逆リード);
            var l_Is同じ = true;
            for (var l_本目 = 0; l_本目 < C_比べるリード数 && l_読み込み1.Has続き() && l_読み込み2.Has続き(); l_本目++)
            {
                var (l_順のID, l_順, _) = l_読み込み1.Get_次のレコード();
                var (l_逆のID, l_逆, _) = l_読み込み2.Get_次のレコード();
                V_確かめる_名前(p_順リード, p_逆リード, l_本目 + 1L, l_順のID, l_逆のID);
                l_Is同じ &= l_順 == l_逆;
            }

            return l_Is同じ;
        }

        #endregion
    }
}
