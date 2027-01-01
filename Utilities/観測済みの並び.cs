using System.Runtime.CompilerServices;
using Tsumiki.Commons;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 前に調べた配列の、リードに現れない r-mer の位置を覚えておき、次の配列では変わった所だけを調べる
    /// </summary>
    internal static class 観測済みの並び
    {
        #region 内部変数

        /// <summary>
        /// 最後に調べた配列群と、そのときのリード
        /// </summary>
        private static (string A_リードの印, 既知の並び A_並び)? _前の分;

        /// <summary>
        /// 検証器ごとに、使える前の分 (使えるかを配列ごとに確かめ直さないための控え)
        /// </summary>
        private static ConditionalWeakTable<RepeatRMerVerifier, StrongBox<既知の並び?>> _検証器ごとの前の分 = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 今の実行のリードで調べた分があれば返す
        /// </summary>
        /// <param name="p_r長">r-mer の長さ</param>
        /// <returns>無ければ null</returns>
        public static 既知の並び? Get_前の分(int p_r長)
        {
            return _前の分 is { } l_前の分 && l_前の分.A_並び.A_窓の長さ == p_r長 && l_前の分.A_リードの印 == Get_リードの印() ? l_前の分.A_並び : null;
        }

        /// <summary>
        /// 検証器のリードで調べた分があれば返す (1 つの検証器では、初めに調べた答えを使い続ける)
        /// </summary>
        /// <param name="p_検証器">リードの r-mer</param>
        /// <param name="p_r長">r-mer の長さ</param>
        /// <returns>無ければ null</returns>
        public static 既知の並び? Get_前の分(RepeatRMerVerifier p_検証器, int p_r長)
        {
            return _検証器ごとの前の分.GetValue(p_検証器, _ => new StrongBox<既知の並び?>(Get_前の分(p_r長))).Value;
        }

        /// <summary>
        /// 調べた配列群を、次に使えるように覚える
        /// </summary>
        /// <param name="p_配列群">配列と、リードに現れた窓の印</param>
        /// <param name="p_r長">r-mer の長さ</param>
        public static void V_覚える(IReadOnlyList<(string A_配列, ulong[] A_答え)> p_配列群, int p_r長)
        {
            _前の分 = Get_リードの印() is { } l_印 && 既知の並び.Get_作成(p_配列群, p_r長) is { } l_並び ? (l_印, l_並び) : null;
            _検証器ごとの前の分 = [];
        }

        /// <summary>
        /// リードに現れない r-mer の連続した範囲を集める (前の分と同じ並びの所は、前の答えを写す)
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_検証器">リードの r-mer</param>
        /// <param name="p_前の分">前に調べた分、無ければ null</param>
        /// <param name="p_r長">r-mer の長さ</param>
        /// <param name="p_作業域">詰めた配列を置く領域</param>
        /// <returns>範囲 (窓の始まりと終わり、両端を含む) の並び</returns>
        public static List<(int A_開始, int A_終了)> Get_未観測の連続範囲(string p_配列, RepeatRMerVerifier p_検証器, 既知の並び? p_前の分, int p_r長, ref ulong[] p_作業域)
        {
            List<(int A_開始, int A_終了)> l_範囲 = [];
            if (p_前の分 is null)
            {
                p_検証器.V_収集_未観測の連続範囲(p_配列, 1, l_範囲);
                return l_範囲;
            }

            var l_窓数 = p_配列.Length - p_r長 + 1;
            var l_読み手 = p_前の分.Get_読み手(p_配列, ref p_作業域);
            var l_調べる開始 = 0;
            for (var l_窓 = 0; l_窓 < l_窓数;)
            {
                var l_終わり = l_読み手.Get_続く窓の終わり(l_窓, out var l_答え);
                if (l_答え is { } l_Is観測済み)
                {
                    V_収集_途中だけ(p_配列, p_検証器, p_r長, l_調べる開始, l_窓, l_範囲);
                    l_調べる開始 = l_終わり;
                    if (!l_Is観測済み)
                    {
                        V_繋いで足す(l_範囲, l_窓, l_終わり - 1);
                    }
                }

                l_窓 = l_終わり;
            }

            V_収集_途中だけ(p_配列, p_検証器, p_r長, l_調べる開始, l_窓数, l_範囲);
            return l_範囲;
        }

        /// <summary>
        /// 範囲に入らない窓に印を付けた答えを作る
        /// </summary>
        /// <param name="p_塩基数">配列の長さ</param>
        /// <param name="p_r長">r-mer の長さ</param>
        /// <param name="p_未観測の範囲">リードに現れない窓の範囲</param>
        /// <returns>リードに現れた窓の印</returns>
        public static ulong[] Get_答え(int p_塩基数, int p_r長, IReadOnlyList<(int A_開始, int A_終了)> p_未観測の範囲)
        {
            var l_答え = new ulong[既知の並び.Get_答えの語数(p_塩基数)];
            var l_窓 = 0;
            foreach (var (l_開始, l_終了) in p_未観測の範囲)
            {
                for (; l_窓 < l_開始; l_窓++)
                {
                    既知の並び.V_付ける_答え(l_答え, l_窓);
                }

                l_窓 = l_終了 + 1;
            }

            for (; l_窓 <= p_塩基数 - p_r長; l_窓++)
            {
                既知の並び.V_付ける_答え(l_答え, l_窓);
            }

            return l_答え;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 一部の窓だけを検証器で調べて、範囲に足す
        /// </summary>
        /// <param name="p_配列">調べる配列</param>
        /// <param name="p_検証器">リードの r-mer</param>
        /// <param name="p_r長">r-mer の長さ</param>
        /// <param name="p_開始">調べる窓の始まり</param>
        /// <param name="p_終わり">調べる窓の終わり (含まない)</param>
        /// <param name="p_範囲">足す先</param>
        private static void V_収集_途中だけ(string p_配列, RepeatRMerVerifier p_検証器, int p_r長, int p_開始, int p_終わり, List<(int A_開始, int A_終了)> p_範囲)
        {
            if (p_開始 >= p_終わり)
            {
                return;
            }

            List<(int A_開始, int A_終了)> l_途中の範囲 = [];
            p_検証器.V_収集_未観測の連続範囲(p_配列.Substring(p_開始, p_終わり - p_開始 + p_r長 - 1), 1, l_途中の範囲);
            foreach (var (l_開始, l_終了) in l_途中の範囲)
            {
                V_繋いで足す(p_範囲, p_開始 + l_開始, p_開始 + l_終了);
            }
        }

        /// <summary>
        /// 範囲を足す (前の範囲のすぐ後ろなら、前の範囲を延ばす)
        /// </summary>
        /// <param name="p_範囲">足す先</param>
        /// <param name="p_開始">窓の始まり</param>
        /// <param name="p_終了">窓の終わり (含む)</param>
        private static void V_繋いで足す(List<(int A_開始, int A_終了)> p_範囲, int p_開始, int p_終了)
        {
            if (p_範囲.Count > 0 && p_範囲[^1].A_終了 + 1 == p_開始)
            {
                p_範囲[^1] = (p_範囲[^1].A_開始, p_終了);
                return;
            }

            p_範囲.Add((p_開始, p_終了));
        }

        /// <summary>
        /// 今の実行のリードを見分ける印 (入力のパスと、長さと、更新時刻)
        /// </summary>
        /// <returns>入力が無ければ null</returns>
        private static string? Get_リードの印()
        {
            var l_情報群 = ConfigurationManager.A_実行時引数.A_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード }).Where(static x => !string.IsNullOrWhiteSpace(x)).Select(static x => new FileInfo(x)).ToArray();
            return l_情報群.Length == 0 ? null : string.Join('\n', l_情報群.Select(static x => x.Exists ? FormattableString.Invariant($"{x.FullName}\t{x.Length}\t{x.LastWriteTimeUtc.Ticks}") : x.FullName));
        }

        #endregion
    }
}
