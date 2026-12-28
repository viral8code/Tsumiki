using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 今の実行で配列に置いたリードを、同じリードのファイルを数える段に貸す
    /// </summary>
    internal static class PlacedReadStore
    {
        #region 内部変数

        /// <summary>
        /// 置いたリードと、その元のファイルの絶対パス、まだ無ければ null
        /// </summary>
        private static (string[] A_パス群, 置いたリード A_置いたリード)? _今の分;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 組み上がった配列にリードを置いて、貸せるようにする (品質の下限で N に変わる塩基があるか、控えが無ければ何もしない)
        /// </summary>
        /// <param name="p_引数">リードのファイルを持つ設定</param>
        /// <param name="p_FASTAパス">リードを置く配列</param>
        /// <param name="p_k長">配列を組んだ k (記録に使う)</param>
        public static void V_登録(Parameters p_引数, string p_FASTAパス, int p_k長)
        {
            V_消去();
            var l_ファイル群 = KmerCounting.Get_ファイル群(p_引数);
            if (!Has使える控え(l_ファイル群))
            {
                return;
            }

            using var l_計測 = new StageTimer($"read-place k={p_k長}");
            var l_パス群 = l_ファイル群.Select(static x => Path.GetFullPath(x.A_パス)).ToArray();
            var l_置いたリード = ReadPlacer.Get_置いた結果(FastaReader.Get_全エントリ(p_FASTAパス).Select(static x => x.A_配列), l_パス群, Math.Max(1, p_引数.A_スレッド数));
            _今の分 = (l_パス群, l_置いたリード);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[ReadPlace] k={p_k長}: {l_置いたリード.A_置いた本数:N0} read(s) placed, {l_置いたリード.A_残りの割合:P1} of bases left"));
        }

        /// <summary>
        /// 同じファイルの並びのリードを置いた結果
        /// </summary>
        /// <param name="p_ファイル群">リードのファイルのパスと Phred オフセット</param>
        /// <returns>置いていないか、使えなければ null</returns>
        public static 置いたリード? Get_使える分(IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            return _今の分 is { } l_今の分 && l_今の分.A_パス群.SequenceEqual(p_ファイル群.Select(static x => Path.GetFullPath(x.A_パス))) && Has使える控え(p_ファイル群) ? l_今の分.A_置いたリード : null;
        }

        /// <summary>
        /// 置いた結果を手放し、残りのリードの控えを消す
        /// </summary>
        public static void V_消去()
        {
            foreach (var l_パス in _今の分?.A_置いたリード.A_残りの控えパス群 ?? [])
            {
                中間データ置き場.V_削除(l_パス);
            }

            _今の分 = null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どのファイルにも控えがあり、品質の下限で N に変わる塩基が無いか
        /// </summary>
        /// <param name="p_ファイル群"></param>
        /// <returns></returns>
        private static bool Has使える控え(IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群)
        {
            return p_ファイル群.All(static x => 塩基列控え.Get_品質の下限を満たす控えの塩基列(x.A_パス, x.A_Phredオフセット + ConfigurationManager.A_実行時引数.A_クオリティカットオフ) is not null);
        }

        #endregion
    }
}
