using Tsumiki.Commons;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Cores.Evaluation
{
    /// <summary>
    /// 複数のアセンブリ候補から 1 つを選ぶ
    /// </summary>
    internal static class AssemblySelector
    {
        #region 定数

        /// <summary>
        /// 項目 selected
        /// </summary>
        private const string C_項目_selected = " <- selected";

        /// <summary>
        /// 足切りに使う完全性の許容差
        /// </summary>
        public const double C_完全性の許容差 = 0.01D;

        /// <summary>
        /// 足切りに使う正確性の許容差
        /// </summary>
        public const double C_正確性の許容差 = 0.05D;

        /// <summary>
        /// 完全性・正確性で同点とみなす差
        /// </summary>
        public const double C_同点とみなす差 = 0.005D;

        /// <summary>
        /// 最良の NG50 に対して、この割合だけ短い NG50 までは乗り換えの候補にする (NG50 は継ぎ目 1 つで大きく動くため)
        /// </summary>
        public const double C_NG50で同点とみなす割合 = 0.2D;

        /// <summary>
        /// NG50 が最良の候補から乗り換えるのに要る、完全性の差 (揺らぎの範囲の差では乗り換えない)
        /// </summary>
        public const double C_乗り換えに要る完全性の差 = 0.0025D;

        /// <summary>
        /// 骨格の k を選ぶときに、NG50 が最良の候補から乗り換えるのに要る完全性の差
        /// </summary>
        public const double C_骨格の乗り換えに要る完全性の差 = 0.001D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 候補から最良のものを選ぶ
        /// </summary>
        /// <param name="p_候補">候補</param>
        /// <param name="p_Is骨格">骨格の k を選ぶなら真 (環は本数で比べず、ゲノムに占める割合の段で比べる)</param>
        /// <returns>候補が空なら null</returns>
        public static (アセンブリ実行結果 A_実行結果, アセンブリ評価 A_評価)? Get_最良(IReadOnlyList<(アセンブリ実行結果 A_実行結果, アセンブリ評価 A_評価)> p_候補, bool p_Is骨格 = false)
        {
            if (p_候補.Count == 0)
            {
                return null;
            }

            if (p_候補.Count == 1)
            {
                return p_候補[0];
            }

            var l_最良の完全性 = p_候補.Max(x => x.A_評価.A_完全性);
            var l_最良の正確性 = p_候補.Max(x => x.A_評価.A_正確性);
            var l_残った候補 = p_候補.Where(x => x.A_評価.A_完全性 >= l_最良の完全性 - C_完全性の許容差).Where(x => x.A_評価.A_正確性 >= l_最良の正確性 - C_正確性の許容差).ToList();
            if (l_残った候補.Count == 0)
            {
                l_残った候補 = [.. p_候補];
            }

            var l_完全性の段 = Get_段表(l_残った候補.Select(x => x.A_評価.A_完全性));
            var l_正確性の段 = Get_段表(l_残った候補.Select(x => x.A_評価.A_正確性));
            var l_環状化率の段 = Get_段表(l_残った候補.Select(x => x.A_評価.A_環状化率));
            var l_最上段 = l_残った候補.GroupBy(x => (p_Is骨格 ? 0 : -x.A_評価.A_環状本数, p_Is骨格 ? l_環状化率の段[x.A_評価.A_環状化率] : -x.A_評価.A_環状化率, l_完全性の段[x.A_評価.A_完全性], l_正確性の段[x.A_評価.A_正確性])).OrderBy(x => x.Key).First().ToList();
            var l_NG50で最良 = l_最上段.OrderByDescending(x => x.A_評価.A_NG50).ThenByDescending(x => x.A_評価.A_完全性).ThenByDescending(x => x.A_評価.A_正確性).First();
            var l_NG50の下限 = l_NG50で最良.A_評価.A_NG50 * (1D - C_NG50で同点とみなす割合);
            return l_最上段.Where(x => x.A_評価.A_NG50 >= l_NG50の下限 && x.A_評価.A_完全性 >= l_NG50で最良.A_評価.A_完全性 + (p_Is骨格 ? C_骨格の乗り換えに要る完全性の差 : C_乗り換えに要る完全性の差)).OrderByDescending(x => x.A_評価.A_完全性).ThenByDescending(x => x.A_評価.A_正確性).ThenByDescending(x => x.A_評価.A_NG50).ThenByDescending(x => x.A_実行結果.A_k長).FirstOrDefault(l_NG50で最良);
        }

        /// <summary>
        /// 統合で NG50 が縮まずに本数が減り、環状の配列と完全性・正確性が揺らぎの範囲に収まっているかを返す
        /// </summary>
        /// <param name="p_統合前">統合する前の評価</param>
        /// <param name="p_統合後">統合した後の評価</param>
        /// <returns>本数だけが減ったとみなすなら真</returns>
        public static bool Is本数だけ減った(アセンブリ評価 p_統合前, アセンブリ評価 p_統合後)
        {
            return p_統合後.A_本数 < p_統合前.A_本数
                && p_統合後.A_NG50 >= p_統合前.A_NG50
                && p_統合後.A_環状本数 >= p_統合前.A_環状本数
                && p_統合後.A_環状化率 >= p_統合前.A_環状化率
                && p_統合前.A_完全性 - p_統合後.A_完全性 < C_乗り換えに要る完全性の差
                && p_統合前.A_正確性 - p_統合後.A_正確性 <= C_同点とみなす差;
        }

        /// <summary>
        /// 値ごとの段を、良い順に並べて隣との差が同点幅を超えたところで切って作る
        /// </summary>
        /// <param name="p_値群">候補の値</param>
        /// <returns>値から段を引く表</returns>
        public static Dictionary<double, int> Get_段表(IEnumerable<double> p_値群)
        {
            var l_降順 = p_値群.Distinct().OrderByDescending(x => x).ToList();
            Dictionary<double, int> l_表 = [];
            var l_段 = 0;
            for (var l_降順の番号 = 0; l_降順の番号 < l_降順.Count; l_降順の番号++)
            {
                if (l_降順の番号 > 0 && l_降順[l_降順の番号 - 1] - l_降順[l_降順の番号] > C_同点とみなす差)
                {
                    l_段++;
                }

                l_表[l_降順[l_降順の番号]] = l_段;
            }

            return l_表;
        }

        /// <summary>
        /// 候補の一覧を出力する
        /// </summary>
        /// <param name="p_候補"></param>
        /// <param name="p_採用したもの"></param>
        public static void V_出力_候補一覧(IReadOnlyList<(アセンブリ実行結果 A_実行結果, アセンブリ評価 A_評価)> p_候補, アセンブリ実行結果 p_採用したもの)
        {
            Logger.V_出力(メッセージID.候補一覧の見出し);
            foreach (var (l_実行結果, l_評価) in p_候補.OrderBy(x => x.A_実行結果.A_k長))
            {
                var l_印 = l_実行結果.A_k長 == p_採用したもの.A_k長 ? C_項目_selected : string.Empty;
                Logger.V_出力(メッセージID.候補一覧の明細, l_実行結果.A_k長, l_評価, l_印);
            }
        }

        #endregion
    }
}
