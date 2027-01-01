using System.Globalization;
using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Evidence;
using Tsumiki.Cores.Pipeline;
using Tsumiki.IO;
using Tsumiki.Models.Evidence;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Scaffolding
{
    /// <summary>
    /// 全リードのペアで端どうしの相手を決め、その間を局所組み立てで一意に埋められたときだけ繋ぐ<br/>
    /// 配列 i の順向きを頂点 2i、逆相補を頂点 2i+1 とする<br/>
    /// 辺 u→x は、u の右端の後ろに x を (x の向きのまま) 続けること
    /// </summary>
    internal static class PairBridgeFiller
    {
        #region 定数

        /// <summary>
        /// 対象とする配列の最短長
        /// </summary>
        private const int C_対象の最短長 = 500;

        /// <summary>
        /// 種を取る、頂点の右端の窓の長さ (配列の末尾から)、および票を数える距離の上限
        /// </summary>
        private const int C_窓長 = 1000;

        /// <summary>
        /// ほかの k で繋いだ所のログに出す、両脇の配列の長さ<br/>
        /// 評価のあとで、最終配列の中の場所を探すのに使う
        /// </summary>
        private const int C_ログの脇の長さ = 60;

        /// <summary>
        /// 種の k-mer の長さ
        /// </summary>
        private const int C_種長 = 25;

        /// <summary>
        /// 印を並べる 1 語のビット数
        /// </summary>
        private const int C_語のビット数 = 64;

        /// <summary>
        /// 挿入長を決めるのに要る標本数の下限
        /// </summary>
        private const int C_挿入長の最少標本数 = 100;

        /// <summary>
        /// 挿入長の標本として認める上限
        /// </summary>
        private const int C_挿入長の上限 = 2000;

        /// <summary>
        /// 相手を決める票数の下限
        /// </summary>
        private const int C_要るペア数 = 5;

        /// <summary>
        /// 端が反復の出口の辺を繋ぐのに要る、反復の写しを見分ける票数の下限 (票数がこれより少ない辺では、すべての票)
        /// </summary>
        private const int C_写しを見分けるのに要るペア数 = 3;

        /// <summary>
        /// 票の少ない辺だけの橋渡しで、相手を決める票数の下限<br/>
        /// 首位が次点の C_首位の優勢比 倍以上で、両端の次点が C_票の少ない辺で許す次点の票 以下の辺だけを扱う
        /// </summary>
        private const int C_票の少ない辺に要るペア数 = 2;

        /// <summary>
        /// 首位の票が次点の何倍以上か
        /// </summary>
        private const int C_首位の優勢比 = 3;

        /// <summary>
        /// 局所組み立てに使う、端のアンカーの長さ
        /// </summary>
        private const int C_アンカー長 = 300;

        /// <summary>
        /// 局所組み立ての文脈長
        /// </summary>
        private const int C_局所k = 63;

        /// <summary>
        /// 局所組み立ての長さの余裕幅
        /// </summary>
        private const int C_長さの余裕幅 = 100;

        /// <summary>
        /// 1 つの辺に集める局所リードの上限
        /// </summary>
        private const int C_局所リード数の上限 = 4_000;

        /// <summary>
        /// 埋められない繋ぎ目を未確認の印 (N) で繋ぐのに要る、首位の票数の下限<br/>
        /// 埋めて繋ぐより強い証拠があるときだけにする
        /// </summary>
        private const int C_印で繋ぐのに要るペア数 = 10;

        /// <summary>
        /// 票が C_印で繋ぐのに要るペア数 に届かない候補の辺を印で繋ぐとき、両端で許す次点の票数の上限<br/>
        /// 競う相手がほぼ無い端どうしだけを繋ぐ
        /// </summary>
        internal const int C_票の少ない辺で許す次点の票 = 1;

        /// <summary>
        /// 票の少ない反復の端の辺を長さ不明のギャップで繋ぐとき、ペアの間の見込みで許す端どうしの重なりの上限<br/>
        /// これより長く重なる見込みなら、端の共有は 1 つの写しを両側に持つ形かもしれず、繋ぐと写しが 2 回並ぶ
        /// </summary>
        internal const int C_票の少ない反復の端で許す重なりの見込み = 100;

        /// <summary>
        /// ほかの繋ぎ方で繋がらなかった反復の端を長さ不明のギャップで繋ぐのに要る、票数の、両端の次点の票に対する比
        /// </summary>
        private const int C_反復の端に要る優勢比 = 10;

        /// <summary>
        /// 未確認の繋ぎ目を N 列で繋ぐときの、N の最小数
        /// </summary>
        private const int C_N列の最小数 = 10;

        /// <summary>
        /// N 列で繋ぐとき、左の片の末尾と右の片の先頭を削る長さ (削った分は N 列で埋める)
        /// </summary>
        private const int C_N列の両側で削る長さ = 30;

        /// <summary>
        /// 両側の片の端を削るのに要る、左右どちらの片の長さの下限 (未満なら削らない)
        /// </summary>
        private const int C_削るのに要る片の長さ = 500;

        /// <summary>
        /// 反復の端を調べる長さ (u の末尾、x の先頭)
        /// </summary>
        internal const int C_反復を調べる長さ = 500;

        /// <summary>
        /// 反復の端と見なすまでに、両方に共有してよい 25-mer の数
        /// </summary>
        private const int C_共有を許す数 = 2;

        /// <summary>
        /// 反復の端の組を、短い反復として長さ不明のギャップ (N の列) で繋ぐのに要る首位の票数の下限
        /// </summary>
        private const int C_短い反復で繋ぐのに要るペア数 = 10;

        /// <summary>
        /// 共有する 25-mer が、u の末尾・x の先頭の端からこの長さ以内にだけあれば、短い反復 (挿入長より短い縦列反復など) とみなす
        /// </summary>
        private const int C_短い反復とみなす長さ = 400;

        /// <summary>
        /// 配列の一致による重なりを探すときの、u の末尾の窓の長さ
        /// </summary>
        private const int C_重なりを探す窓長 = 301;

        /// <summary>
        /// 配列の一致による重なりを探すときの k 長 (重なりの上限は k - 1)
        /// </summary>
        private const int C_重なりを探すk長 = 135;

        /// <summary>
        /// 端の窓の密度が基準の密度の何倍を超えたら、多コピーの片と見なして繋がないか
        /// </summary>
        private const double C_多コピーとみなす密度の比 = 1.8;

        /// <summary>
        /// 多コピーとみなすのに要る、u の右端の窓と x の左端の窓の密度の比 (大きいほう / 小さいほう)。両側が一緒に濃いのは被覆の偏りとみる
        /// </summary>
        private const double C_多コピーとみなす両側の密度の比 = 2.0;

        /// <summary>
        /// 多コピーの端の形の辺でも、濃い端を持つ配列がこの長さ以上 (両端の窓が重ならない) なら、反対の端の濃さで被覆の偏りかを見る
        /// </summary>
        private const int C_片端だけ濃い配列の最短長 = 2 * C_窓長;

        /// <summary>
        /// 片端だけ濃い長い配列と見なす、濃い端の窓の密度の基準に対する比の上限。これより濃い端は反復の写しが端に入った形とみる
        /// </summary>
        private const double C_片端だけ濃いとみなす密度の比の上限 = 4.0;

        /// <summary>
        /// 多コピーの検査の基準の密度を作るのに要る、長さ C_窓長 以上の頂点の数の下限 (未満なら検査しない)
        /// </summary>
        private const int C_多コピーの判定に要る頂点数 = 10;

        /// <summary>
        /// 票の下限を両端の濃さに比例させるのに要る、薄いほうの端の窓の密度の基準に対する比の下限 (コピー数 1 と 2 の中間)。これ未満の端は比例させない
        /// </summary>
        private const double C_票を濃さに比例させる比の下限 = 1.5;

        /// <summary>
        /// 局所組み立てで埋めた配列を、両端の一致による重なりの 2 つの写しと繋いで確かめるとき、写しの外に含める塩基数<br/>
        /// 写しの外の塩基まで含めないと、縦の反復の中だけのリードでも出てくる
        /// </summary>
        private const int C_埋め方を確かめる余白 = 1;

        /// <summary>
        /// 局所組み立てで埋めた配列を、両端の一致による重なりの 2 つの写しと繋いで確かめるとき、繋いだ配列がリードに出てくるのに要る数
        /// </summary>
        private const int C_埋め方の支持数の下限 = 2;

        /// <summary>
        /// u の末尾と x の先頭の共有を、2 つの端の重なりとみなすのに要る、共有する 25-mer の数
        /// </summary>
        private const int C_端の重なりに要る種数 = 10;

        /// <summary>
        /// 2 つの端の重なりとみなすとき、共有する 25-mer が x の先頭と u の端に届いていなければならない範囲 (端の読み違いを許す長さ)
        /// </summary>
        private const int C_端の重なりの端の余白 = 50;

        /// <summary>
        /// 端の重なりを削って埋めた配列をリードで確かめるとき、両側の片から含める塩基数
        /// </summary>
        private const int C_削って埋めた形を確かめる余白 = 16;

        /// <summary>
        /// 見込みの幅より長い道もある、端の重なりを削って埋めた配列をリードで確かめるとき、両側の片から含める塩基数
        /// </summary>
        private const int C_長い道もある埋め方を確かめる余白 = 30;

        /// <summary>
        /// 端の重なりを削って埋めた所で、見込みの幅の上限より長い道を探すとき、上限から先に探す長さの半分
        /// </summary>
        private const int C_長い道を探す幅 = 300;

        /// <summary>
        /// 見込みの幅の上限より長い道を、C_局所k のほかに探す k
        /// </summary>
        private const int C_長い道を探す小さいk = 41;

        /// <summary>
        /// 端の重なりの写しをリードで選ぶとき、確かめる窓の長さをリード長の何分の 1 にするか
        /// </summary>
        private const int C_写しを確かめる窓の分母 = 2;

        /// <summary>
        /// 縦の反復の片で繋ぐとき、片の窓の密度が基準の密度の何倍までか (超えれば、ほかの場所の写しも当たっているとみて繋がない)
        /// </summary>
        private const double C_縦の反復の片の密度の比の上限 = 10D;

        /// <summary>
        /// 縦の反復の片とみなすのに要る、ずらした自分と重なる長さの下限
        /// </summary>
        private const int C_縦の反復の重なりの下限 = 100;

        /// <summary>
        /// 縦の反復の片とみなすのに要る、ずらした自分との一致の割合の下限 (百分率)
        /// </summary>
        private const int C_縦の反復の一致の百分率 = 90;

        /// <summary>
        /// 百分率の分母
        /// </summary>
        private const int C_百分率の分母 = 100;

        /// <summary>
        /// 縦の反復の片で繋ぐ N 列の最小数<br/>
        /// N 100 個では、評価の整列が N を跨いで反復の別の写しに当たった
        /// </summary>
        internal const int C_縦の反復のN列の最小数 = 500;

        /// <summary>
        /// 反復を越えて繋ぐとき、短い多コピーの反復とみなす配列の長さの上限
        /// </summary>
        private const int C_越える反復の長さの上限 = 2 * C_窓長;

        /// <summary>
        /// 反復を越えて繋ぐとき、短い多コピーの反復とみなす、両端の窓の密度の比 (基準の密度に対する) の大きいほうの下限
        /// </summary>
        private const double C_越える反復の密度の比の下限 = 3D;

        /// <summary>
        /// 反復を越えて繋ぐのに要る、反復を挟む相手への票数の下限
        /// </summary>
        private const int C_越える票の下限 = 3;

        /// <summary>
        /// 種を 2 bit で詰めた値に残すマスク
        /// </summary>
        private const ulong C_種のマスク = (1UL << (2 * C_種長)) - 1UL;

        /// <summary>
        /// ほかの繋ぎ方で決まらない辺の局所組み立てで試す k (大きい順。大きいほど反復で道が分かれず、小さいほど浅い所に届く)
        /// </summary>
        private static readonly int[] C_残った辺で試すk群 = [151, 127, 111, 99, 87, 75, 63, 51, 41, 31, 21];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 全リードのペアで端どうしを結び、局所組み立てで間を埋めて配列を繋ぐ
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ライブラリ群">ペアの順リードと逆リードのファイルのパス (逆リードが空のものは飛ばす)</param>
        /// <param name="p_統計">橋渡しの統計</param>
        /// <param name="p_リード索引">配列の一致で決めた重なりをリードで確かめるときに呼ぶ、リードの索引を返す関数 (要るときだけ 1 回呼ぶ) 、無ければ確かめない</param>
        /// <param name="p_リード長">代表リード長、分からなければ 0 (確かめない)</param>
        /// <param name="p_ほかのkの配列群">反復の端と見なした辺を繋ぐのに使う、ほかの k の contig の配列 (大文字)。無ければ使わない</param>
        /// <param name="p_Is票の少ない辺だけ">
        /// 真なら、票が C_票の少ない辺に要るペア数 以上 C_印で繋ぐのに要るペア数 未満で両端に競う相手がほぼ無い候補の辺 (Is票の少ない辺を印で繋ぐ) だけを扱い、埋まらなければ N の列か長さ不明のギャップで繋ぐ (反復を越える辺・縦の反復の片・ほかの k は使わない)。票が C_要るペア数 未満の辺は、繋ぐ端の片が短くない (Is繋ぐ端の片が短い が偽) ものだけを扱う<br/>
        /// 偽なら、票の少ない辺は埋めるか畳めるときだけ繋ぐ
        /// </param>
        /// <returns>
        /// 繋いだ後の配列の ID と配列<br/>
        /// 繋がらなかった配列は元の順と ID のまま
        /// </returns>
        public static List<(string A_ID, string A_配列)> Get_繋いだ配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, out 橋渡し統計 p_統計, Func<ReadMinimizerIndex?>? p_リード索引 = null, int p_リード長 = 0, IReadOnlyList<string>? p_ほかのkの配列群 = null, bool p_Is票の少ない辺だけ = false)
        {
            var l_頂点 = Get_頂点群(p_配列群, out var l_対象);
            var l_表 = Get_種の索引(l_頂点, l_対象);
            var l_ふるい = new SeedSieve(l_表.Keys);
            var l_並列数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);

            var (l_標本, l_票, l_読んだ範囲, l_当たり数, l_窓に当たる組) = Get_1回目の集計(l_頂点, l_表, l_ふるい, p_ライブラリ群, l_並列数);
            if (l_標本.Count < C_挿入長の最少標本数)
            {
                p_統計 = default;
                return [.. p_配列群];
            }

            var l_挿入長 = StatsUtil.Get_中央値(l_標本);
            var l_見込みの下限 = l_挿入長 - StatsUtil.Get_分位点([.. l_標本.Order()], PairedDistanceModel.C_最長のフラグメント長の分位) - (2 * C_N列の両側で削る長さ);
            var l_候補全体 = p_Is票の少ない辺だけ ? [.. Get_候補の辺(l_票, l_挿入長, C_票の少ない辺に要るペア数).Where(x => Is票の少ない辺だけの橋渡しで扱う辺(x, l_頂点[x.A_u], l_頂点[x.A_x]))] : Get_候補の辺(l_票, l_挿入長, C_要るペア数);
            var l_多コピーの基準 = Get_多コピーの基準密度(l_当たり数, l_頂点);
            var l_Is反復を越える辺がある = !p_Is票の少ない辺だけ && Get_反復を越える辺群(l_頂点, l_当たり数, l_多コピーの基準, l_票, new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length], Enumerable.Repeat(-1, l_頂点.Length).ToArray()).Count > 0;
            if (l_候補全体.Count == 0 && !l_Is反復を越える辺がある)
            {
                p_統計 = new 橋渡し統計(l_挿入長, 0, 0, 0, 0, 0, 0, 0, 0);
                return [.. p_配列群];
            }

            var l_候補 = new List<候補の辺>();
            var l_重なり群 = new List<int?>();
            var l_削り群 = new List<(int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)?>();
            var l_反復の端の辺 = new List<(int A_u, int A_x)>();
            var l_多コピーの反復の端の数 = 0;
            var l_多コピーの端で除いた数 = 0;
            var l_短い反復の辺 = new List<候補の辺>();
            var l_入り組んだ反復の端の辺 = new List<候補の辺>();
            var l_票の少ない短い反復の辺 = new List<候補の辺>();
            var l_競う相手の無い反復の端の辺 = new List<候補の辺>();
            var l_多コピーの辺 = new List<(候補の辺 A_辺, bool A_Is反復の端)>();
            var l_片端だけ濃い数 = 0;
            var l_Is索引を作った = false;
            ReadMinimizerIndex? l_索引 = null;

            ReadMinimizerIndex? Get_索引()
            {
                if (p_リード索引 is not null && p_リード長 > 0 && !l_Is索引を作った)
                {
                    l_索引 = p_リード索引();
                    l_Is索引を作った = true;
                }

                return l_索引;
            }

            foreach (var l_辺 in l_候補全体)
            {
                if (Get_索引() is { } l_反復を見る索引 && Get_写しを見分ける票の数(l_辺, l_読んだ範囲, l_反復を見る索引, l_頂点, p_リード長) < Math.Min(l_辺.A_票数, C_写しを見分けるのに要るペア数))
                {
                    l_多コピーの端で除いた数++;
                    continue;
                }

                var l_u文字列 = l_頂点[l_辺.A_u];
                var l_x文字列 = l_頂点[l_辺.A_x];
                var l_重なり = Get_重なりの長さ(l_u文字列, l_x文字列);
                var l_Is票が見合わない = Is票が密度に見合わない(l_当たり数, l_頂点, l_辺.A_u, l_辺.A_x, l_多コピーの基準, l_辺.A_票数);
                var l_Is多コピーの形 = Is多コピーの端(l_当たり数, l_頂点, l_辺.A_u, l_辺.A_x, l_多コピーの基準);
                var l_Is片端だけ濃い = l_Is多コピーの形 && !l_Is票が見合わない && Is片端だけ濃い長い配列(l_当たり数, l_頂点, l_辺.A_u, l_辺.A_x, l_多コピーの基準);
                l_片端だけ濃い数 += l_Is片端だけ濃い ? 1 : 0;
                var l_Is多コピー = (l_Is多コピーの形 && !l_Is片端だけ濃い) || l_Is票が見合わない;
                if (Is反復の端(l_u文字列, l_x文字列, l_重なり))
                {
                    if (Is短い反復で繋ぐ辺(l_辺, l_u文字列, l_x文字列, l_重なり, l_Is多コピー))
                    {
                        if (Get_端の重なりの削り長(l_u文字列, l_x文字列) is { } l_短い反復の削り)
                        {
                            l_候補.Add(l_辺);
                            l_重なり群.Add(null);
                            l_削り群.Add(l_短い反復の削り);
                        }

                        l_短い反復の辺.Add(l_辺);
                    }
                    else if (!l_Is多コピー && Get_端の重なりの削り長(l_u文字列, l_x文字列) is { } l_削り)
                    {
                        l_候補.Add(l_辺);
                        l_重なり群.Add(null);
                        l_削り群.Add(l_削り);
                    }
                    else if (l_Is多コピー)
                    {
                        l_多コピーの反復の端の数++;
                        l_多コピーの辺.Add((l_辺, true));
                    }
                    else
                    {
                        l_反復の端の辺.Add((l_辺.A_u, l_辺.A_x));
                        if (l_辺.A_票数 >= C_印で繋ぐのに要るペア数 && Is短い側に競う相手が無い(l_辺.A_票数, l_u文字列.Length, l_x文字列.Length, l_辺.A_u端の次点, l_辺.A_x端の次点) && Is共有が入り組む(l_u文字列, l_x文字列))
                        {
                            l_入り組んだ反復の端の辺.Add(l_辺);
                        }
                        else if (p_Is票の少ない辺だけ && Is票の少ない反復の端を繋ぐ(l_辺.A_票数, l_辺.A_次点の票, l_辺.A_間の長さ) && Is短い反復の端(l_u文字列, l_x文字列, l_重なり))
                        {
                            l_票の少ない短い反復の辺.Add(l_辺);
                        }
                        else if (p_Is票の少ない辺だけ && Is競う相手の無い辺(l_辺.A_票数, l_辺.A_次点の票))
                        {
                            l_競う相手の無い反復の端の辺.Add(l_辺);
                        }
                    }

                    continue;
                }

                if (l_Is多コピー)
                {
                    l_多コピーの端で除いた数++;
                    l_多コピーの辺.Add((l_辺, false));
                    continue;
                }

                l_候補.Add(l_辺);
                l_重なり群.Add(l_重なり);
                l_削り群.Add(null);
            }

            var l_Isほかのkを使う = !p_Is票の少ない辺だけ && p_ほかのkの配列群 is { Count: > 0 } && p_リード索引 is not null && p_リード長 > 0;
            if (l_候補.Count == 0 && l_短い反復の辺.Count == 0 && (l_反復の端の辺.Count == 0 || !l_Isほかのkを使う) && !l_Is反復を越える辺がある && l_入り組んだ反復の端の辺.Count == 0 && l_票の少ない短い反復の辺.Count == 0 && l_競う相手の無い反復の端の辺.Count == 0)
            {
                p_統計 = new 橋渡し統計(l_挿入長, l_候補全体.Count, 0, 0, 0, 0, l_多コピーの反復の端の数 + l_反復の端の辺.Count, 0, l_多コピーの端で除いた数, A_片端だけ濃い端を多コピーとしなかった数: l_片端だけ濃い数);
                return [.. p_配列群];
            }

            (List<読取証拠>[] 読み, List<読取証拠>[] 片側の読み) l_読み = l_候補.Count == 0 ? ([], []) : Get_局所リード群(l_頂点, l_表, l_ふるい, l_窓に当たる組, p_ライブラリ群, l_候補, l_削り群, l_並列数);
            var (l_結果, l_判定, l_長い道) = l_候補.Count == 0 ? (Array.Empty<string?>(), Array.Empty<ギャップ充填判定>(), Array.Empty<bool>()) : Get_局所結果群(l_頂点, l_候補, l_削り群, l_読み);

            var l_出る = new (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[l_頂点.Length];
            var l_入る = new int[l_頂点.Length];
            Array.Fill(l_入る, -1);
            var l_埋めた数 = 0;
            var l_一意でない数 = 0;
            var l_届かない数 = 0;
            var l_印の数 = 0;
            var l_票の少ない辺を印で繋いだ数 = 0;
            var l_重なりで畳んだ数 = 0;
            var l_リードに無い重なりの数 = 0;
            var l_重なりと食い違う埋め方の数 = 0;
            var l_削って埋めた数 = 0;
            var l_写しで繋いだ数 = 0;
            var l_未確認の印 = Consts.未確認の繋ぎ目.ToString();

            for (var l_候補の番号 = 0; l_候補の番号 < l_候補.Count; l_候補の番号++)
            {
                var l_u = l_候補[l_候補の番号].A_u;
                var l_x = l_候補[l_候補の番号].A_x;
                var l_埋める配列 = l_結果[l_候補の番号];
                if (l_削り群[l_候補の番号] is { } l_削る長さ群)
                {
                    var l_Is埋めた = l_埋める配列 is not null
                        && !(Get_索引() is { } l_削りを確かめる索引 && Is削って埋めた形がリードに無い(l_削りを確かめる索引, l_頂点[l_u][..^l_削る長さ群.A_u側], l_埋める配列, l_頂点[l_x][l_削る長さ群.A_x側..], p_リード長))
                        && (!l_長い道[l_候補の番号] || Is長い道もある埋め方がリードにある(Get_索引(), l_頂点[l_u][..^l_削る長さ群.A_u側], l_埋める配列, l_頂点[l_x][l_削る長さ群.A_x側..], p_リード長));
                    var l_繋ぐ配列 = l_Is埋めた ? l_埋める配列 : l_埋める配列 is null && !l_短い反復の辺.Contains(l_候補[l_候補の番号]) && Get_索引() is { } l_写しの索引 ? Get_リードで選んだ写し(l_写しの索引, l_頂点[l_u], l_頂点[l_x], l_削る長さ群, p_リード長) : null;
                    if (l_繋ぐ配列 is not null)
                    {
                        if (l_Is埋めた)
                        {
                            l_削って埋めた数++;
                        }
                        else
                        {
                            l_写しで繋いだ数++;
                        }

                        l_出る[l_u] = (l_x, l_削る長さ群.A_u側, l_繋ぐ配列, l_削る長さ群.A_x側);
                        l_出る[l_x ^ 1] = (l_u ^ 1, l_削る長さ群.A_x側, Util.V_逆相補_曖昧塩基あり(l_繋ぐ配列), l_削る長さ群.A_u側);
                        l_入る[l_x] = l_u;
                        l_入る[l_u ^ 1] = l_x ^ 1;
                    }
                    else if (!l_短い反復の辺.Contains(l_候補[l_候補の番号]))
                    {
                        l_反復の端の辺.Add((l_u, l_x));
                        if (p_Is票の少ない辺だけ && Is票の少ない反復の端を繋ぐ(l_候補[l_候補の番号].A_票数, l_候補[l_候補の番号].A_次点の票, l_候補[l_候補の番号].A_間の長さ) && Is短い反復の端(l_頂点[l_u], l_頂点[l_x], Get_重なりの長さ(l_頂点[l_u], l_頂点[l_x])))
                        {
                            l_票の少ない短い反復の辺.Add(l_候補[l_候補の番号]);
                        }
                        else if (p_Is票の少ない辺だけ && Is競う相手の無い辺(l_候補[l_候補の番号].A_票数, l_候補[l_候補の番号].A_次点の票))
                        {
                            l_競う相手の無い反復の端の辺.Add(l_候補[l_候補の番号]);
                        }
                    }

                    continue;
                }

                if (l_埋める配列 is not null && !(l_重なり群[l_候補の番号] is { } l_一致の長さ && Get_索引() is { } l_確かめる索引 && Is重なりと食い違う埋め方(l_確かめる索引, l_頂点[l_u], l_埋める配列, l_頂点[l_x], l_一致の長さ, p_リード長)))
                {
                    l_埋めた数++;
                    l_出る[l_u] = (l_x, 0, l_埋める配列, 0);
                    l_出る[l_x ^ 1] = (l_u ^ 1, 0, Util.V_逆相補_曖昧塩基あり(l_埋める配列), 0);
                    l_入る[l_x] = l_u;
                    l_入る[l_u ^ 1] = l_x ^ 1;
                    continue;
                }

                if (l_埋める配列 is not null)
                {
                    l_重なりと食い違う埋め方の数++;
                }
                else if (l_判定[l_候補の番号] == ギャップ充填判定.一意でない)
                {
                    l_一意でない数++;
                }
                else
                {
                    l_届かない数++;
                }

                if (l_重なり群[l_候補の番号] is { } l_重なり長)
                {
                    if (Get_索引() is { } l_重なりを確かめる索引 && Scaffolder.Isリードに無い一致の重なり(l_重なりを確かめる索引, new StringBuilder(l_頂点[l_u][Math.Max(0, l_頂点[l_u].Length - C_窓長)..]), l_頂点[l_x], l_重なり長, p_リード長))
                    {
                        l_リードに無い重なりの数++;
                        l_出る[l_u] = (l_x, 0, l_未確認の印, 0);
                        l_出る[l_x ^ 1] = (l_u ^ 1, 0, l_未確認の印, 0);
                        l_入る[l_x] = l_u;
                        l_入る[l_u ^ 1] = l_x ^ 1;
                        continue;
                    }

                    l_重なりで畳んだ数++;
                    l_出る[l_u] = (l_x, 0, "", l_重なり長);
                    l_出る[l_x ^ 1] = (l_u ^ 1, l_重なり長, "", 0);
                    l_入る[l_x] = l_u;
                    l_入る[l_u ^ 1] = l_x ^ 1;
                    continue;
                }

                var l_Is票の少ない辺 = p_Is票の少ない辺だけ && Is票の少ない辺を印で繋ぐ(l_候補[l_候補の番号].A_票数, l_候補[l_候補の番号].A_次点の票);
                if (l_候補[l_候補の番号].A_間の長さ >= l_見込みの下限 && (l_候補[l_候補の番号].A_票数 >= C_印で繋ぐのに要るペア数 || l_Is票の少ない辺))
                {
                    var l_削る長さ = Math.Min(l_頂点[l_u].Length, l_頂点[l_x].Length) >= C_削るのに要る片の長さ ? C_N列の両側で削る長さ : 0;
                    var l_N列 = new string('N', Math.Max(C_N列の最小数, l_候補[l_候補の番号].A_間の長さ) + (2 * l_削る長さ));
                    l_印の数++;
                    l_票の少ない辺を印で繋いだ数 += l_Is票の少ない辺 ? 1 : 0;
                    l_出る[l_u] = (l_x, l_削る長さ, l_N列, l_削る長さ);
                    l_出る[l_x ^ 1] = (l_u ^ 1, l_削る長さ, l_N列, l_削る長さ);
                    l_入る[l_x] = l_u;
                    l_入る[l_u ^ 1] = l_x ^ 1;
                }
            }

            var l_短い反復で繋いだ数 = V_繋ぐ_長さ不明のギャップで(l_短い反復の辺, l_出る, l_入る);
            var l_ほかのkで繋いだ数 = l_Isほかのkを使う && l_反復の端の辺.Count > 0 && Get_索引() is { } l_ほかのkの索引 ? V_繋ぐ_ほかのkで反復の端(p_配列群, l_頂点, l_反復の端の辺, p_ほかのkの配列群!, l_ほかのkの索引, p_リード長, l_出る, l_入る) : 0;
            var l_反復の端から繋いだ数 = 0;
            var l_縦の反復の片で繋いだ数 = p_Is票の少ない辺だけ ? 0 : V_繋ぐ_縦の反復の片(l_頂点, l_当たり数, l_多コピーの基準, l_多コピーの辺, l_出る, l_入る, out l_反復の端から繋いだ数);
            var l_反復を越えて繋いだ数 = p_Is票の少ない辺だけ ? 0 : V_繋ぐ_反復を越えて(l_頂点, l_当たり数, l_多コピーの基準, l_票, l_出る, l_入る);
            var l_入り組んだ反復の端で繋いだ数 = V_繋ぐ_長さ不明のギャップで(l_入り組んだ反復の端の辺, l_出る, l_入る);
            var l_票の少ない短い反復で繋いだ数 = V_繋ぐ_長さ不明のギャップで(l_票の少ない短い反復の辺, l_出る, l_入る) + V_繋ぐ_反復の端を長さ不明のギャップで(l_競う相手の無い反復の端の辺, l_頂点, l_見込みの下限, l_出る, l_入る);
            l_票の少ない辺を印で繋いだ数 += l_票の少ない短い反復で繋いだ数;
            var l_残った辺を埋めた数 = Get_索引() is { } l_残りの索引 ? V_埋める_残った辺(l_頂点, l_候補, l_重なり群, l_削り群, l_読み, l_残りの索引, p_リード長, p_Is票の少ない辺だけ, l_出る, l_入る) : 0;
            if (l_残った辺を埋めた数 > 0)
            {
                Logger.V_出力(メッセージID.残った端の組を長いkで埋めた, l_残った辺を埋めた数);
            }

            var l_書き出し = ReadEndJoiner.Get_鎖にして書き出す(p_配列群, l_頂点, l_出る, l_入る, out _);
            p_統計 = new 橋渡し統計(l_挿入長, l_候補全体.Count, l_埋めた数, l_一意でない数, l_届かない数, l_印の数, l_多コピーの反復の端の数 - l_反復の端から繋いだ数 + l_反復の端の辺.Count - l_ほかのkで繋いだ数 - l_入り組んだ反復の端で繋いだ数 - l_票の少ない短い反復で繋いだ数, l_重なりで畳んだ数, l_多コピーの端で除いた数 - (l_縦の反復の片で繋いだ数 - l_反復の端から繋いだ数), l_短い反復で繋いだ数, l_リードに無い重なりの数, l_重なりと食い違う埋め方の数, l_削って埋めた数, l_写しで繋いだ数, l_ほかのkで繋いだ数, l_縦の反復の片で繋いだ数, l_反復を越えて繋いだ数, l_入り組んだ反復の端で繋いだ数, l_片端だけ濃い数, l_票の少ない辺を印で繋いだ数);
            return l_書き出し;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ほかの繋ぎ方を済ませても N の列のままか、両端とも空いている候補の辺を、大きい k から順に試す局所組み立てで埋める<br/>
        /// 埋めた形は、ほかの埋め方と同じ確かめを通ったものだけを使う
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_候補">候補の辺</param>
        /// <param name="p_重なり群">候補の辺ごとの、端の一致する重なりの長さ</param>
        /// <param name="p_削り群">候補の辺ごとの、端の重なりを削ってから埋める長さ、削らなければ null</param>
        /// <param name="p_読み">候補の辺ごとの局所リードと、相方に種が無いペアのリード</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_Is空いた端も繋ぐ">両端とも空いている辺も繋ぐか (偽なら N の列だけを置き換える)</param>
        /// <param name="p_出る">頂点ごとの出る辺 (埋めた辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (埋めた辺を書き込む)</param>
        /// <returns>埋めた辺の数</returns>
        private static int V_埋める_残った辺(string[] p_頂点, List<候補の辺> p_候補, List<int?> p_重なり群, List<(int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)?> p_削り群, (List<読取証拠>[] 読み, List<読取証拠>[] 片側の読み) p_読み, ReadMinimizerIndex p_索引, int p_リード長, bool p_Is空いた端も繋ぐ, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            var l_埋めた数 = 0;
            for (var l_番号 = 0; l_番号 < p_候補.Count; l_番号++)
            {
                var l_u = p_候補[l_番号].A_u;
                var l_x = p_候補[l_番号].A_x;
                var l_IsN列 = p_出る[l_u] is { } l_今 && l_今.A_先 == l_x && l_今.A_埋める配列.Length > 0 && l_今.A_埋める配列.All(static x => x == Consts.塩基コード.N);
                if (!l_IsN列 && !(p_Is空いた端も繋ぐ && p_出る[l_u] is null && p_入る[l_x] < 0))
                {
                    continue;
                }

                List<読取証拠> l_リード = [.. p_読み.読み[l_番号], .. p_読み.片側の読み[l_番号]];
                var (l_u側, l_x側, _, _) = p_削り群[l_番号] ?? (0, 0, 0, 0);
                var l_u文字列 = p_頂点[l_u][..^l_u側];
                var l_x文字列 = p_頂点[l_x][l_x側..];
                var (l_ギャップ, l_余裕幅) = Get_局所ギャップ(l_u文字列, l_x文字列, p_候補[l_番号], p_削り群[l_番号]);
                if (LocalAssembler.Get_大きいkからの局所結果(l_ギャップ, l_リード, C_残った辺で試すk群, out _, l_余裕幅) is not { } l_埋める配列)
                {
                    continue;
                }

                var l_Is退ける = p_削り群[l_番号] is null
                    ? p_重なり群[l_番号] is { } l_一致の長さ && Is重なりと食い違う埋め方(p_索引, l_u文字列, l_埋める配列, l_x文字列, l_一致の長さ, p_リード長)
                    : Is削って埋めた形がリードに無い(p_索引, l_u文字列, l_埋める配列, l_x文字列, p_リード長)
                        || (Is長い道がある(l_ギャップ.A_長さ + l_余裕幅, l_ギャップ.A_左アンカー, l_ギャップ.A_右アンカー, l_リード) && !Is長い道もある埋め方がリードにある(p_索引, l_u文字列, l_埋める配列, l_x文字列, p_リード長));
                if (l_Is退ける)
                {
                    continue;
                }

                l_埋めた数++;
                p_出る[l_u] = (l_x, l_u側, l_埋める配列, l_x側);
                p_出る[l_x ^ 1] = (l_u ^ 1, l_x側, Util.V_逆相補_曖昧塩基あり(l_埋める配列), l_u側);
                p_入る[l_x] = l_u;
                p_入る[l_u ^ 1] = l_x ^ 1;
            }

            return l_埋めた数;
        }

        /// <summary>
        /// 候補の辺の、局所組み立てで埋めるアンカーと見込みの間の長さを決める
        /// </summary>
        /// <param name="p_u文字列">u の文字列 (端の重なりを削った後)</param>
        /// <param name="p_x文字列">x の文字列 (端の重なりを削った後)</param>
        /// <param name="p_辺">候補の辺</param>
        /// <param name="p_削り">端の重なりを削る長さ、削らなければ null</param>
        /// <returns>埋めるギャップと、長さの余裕幅</returns>
        private static (局所ギャップ A_ギャップ, int A_余裕幅) Get_局所ギャップ(string p_u文字列, string p_x文字列, 候補の辺 p_辺, (int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)? p_削り)
        {
            var (l_u側, l_x側, _, _) = p_削り ?? (0, 0, 0, 0);
            var l_間 = p_削り is null ? Math.Max(0, p_辺.A_間の長さ) : (l_u側 + l_x側) / 2;
            return (new 局所ギャップ(0, 0, l_間, p_u文字列[Math.Max(0, p_u文字列.Length - C_アンカー長)..], p_x文字列[..Math.Min(C_アンカー長, p_x文字列.Length)]), C_長さの余裕幅 + (Math.Abs(l_u側 - l_x側) / 2));
        }

        /// <summary>
        /// 反復の端と見なした辺を、ほかの k の contig の配列で繋ぐ (OtherKEdgeBridger.Get_繋ぐ形)<br/>
        /// 両端がまだ繋がっていない辺だけを、前から順に繋ぐ。繋いだ辺ごとに、配列の ID と向き、削った長さ、繋いだ長さ、両脇の 60 bp を [Debug] のログに出す
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_反復の端の辺">反復の端と見なした辺 (u と x の頂点)</param>
        /// <param name="p_ほかのkの配列群">ほかの k の contig の配列 (大文字)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <param name="p_出る">頂点ごとの出る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (繋いだ辺を書き込む)</param>
        /// <returns>繋いだ辺の数</returns>
        private static int V_繋ぐ_ほかのkで反復の端(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, string[] p_頂点, List<(int A_u, int A_x)> p_反復の端の辺, IReadOnlyList<string> p_ほかのkの配列群, ReadMinimizerIndex p_索引, int p_リード長, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            var l_錨表 = OtherKRepeatReplacer.Get_一意な錨の表(p_配列群);
            var l_ほかのk = new OtherKAnchorIndex(p_ほかのkの配列群, p_反復の端の辺.SelectMany(x => OtherKEdgeBridger.Get_錨を探す窓群(p_頂点[x.A_u], p_頂点[x.A_x])));
            string Get_名前(int p_頂点番号)
            {
                return p_配列群[p_頂点番号 / 2].A_ID + (p_頂点番号 % 2 == 0 ? "+" : "-");
            }

            var l_繋いだ数 = 0;
            foreach (var (l_u, l_x) in p_反復の端の辺)
            {
                if (p_出る[l_u] is not null || p_入る[l_x] >= 0 || OtherKEdgeBridger.Get_繋ぐ形(p_頂点[l_u], p_頂点[l_x], l_錨表, l_ほかのk, p_索引, p_リード長) is not { } l_形)
                {
                    continue;
                }

                l_繋いだ数++;
                var l_u文字列 = p_頂点[l_u];
                var l_x文字列 = p_頂点[l_x];
                var l_左の終わり = l_u文字列.Length - l_形.A_u側;
                Logger.V_出力(メッセージID.ほかのkで繋いだ反復の端の内訳, Get_名前(l_u), Get_名前(l_x), l_形.A_埋める配列.Length, l_形.A_u側, l_形.A_x側, l_u文字列[Math.Max(0, l_左の終わり - C_ログの脇の長さ)..l_左の終わり], l_x文字列[l_形.A_x側..Math.Min(l_x文字列.Length, l_形.A_x側 + C_ログの脇の長さ)]);
                p_出る[l_u] = (l_x, l_形.A_u側, l_形.A_埋める配列, l_形.A_x側);
                p_出る[l_x ^ 1] = (l_u ^ 1, l_形.A_x側, Util.V_逆相補_曖昧塩基あり(l_形.A_埋める配列), l_形.A_u側);
                p_入る[l_x] = l_u;
                p_入る[l_u ^ 1] = l_x ^ 1;
            }

            return l_繋いだ数;
        }

        /// <summary>
        /// 多コピーの端として除いた辺のうち、濃い側が縦の反復の短い片で、片の反対の端がすでに片と相手以外の配列と繋がっている辺を、反復の推定の長さの N 列で繋ぐ<br/>
        /// 繋ぐかと N 列の長さは Get_縦の反復の片で繋ぐN列の長さ で決める。両端がまだ繋がっていない辺だけを、前から順に繋ぐ。両側の片は削らない
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null (繋がない)</param>
        /// <param name="p_多コピーの辺">多コピーの端として除いた辺と、反復の端として数えたか</param>
        /// <param name="p_出る">頂点ごとの出る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_反復の端から繋いだ数">繋いだ辺のうち、反復の端として数えていた辺の数</param>
        /// <returns>繋いだ辺の数</returns>
        private static int V_繋ぐ_縦の反復の片(string[] p_頂点, int[] p_当たり数, double? p_基準密度, List<(候補の辺 A_辺, bool A_Is反復の端)> p_多コピーの辺, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る, out int p_反復の端から繋いだ数)
        {
            p_反復の端から繋いだ数 = 0;
            if (p_基準密度 is not { } l_基準 || l_基準 <= 0D)
            {
                return 0;
            }

            var l_繋いだ数 = 0;
            foreach (var (l_辺, l_Is反復の端) in p_多コピーの辺)
            {
                var l_u = l_辺.A_u;
                var l_x = l_辺.A_x;
                if (p_出る[l_u] is not null || p_入る[l_x] >= 0)
                {
                    continue;
                }

                var l_u密度 = Get_密度(p_当たり数, p_頂点, l_u);
                var l_x密度 = Get_密度(p_当たり数, p_頂点, l_x ^ 1);
                var l_Isuが片 = l_u密度 >= l_x密度;
                var l_片 = l_Isuが片 ? l_u : l_x;
                var l_相手 = l_Isuが片 ? l_x : l_u;
                var l_反対の端の先 = l_Isuが片 ? p_入る[l_u] : p_出る[l_x] is { } l_片の出る辺 ? l_片の出る辺.A_先 : -1;
                if (l_反対の端の先 < 0 || l_反対の端の先 / 2 == l_片 / 2 || l_反対の端の先 / 2 == l_相手 / 2)
                {
                    continue;
                }

                if (Get_縦の反復の片で繋ぐN列の長さ(p_頂点[l_片], Math.Max(l_u密度, l_x密度) / l_基準, Math.Min(l_u密度, l_x密度) / l_基準, l_辺.A_票数) is not { } l_N列の長さ)
                {
                    continue;
                }

                var l_N列 = new string(Consts.塩基コード.N, l_N列の長さ);
                p_出る[l_u] = (l_x, 0, l_N列, 0);
                p_出る[l_x ^ 1] = (l_u ^ 1, 0, l_N列, 0);
                p_入る[l_x] = l_u;
                p_入る[l_u ^ 1] = l_x ^ 1;
                l_繋いだ数++;
                if (l_Is反復の端)
                {
                    p_反復の端から繋いだ数++;
                }
            }

            return l_繋いだ数;
        }

        /// <summary>
        /// 多コピーの端として除いた辺を、縦の反復の片で繋ぐときの N 列の長さを決める<br/>
        /// 票が C_印で繋ぐのに要るペア数 以上、片が C_窓長 以下の長さで縦の反復の片 (Is縦の反復の片)、片の濃さの比が C_縦の反復の片の密度の比の上限 以下、
        /// 相手の濃さの比が C_多コピーとみなす密度の比 以下のときだけ、max(C_縦の反復のN列の最小数, round((片の濃さの比 − 1) × 片の長さ)) を返す
        /// </summary>
        /// <param name="p_片">濃い側の片の文字列</param>
        /// <param name="p_片の比">片の端の窓の密度 ÷ 基準の密度</param>
        /// <param name="p_相手の比">相手の端の窓の密度 ÷ 基準の密度</param>
        /// <param name="p_票数">辺の票数 (ペアの数)</param>
        /// <returns>N 列の長さ、繋がないなら null</returns>
        internal static int? Get_縦の反復の片で繋ぐN列の長さ(string p_片, double p_片の比, double p_相手の比, int p_票数)
        {
            var l_Is繋ぐ = p_票数 >= C_印で繋ぐのに要るペア数
                && p_片.Length <= C_窓長
                && p_片の比 <= C_縦の反復の片の密度の比の上限
                && p_相手の比 <= C_多コピーとみなす密度の比
                && Is縦の反復の片(p_片);
            return l_Is繋ぐ ? Math.Max(C_縦の反復のN列の最小数, (int)Math.Round((p_片の比 - 1D) * p_片.Length, MidpointRounding.AwayFromZero)) : null;
        }

        /// <summary>
        /// 片が縦の反復の片か (自分をずらすと、ほとんど同じ並びが重なるか) を調べる<br/>
        /// ずらし幅 p (TandemCopyAdder.C_周期の最小 以上) で、重なる長さ (長さ − p) が C_縦の反復の重なりの下限 以上のうち、
        /// p_片[i] と p_片[i + p] が A・C・G・T どうしで一致する割合が C_縦の反復の一致の百分率 以上の p があれば真
        /// </summary>
        /// <param name="p_片">片の文字列</param>
        /// <returns>縦の反復の片なら真</returns>
        internal static bool Is縦の反復の片(string p_片)
        {
            for (var l_ずらし = TandemCopyAdder.C_周期の最小; p_片.Length - l_ずらし >= C_縦の反復の重なりの下限; l_ずらし++)
            {
                var l_重なり = p_片.Length - l_ずらし;
                var l_許す不一致 = l_重なり - (((C_縦の反復の一致の百分率 * l_重なり) + C_百分率の分母 - 1) / C_百分率の分母);
                var l_不一致 = 0;
                for (var l_インデックス = 0; l_インデックス < l_重なり && l_不一致 <= l_許す不一致; l_インデックス++)
                {
                    if (ReadEndJoiner.Get_塩基値(p_片[l_インデックス]) < 0 || p_片[l_インデックス] != p_片[l_インデックス + l_ずらし])
                    {
                        l_不一致++;
                    }
                }

                if (l_不一致 <= l_許す不一致)
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 辺を並びの順に、u の出る辺と x の入る辺がどちらも空いていれば、長さ不明のギャップ (N を FinalAssemblyPipeline.C_長さ不明のギャップ長 個) で繋ぐ<br/>
        /// 両側の片は削らない
        /// </summary>
        /// <param name="p_辺群">繋ぐ候補の辺</param>
        /// <param name="p_出る">頂点ごとの出る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (繋いだ辺を書き込む)</param>
        /// <returns>繋いだ辺の数</returns>
        private static int V_繋ぐ_長さ不明のギャップで(List<候補の辺> p_辺群, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            var l_繋いだ数 = 0;
            var l_印 = new string(Consts.塩基コード.N, FinalAssemblyPipeline.C_長さ不明のギャップ長);
            foreach (var l_辺 in p_辺群)
            {
                if (p_出る[l_辺.A_u] is not null || p_入る[l_辺.A_x] >= 0)
                {
                    continue;
                }

                l_繋いだ数++;
                p_出る[l_辺.A_u] = (l_辺.A_x, 0, l_印, 0);
                p_出る[l_辺.A_x ^ 1] = (l_辺.A_u ^ 1, 0, l_印, 0);
                p_入る[l_辺.A_x] = l_辺.A_u;
                p_入る[l_辺.A_u ^ 1] = l_辺.A_x ^ 1;
            }

            return l_繋いだ数;
        }

        /// <summary>
        /// 反復の端の辺を並びの順に、長さ不明のギャップ (N を FinalAssemblyPipeline.C_長さ不明のギャップ長 個) で繋ぐ。両側の片は削らない<br/>
        /// u の出る辺と x の入る辺がどちらも空いていて、ペアの間の見込みが、端どうしが重なりうる最も長い場合 (Get_重なりうる長さ) の下限以上の辺だけを繋ぐ
        /// </summary>
        /// <param name="p_辺群">繋ぐ候補の辺</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_見込みの下限">重ならずに隣り合う端どうしの、ペアの間の見込みの下限</param>
        /// <param name="p_出る">頂点ごとの出る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (繋いだ辺を書き込む)</param>
        /// <returns>繋いだ辺の数</returns>
        private static int V_繋ぐ_反復の端を長さ不明のギャップで(List<候補の辺> p_辺群, string[] p_頂点, int p_見込みの下限, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            return V_繋ぐ_長さ不明のギャップで([.. p_辺群.Where(x => x.A_間の長さ >= p_見込みの下限 - Get_重なりうる長さ(p_頂点[x.A_u], p_頂点[x.A_x]))], p_出る, p_入る);
        }

        /// <summary>
        /// 短い多コピーの反復を挟む単一コピーの端どうしを、反復の長さの N 列で繋ぐ<br/>
        /// 繋ぐ辺は Get_反復を越える辺群 で決める。両側の片は削らない
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null (繋がない)</param>
        /// <param name="p_票">正準辺ごとの票 (d1 + d2 の一覧)</param>
        /// <param name="p_出る">頂点ごとの出る辺 (繋いだ辺を書き込む)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (繋いだ辺を書き込む)</param>
        /// <returns>繋いだ辺の数</returns>
        private static int V_繋ぐ_反復を越えて(string[] p_頂点, int[] p_当たり数, double? p_基準密度, Dictionary<(int A_始, int A_終), List<int>> p_票, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            var l_辺群 = Get_反復を越える辺群(p_頂点, p_当たり数, p_基準密度, p_票, p_出る, p_入る);
            foreach (var (l_u, l_x, l_N列の長さ) in l_辺群)
            {
                var l_N列 = new string(Consts.塩基コード.N, l_N列の長さ);
                p_出る[l_u] = (l_x, 0, l_N列, 0);
                p_出る[l_x ^ 1] = (l_u ^ 1, 0, l_N列, 0);
                p_入る[l_x] = l_u;
                p_入る[l_u ^ 1] = l_x ^ 1;
            }

            return l_辺群.Count;
        }

        /// <summary>
        /// 今の繋ぎ方の状態から、短い多コピーの反復を挟んで繋ぐ辺を選ぶ (Get_反復を越える辺)
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null (選ばない)</param>
        /// <param name="p_票">正準辺ごとの票 (d1 + d2 の一覧)</param>
        /// <param name="p_出る">頂点ごとの出る辺 (null なら空き)</param>
        /// <param name="p_入る">頂点ごとの入る辺 (負なら空き)</param>
        /// <returns>選んだ辺 (u、x、N 列の長さ)</returns>
        private static List<(int A_u, int A_x, int A_N列の長さ)> Get_反復を越える辺群(string[] p_頂点, int[] p_当たり数, double? p_基準密度, Dictionary<(int A_始, int A_終), List<int>> p_票, (int A_先, int A_左から削る長さ, string A_埋める配列, int A_右から削る長さ)?[] p_出る, int[] p_入る)
        {
            if (p_基準密度 is not { } l_基準 || l_基準 <= 0D)
            {
                return [];
            }

            var l_長さ = p_頂点.Select(x => x.Length).ToArray();
            var l_比 = Enumerable.Range(0, p_頂点.Length).Select(v => Get_密度(p_当たり数, p_頂点, v) / l_基準).ToArray();
            return Get_反復を越える辺(Get_向きの票数(p_票), l_長さ, l_比, p_出る.Select(x => x is null).ToArray(), p_入る.Select(x => x < 0).ToArray(), (l_前, l_後) => Get_端の一致の長さ(p_頂点[l_前], p_頂点[l_後]));
        }

        /// <summary>
        /// 正準辺ごとの票を、頂点ごとの出る票 (先の頂点と票数) に直す<br/>
        /// 並びは票の多い順、同じ票数なら先の頂点の番号の小さい順 (Get_候補の辺 と同じ)
        /// </summary>
        /// <param name="p_票">正準辺ごとの票 (d1 + d2 の一覧)</param>
        /// <returns>頂点ごとの出る票</returns>
        internal static Dictionary<int, List<(int A_先, int A_票数)>> Get_向きの票数(Dictionary<(int A_始, int A_終), List<int>> p_票)
        {
            var l_向き = new Dictionary<(int A_始, int A_終), int>();
            foreach (var (l_鍵, l_一覧) in p_票)
            {
                l_向き[(l_鍵.A_始, l_鍵.A_終)] = l_一覧.Count;
                l_向き[(l_鍵.A_終 ^ 1, l_鍵.A_始 ^ 1)] = l_一覧.Count;
            }

            return l_向き.GroupBy(x => x.Key.A_始).ToDictionary(g => g.Key, g => g.OrderByDescending(x => x.Value).ThenBy(x => x.Key.A_終).Select(x => (x.Key.A_終, x.Value)).ToList());
        }

        /// <summary>
        /// 短い多コピーの反復を挟む単一コピーの端どうしの辺を、u の番号の小さい順に選ぶ<br/>
        /// u から反復の向こうの相手 x を選び (Get_反復の向こうの相手)、u の出る辺と x の入る辺が空いていて、x^1 から選んだ相手が u^1 なら選ぶ。
        /// N 列の長さは、両側から見た長さ (Get_反復を越えるN列の長さ) の大きいほう。選んだ辺の両端は埋まったものとする
        /// </summary>
        /// <param name="p_向きの票数">頂点ごとの出る票 (票の多い順)</param>
        /// <param name="p_長さ">頂点ごとの長さ</param>
        /// <param name="p_比">頂点ごとの、右端の窓の密度 ÷ 基準の密度</param>
        /// <param name="p_Is出る空き">頂点ごとに、出る辺が空いているか</param>
        /// <param name="p_Is入る空き">頂点ごとに、入る辺が空いているか</param>
        /// <param name="p_端の一致">前の頂点の末尾と後の頂点の先頭の、完全に一致する長さ (無ければ 0) を返す</param>
        /// <returns>選んだ辺 (u、x、N 列の長さ)</returns>
        internal static List<(int A_u, int A_x, int A_N列の長さ)> Get_反復を越える辺(IReadOnlyDictionary<int, List<(int A_先, int A_票数)>> p_向きの票数, int[] p_長さ, double[] p_比, bool[] p_Is出る空き, bool[] p_Is入る空き, Func<int, int, int> p_端の一致)
        {
            var l_出る空き = (bool[])p_Is出る空き.Clone();
            var l_入る空き = (bool[])p_Is入る空き.Clone();
            var l_結果 = new List<(int A_u, int A_x, int A_N列の長さ)>();
            for (var l_u = 0; l_u < p_長さ.Length; l_u++)
            {
                if (!l_出る空き[l_u] || Get_反復の向こうの相手(l_u, p_向きの票数, p_長さ, p_比) is not { } l_相手 || !l_入る空き[l_相手.A_先])
                {
                    continue;
                }

                var l_x = l_相手.A_先;
                if (Get_反復の向こうの相手(l_x ^ 1, p_向きの票数, p_長さ, p_比) is not { } l_逆 || l_逆.A_先 != (l_u ^ 1))
                {
                    continue;
                }

                l_出る空き[l_u] = false;
                l_出る空き[l_x ^ 1] = false;
                l_入る空き[l_x] = false;
                l_入る空き[l_u ^ 1] = false;
                l_結果.Add((l_u, l_x, Math.Max(Get_反復を越えるN列の長さ(l_u, l_相手.A_反復, l_x, p_長さ, p_端の一致), Get_反復を越えるN列の長さ(l_x ^ 1, l_逆.A_反復, l_u ^ 1, p_長さ, p_端の一致))));
            }

            return l_結果;
        }

        /// <summary>
        /// 反復を挟んで u と x を繋ぐ N 列の長さを決める<br/>
        /// u の末尾と反復の先頭、反復の末尾と x の先頭がどちらも重なっていれば、反復の長さから 2 つの重なりを引いた長さ (C_N列の最小数 以上)。
        /// どちらかの重なりが無ければ max(C_縦の反復のN列の最小数, 反復の長さ)
        /// </summary>
        /// <param name="p_u">反復の手前の頂点</param>
        /// <param name="p_反復">反復の頂点</param>
        /// <param name="p_x">反復の向こうの頂点</param>
        /// <param name="p_長さ">頂点ごとの長さ</param>
        /// <param name="p_端の一致">前の頂点の末尾と後の頂点の先頭の、完全に一致する長さ (無ければ 0) を返す</param>
        /// <returns>N 列の長さ</returns>
        private static int Get_反復を越えるN列の長さ(int p_u, int p_反復, int p_x, int[] p_長さ, Func<int, int, int> p_端の一致)
        {
            var l_左の重なり = p_端の一致(p_u, p_反復);
            var l_右の重なり = p_端の一致(p_反復, p_x);
            return l_左の重なり > 0 && l_右の重なり > 0
                ? Math.Max(C_N列の最小数, p_長さ[p_反復] - l_左の重なり - l_右の重なり)
                : Math.Max(C_縦の反復のN列の最小数, p_長さ[p_反復]);
        }

        /// <summary>
        /// 前の配列の末尾と後の配列の先頭が完全に一致する、一番長い長さを返す (C_種長 以上 C_窓長 以下)
        /// </summary>
        /// <param name="p_前">前の配列</param>
        /// <param name="p_後">後の配列</param>
        /// <returns>一致する長さ、無ければ 0</returns>
        internal static int Get_端の一致の長さ(string p_前, string p_後)
        {
            for (var l_長さ = Math.Min(C_窓長, Math.Min(p_前.Length, p_後.Length)); l_長さ >= C_種長; l_長さ--)
            {
                if (p_前.AsSpan(p_前.Length - l_長さ).SequenceEqual(p_後.AsSpan(0, l_長さ)))
                {
                    return l_長さ;
                }
            }

            return 0;
        }

        /// <summary>
        /// 単一コピーの端 u から、票の 1 位の短い多コピーの反復を挟んだ向こうの相手を選ぶ<br/>
        /// u の長さが C_窓長 以上で右端の比が C_多コピーとみなす密度の比 以下、u の出る票の 1 位が短い多コピーの反復 (Is短い多コピーの反復) のとき、
        /// 2 位以下から短い多コピーの反復と u 自身の配列を除いた 1 位を x とする。x の票が C_越える票の下限 以上かつ次の票の C_首位の優勢比 倍以上で、
        /// x の長さが C_窓長 以上、x の左端 (x^1 の右端) の比が C_多コピーとみなす密度の比 以下なら返す
        /// </summary>
        /// <param name="p_u">単一コピーの端の頂点</param>
        /// <param name="p_向きの票数">頂点ごとの出る票 (票の多い順)</param>
        /// <param name="p_長さ">頂点ごとの長さ</param>
        /// <param name="p_比">頂点ごとの、右端の窓の密度 ÷ 基準の密度</param>
        /// <returns>相手の頂点と反復の頂点、無ければ null</returns>
        private static (int A_先, int A_反復)? Get_反復の向こうの相手(int p_u, IReadOnlyDictionary<int, List<(int A_先, int A_票数)>> p_向きの票数, int[] p_長さ, double[] p_比)
        {
            if (p_長さ[p_u] < C_窓長 || p_比[p_u] > C_多コピーとみなす密度の比 || !p_向きの票数.TryGetValue(p_u, out var l_票) || l_票.Count < 2 || !Is短い多コピーの反復(l_票[0].A_先, p_長さ, p_比))
            {
                return null;
            }

            var l_相手群 = l_票.Skip(1).Where(x => x.A_先 / 2 != p_u / 2 && !Is短い多コピーの反復(x.A_先, p_長さ, p_比)).Take(2).ToList();
            if (l_相手群.Count == 0)
            {
                return null;
            }

            var (l_x, l_票数) = l_相手群[0];
            var l_次の票数 = l_相手群.Count > 1 ? l_相手群[1].A_票数 : 0;
            var l_Is選ぶ = l_票数 >= C_越える票の下限 && l_票数 >= C_首位の優勢比 * l_次の票数 && p_長さ[l_x] >= C_窓長 && p_比[l_x ^ 1] <= C_多コピーとみなす密度の比;
            return l_Is選ぶ ? (l_x, l_票[0].A_先) : null;
        }

        /// <summary>
        /// 頂点が短い多コピーの反復か (長さが C_越える反復の長さの上限 以下で、両端の窓の比の大きいほうが C_越える反復の密度の比の下限 以上) を調べる
        /// </summary>
        /// <param name="p_v">頂点</param>
        /// <param name="p_長さ">頂点ごとの長さ</param>
        /// <param name="p_比">頂点ごとの、右端の窓の密度 ÷ 基準の密度</param>
        /// <returns>短い多コピーの反復なら真</returns>
        private static bool Is短い多コピーの反復(int p_v, int[] p_長さ, double[] p_比)
        {
            return p_長さ[p_v] <= C_越える反復の長さの上限 && Math.Max(p_比[p_v], p_比[p_v ^ 1]) >= C_越える反復の密度の比の下限;
        }

        /// <summary>
        /// 配列から頂点の文字列を作る (2i が順向き、2i+1 が逆相補)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_対象">配列ごとに、橋渡しの対象かどうか</param>
        /// <returns>頂点の文字列</returns>
        internal static string[] Get_頂点群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, out bool[] p_対象)
        {
            var l_配列数 = p_配列群.Count;
            var l_頂点 = new string[2 * l_配列数];
            p_対象 = new bool[l_配列数];
            for (var l_配列 = 0; l_配列 < l_配列数; l_配列++)
            {
                l_頂点[2 * l_配列] = p_配列群[l_配列].A_配列;
                l_頂点[(2 * l_配列) + 1] = Util.V_逆相補_曖昧塩基あり(p_配列群[l_配列].A_配列);
                p_対象[l_配列] = p_配列群[l_配列].A_配列.Length >= C_対象の最短長 && !Util.Is環状の名前(p_配列群[l_配列].A_ID);
            }

            return l_頂点;
        }

        /// <summary>
        /// 対象の頂点の右端の窓から、25-mer の正準形を種として索引に入れる<br/>
        /// 全配列 (順向き) の中で 2 回以上現れる正準形は捨てる
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_対象">配列ごとに、橋渡しの対象かどうか</param>
        /// <returns>正準形から (頂点, 位置, 向きの印) への表</returns>
        internal static Dictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> Get_種の索引(string[] p_頂点, bool[] p_対象)
        {
            var l_表 = new Dictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)>();
            for (var l_頂点 = 0; l_頂点 < p_頂点.Length; l_頂点++)
            {
                if (!p_対象[l_頂点 / 2])
                {
                    continue;
                }

                var l_配列 = p_頂点[l_頂点];
                var l_始め = Math.Max(0, l_配列.Length - C_窓長);
                for (var l_配列の位置 = l_始め; l_配列の位置 + C_種長 <= l_配列.Length; l_配列の位置++)
                {
                    if (Is成功_キー(l_配列.AsSpan(l_配列の位置, C_種長), out var l_キー, out var l_順向き))
                    {
                        _ = l_表.TryAdd(l_キー, (l_頂点, l_配列の位置, l_順向き));
                    }
                }
            }

            var l_数 = new Dictionary<ulong, int>(l_表.Count);
            foreach (var l_キー in l_表.Keys)
            {
                l_数[l_キー] = 0;
            }

            for (var l_頂点の番号 = 0; l_頂点の番号 < p_頂点.Length; l_頂点の番号 += 2)
            {
                V_数える(p_頂点[l_頂点の番号], l_数);
            }

            foreach (var l_キー in l_数.Where(x => x.Value >= 2).Select(x => x.Key).ToList())
            {
                _ = l_表.Remove(l_キー);
            }

            return l_表;
        }

        /// <summary>
        /// リードの 25-mer を先頭から見て、最初に索引に当たったものから、リードの 5' 端の位置を求める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_表">種の索引</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_ふるい">種の索引のふるい、無ければ索引だけを引く (答えは同じ)</param>
        /// <returns>
        /// (頂点 u, 頂点 u の文字列でのリードの 5' 端の位置 q, リードの 5' 端から当たった種までの長さ)<br/>
        /// q は負や長さ以上になることもある。当たりが無ければ null
        /// </returns>
        internal static (int A_頂点, int A_位置, int A_種のずれ)? Get_当たり(string p_リード, IReadOnlyDictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> p_表, string[] p_頂点, SeedSieve? p_ふるい = null)
        {
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            for (var l_リードの位置 = 0; l_リードの位置 < p_リード.Length; l_リードの位置++)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(p_リード[l_リードの位置]);
                if (l_値 < 0)
                {
                    l_連続 = 0;
                    l_順 = 0UL;
                    l_逆 = 0UL;
                    continue;
                }

                l_順 = ((l_順 << 2) | (uint)l_値) & C_種のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_種長 - 1)));
                l_連続 = Math.Min(l_連続 + 1, C_種長);
                if (l_連続 < C_種長)
                {
                    continue;
                }

                var l_正準 = Math.Min(l_順, l_逆);
                if (p_ふるい?.Isありうる(l_正準) == false || !p_表.TryGetValue(l_正準, out var l_当たり))
                {
                    continue;
                }

                var l_r = l_リードの位置 - C_種長 + 1;
                var l_読みの向き = l_順 == l_正準;
                if (l_読みの向き == l_当たり.A_順向き)
                {
                    return (l_当たり.A_頂点, l_当たり.A_位置 - l_r, l_r);
                }

                var l_長さ = p_頂点[l_当たり.A_頂点].Length;
                return (l_当たり.A_頂点 ^ 1, l_長さ - l_当たり.A_位置 - C_種長 - l_r, l_r);
            }

            return null;
        }

        /// <summary>
        /// 向き付きの辺 (a→b) を正準化する。a→b と b^1→a^1 は同じ繋ぎ
        /// </summary>
        /// <param name="p_a">始点</param>
        /// <param name="p_b">終点</param>
        /// <returns>正準化した (始点, 終点)</returns>
        private static (int A_始, int A_終) Get_正準辺(int p_a, int p_b)
        {
            return p_a < (p_b ^ 1) || (p_a == (p_b ^ 1) && p_b <= (p_a ^ 1)) ? (p_a, p_b) : (p_b ^ 1, p_a ^ 1);
        }

        /// <summary>
        /// 1 回目の走査で、挿入長の標本と、辺の票 (正準辺ごとの d1 + d2 の一覧) を集める<br/>
        /// 並列に計算し、集計は読んだ順に行う
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_表">種の索引</param>
        /// <param name="p_ふるい">種の索引のふるい</param>
        /// <param name="p_ライブラリ群">ペアのファイル</param>
        /// <param name="p_並列数">並列数</param>
        /// <returns>挿入長の標本と、正準辺ごとの票と、頂点ごとの窓に当たったリードの数と、どちらかのリードが窓に当たった組の印 (読んだ順の番号)</returns>
        private static (List<int> 標本, Dictionary<(int A_始, int A_終), List<int>> 票, Dictionary<(int A_始, int A_終), List<((int A_距離, int A_長さ) A_始側, (int A_距離, int A_長さ) A_終側)>> 読んだ範囲, int[] 当たり数, List<ulong> 窓に当たる組) Get_1回目の集計(string[] p_頂点, IReadOnlyDictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> p_表, SeedSieve p_ふるい, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_並列数)
        {
            var l_標本 = new List<int>();
            var l_票 = new Dictionary<(int A_始, int A_終), List<int>>();
            var l_読んだ範囲 = new Dictionary<(int A_始, int A_終), List<((int A_距離, int A_長さ) A_始側, (int A_距離, int A_長さ) A_終側)>>();
            var l_当たり数 = new int[p_頂点.Length];
            List<ulong> l_窓に当たる組 = [];
            var l_組の番号 = -1;
            var l_結果群 = Get_全ペア(p_ライブラリ群)
                .AsParallel()
                .AsOrdered()
                .WithDegreeOfParallelism(p_並列数)
                .Select(l_ペア => Get_組の結果(l_ペア.A_順リード, l_ペア.A_逆リード, p_頂点, p_表, p_ふるい));
            foreach (var l_結果 in l_結果群)
            {
                l_組の番号++;
                if (l_組の番号 % C_語のビット数 == 0)
                {
                    l_窓に当たる組.Add(0UL);
                }

                if (l_結果.A_窓の頂点1 is not null || l_結果.A_窓の頂点2 is not null)
                {
                    l_窓に当たる組[^1] |= 1UL << (l_組の番号 % C_語のビット数);
                }

                if (l_結果.A_標本あり)
                {
                    l_標本.Add(l_結果.A_挿入長);
                }

                if (l_結果.A_窓の頂点1 is { } l_窓1)
                {
                    l_当たり数[l_窓1]++;
                }

                if (l_結果.A_窓の頂点2 is { } l_窓2)
                {
                    l_当たり数[l_窓2]++;
                }

                if (!l_結果.A_票あり)
                {
                    continue;
                }

                var l_鍵 = (l_結果.A_始, l_結果.A_終);
                if (!l_票.TryGetValue(l_鍵, out var l_一覧))
                {
                    l_一覧 = [];
                    l_票[l_鍵] = l_一覧;
                    l_読んだ範囲[l_鍵] = [];
                }

                l_一覧.Add(l_結果.A_和);
                l_読んだ範囲[l_鍵].Add((l_結果.A_始側, l_結果.A_終側));
            }

            return (l_標本, l_票, l_読んだ範囲, l_当たり数, l_窓に当たる組);
        }

        /// <summary>
        /// 1 組のペアから、挿入長の標本または辺の票を求める
        /// </summary>
        /// <param name="p_順リード">順リード</param>
        /// <param name="p_逆リード">逆リード</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_表">種の索引</param>
        /// <param name="p_ふるい">種の索引のふるい</param>
        /// <returns>組の結果 (どちらも無ければ既定値)</returns>
        private static 組の結果 Get_組の結果(string p_順リード, string p_逆リード, string[] p_頂点, IReadOnlyDictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> p_表, SeedSieve p_ふるい)
        {
            var l_当たり1 = Get_当たり(p_順リード, p_表, p_頂点, p_ふるい);
            var l_当たり2 = Get_当たり(p_逆リード, p_表, p_頂点, p_ふるい);
            var l_窓1 = Get_窓の頂点(l_当たり1, p_頂点);
            var l_窓2 = Get_窓の頂点(l_当たり2, p_頂点);
            if (l_当たり1 is null || l_当たり2 is null)
            {
                return new 組の結果(false, 0, false, 0, 0, 0, l_窓1, l_窓2);
            }

            var l_u1 = l_当たり1.Value.A_頂点;
            var l_u2 = l_当たり2.Value.A_頂点;
            var l_d1 = p_頂点[l_u1].Length - l_当たり1.Value.A_位置;
            var l_d2 = p_頂点[l_u2].Length - l_当たり2.Value.A_位置;
            if (l_u2 == (l_u1 ^ 1))
            {
                var l_断片長 = l_d1 + l_d2 - p_頂点[l_u1].Length;
                return new 組の結果(l_断片長 is >= 1 and <= C_挿入長の上限, l_断片長, false, 0, 0, 0, l_窓1, l_窓2);
            }

            if (l_u1 / 2 != l_u2 / 2 && l_d1 > 0 && l_d1 <= C_窓長 && l_d2 > 0 && l_d2 <= C_窓長)
            {
                var (l_始, l_終) = Get_正準辺(l_u1, l_u2 ^ 1);
                var l_範囲1 = Get_読んだ範囲(p_順リード, l_当たり1.Value, p_頂点);
                var l_範囲2 = Get_読んだ範囲(p_逆リード, l_当たり2.Value, p_頂点);
                return new 組の結果(false, 0, true, l_始, l_終, l_d1 + l_d2, l_窓1, l_窓2, l_始 == l_u1 ? l_範囲1 : l_範囲2, l_始 == l_u1 ? l_範囲2 : l_範囲1);
            }

            return new 組の結果(false, 0, false, 0, 0, 0, l_窓1, l_窓2);
        }

        /// <summary>
        /// リードが当たった種から、頂点と一致し続ける範囲を求める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_当たり">リードの当たり</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <returns>頂点の右端から種の左端の塩基までの距離 (右端の塩基を 1 とする) と、一致した長さ</returns>
        private static (int A_距離, int A_長さ) Get_読んだ範囲(string p_リード, (int A_頂点, int A_位置, int A_種のずれ) p_当たり, string[] p_頂点)
        {
            var l_頂点 = p_頂点[p_当たり.A_頂点].AsSpan(p_当たり.A_位置 + p_当たり.A_種のずれ);
            return (l_頂点.Length, l_頂点.CommonPrefixLength(p_リード.AsSpan(p_当たり.A_種のずれ)));
        }

        /// <summary>
        /// 1 本のリードの当たりが、頂点の右端の窓 (C_窓長) に当たっていれば、その頂点を返す
        /// </summary>
        /// <param name="p_当たり">当たりの頂点と位置、無ければ null</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <returns>窓に当たった頂点、当たらなければ null</returns>
        private static int? Get_窓の頂点((int A_頂点, int A_位置, int A_種のずれ)? p_当たり, string[] p_頂点)
        {
            if (p_当たり is not { } l_当たり)
            {
                return null;
            }

            var l_d = p_頂点[l_当たり.A_頂点].Length - l_当たり.A_位置;
            return l_d is > 0 and <= C_窓長 ? l_当たり.A_頂点 : null;
        }

        /// <summary>
        /// 頂点ごとの、右端の窓 (C_窓長 と長さの小さい方) に当たったリードの密度を求める
        /// </summary>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_頂点番号">頂点の番号</param>
        /// <returns>密度 (数 / min(C_窓長, 長さ))</returns>
        private static double Get_密度(int[] p_当たり数, string[] p_頂点, int p_頂点番号)
        {
            var l_窓の長さ = Math.Min(C_窓長, p_頂点[p_頂点番号].Length);
            return l_窓の長さ <= 0 ? 0 : (double)p_当たり数[p_頂点番号] / l_窓の長さ;
        }

        /// <summary>
        /// 多コピーの検査の基準の密度を、長さ C_窓長 以上でリードが当たった頂点の密度の中央値として求める (対象外で種の無い頂点は除く)
        /// </summary>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <returns>基準の密度、頂点が C_多コピーの判定に要る頂点数 未満なら null (検査しない)</returns>
        private static double? Get_多コピーの基準密度(int[] p_当たり数, string[] p_頂点)
        {
            var l_密度群 = new List<double>();
            for (var l_頂点 = 0; l_頂点 < p_頂点.Length; l_頂点++)
            {
                if (p_頂点[l_頂点].Length >= C_窓長 && p_当たり数[l_頂点] > 0)
                {
                    l_密度群.Add(Get_密度(p_当たり数, p_頂点, l_頂点));
                }
            }

            return l_密度群.Count < C_多コピーの判定に要る頂点数 ? null : StatsUtil.Get_中央値(l_密度群);
        }

        /// <summary>
        /// 候補の辺 u→x の端が多コピーの片と見なせるかを調べる<br/>
        /// u の右端の窓、または x^1 (x の左端の窓) の密度が、基準の C_多コピーとみなす密度の比 倍を超え、<br/>
        /// しかも濃いほうが薄いほうの C_多コピーとみなす両側の密度の比 倍を超えれば多コピーとする (片の側だけが濃い)
        /// </summary>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_u">始点の頂点</param>
        /// <param name="p_x">終点の頂点</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null</param>
        /// <returns>多コピーの端なら true</returns>
        private static bool Is多コピーの端(int[] p_当たり数, string[] p_頂点, int p_u, int p_x, double? p_基準密度)
        {
            if (p_基準密度 is not { } l_基準)
            {
                return false;
            }

            var l_u密度 = Get_密度(p_当たり数, p_頂点, p_u);
            var l_x密度 = Get_密度(p_当たり数, p_頂点, p_x ^ 1);
            var l_濃いほう = Math.Max(l_u密度, l_x密度);
            return l_濃いほう > C_多コピーとみなす密度の比 * l_基準 && l_濃いほう > C_多コピーとみなす両側の密度の比 * Math.Min(l_u密度, l_x密度);
        }

        /// <summary>
        /// 多コピーの端の形の辺 u→x で、濃いのが長い配列の片端だけ (被覆の偏り) かを調べる<br/>
        /// 濃い端 (u の右端の窓か x の左端の窓の濃いほう) を持つ配列が C_片端だけ濃い配列の最短長 以上で、その配列の反対の端の窓と薄いほうの端の窓が<br/>
        /// どちらも基準の C_多コピーとみなす密度の比 倍以下、濃い端が基準の C_片端だけ濃いとみなす密度の比の上限 倍以下なら真
        /// </summary>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_u">始点の頂点</param>
        /// <param name="p_x">終点の頂点</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null</param>
        /// <returns>片端だけ濃い長い配列なら true</returns>
        internal static bool Is片端だけ濃い長い配列(int[] p_当たり数, string[] p_頂点, int p_u, int p_x, double? p_基準密度)
        {
            if (p_基準密度 is not { } l_基準)
            {
                return false;
            }

            var l_u密度 = Get_密度(p_当たり数, p_頂点, p_u);
            var l_x密度 = Get_密度(p_当たり数, p_頂点, p_x ^ 1);
            var l_濃い頂点 = l_u密度 >= l_x密度 ? p_u : p_x ^ 1;
            var l_単一コピーの上限 = C_多コピーとみなす密度の比 * l_基準;
            return p_頂点[l_濃い頂点].Length >= C_片端だけ濃い配列の最短長
                && Math.Max(l_u密度, l_x密度) <= C_片端だけ濃いとみなす密度の比の上限 * l_基準
                && Math.Min(l_u密度, l_x密度) <= l_単一コピーの上限
                && Get_密度(p_当たり数, p_頂点, l_濃い頂点 ^ 1) <= l_単一コピーの上限;
        }

        /// <summary>
        /// 候補の辺 u→x の票が、両側の端の濃さに見合わないかを調べる<br/>
        /// u の右端の窓と x^1 (x の左端の窓) の密度の小さいほうが基準の r 倍のとき、Is票が濃さの比に見合わない で決める<br/>
        /// 両側とも多コピーの端 (コピー数の多いプラスミドなど) を、入れ違いのペアの票で繋がないため
        /// </summary>
        /// <param name="p_当たり数">頂点ごとの窓に当たったリードの数</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_u">始点の頂点</param>
        /// <param name="p_x">終点の頂点</param>
        /// <param name="p_基準密度">基準の密度、検査しないなら null</param>
        /// <param name="p_票数">辺の票数 (ペアの数)</param>
        /// <returns>票が濃さに見合わなければ true</returns>
        private static bool Is票が密度に見合わない(int[] p_当たり数, string[] p_頂点, int p_u, int p_x, double? p_基準密度, int p_票数)
        {
            if (p_基準密度 is not { } l_基準 || l_基準 <= 0D)
            {
                return false;
            }

            var l_比 = Math.Min(Get_密度(p_当たり数, p_頂点, p_u), Get_密度(p_当たり数, p_頂点, p_x ^ 1)) / l_基準;
            return Is票が濃さの比に見合わない(l_比, p_票数);
        }

        /// <summary>
        /// 薄いほうの端の濃さの比 r が C_票を濃さに比例させる比の下限 以上なのに、票が C_要るペア数 の r 倍に届かないかを調べる
        /// </summary>
        /// <param name="p_比">u の右端の窓と x の左端の窓の密度の小さいほう ÷ 基準の密度</param>
        /// <param name="p_票数">辺の票数 (ペアの数)</param>
        /// <returns>票が濃さに見合わなければ true</returns>
        internal static bool Is票が濃さの比に見合わない(double p_比, int p_票数)
        {
            return p_比 >= C_票を濃さに比例させる比の下限 && p_票数 < C_要るペア数 * p_比;
        }

        /// <summary>
        /// 全ライブラリのペアを、逆リードが空のものを飛ばして順に返す
        /// </summary>
        /// <param name="p_ライブラリ群">ペアのファイル</param>
        /// <returns>順リードと逆リードの組</returns>
        private static IEnumerable<(string A_順リード, string A_逆リード)> Get_全ペア(IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            foreach (var (l_順リード, l_逆リード) in p_ライブラリ群)
            {
                if (string.IsNullOrEmpty(l_逆リード))
                {
                    continue;
                }

                foreach (var l_ペア in FastqReader.Get_ペア塩基列(l_順リード, l_逆リード))
                {
                    yield return l_ペア;
                }
            }
        }

        /// <summary>
        /// 票から、相互に一意で間の見込みが範囲内の候補の辺を選ぶ
        /// </summary>
        /// <param name="p_票">正準辺ごとの票 (d1 + d2 の一覧)</param>
        /// <param name="p_挿入長">挿入長の中央値</param>
        /// <param name="p_要るペア数">相手を決める票数の下限</param>
        /// <returns>候補の辺 (u→x、u は u &lt; x^1 で一度だけ)</returns>
        private static List<候補の辺> Get_候補の辺(Dictionary<(int A_始, int A_終), List<int>> p_票, int p_挿入長, int p_要るペア数)
        {
            var l_向き = new Dictionary<(int A_始, int A_終), List<int>>();
            foreach (var (l_鍵, l_一覧) in p_票)
            {
                l_向き[(l_鍵.A_始, l_鍵.A_終)] = l_一覧;
                l_向き[(l_鍵.A_終 ^ 1, l_鍵.A_始 ^ 1)] = l_一覧;
            }

            var l_首位 = new Dictionary<int, (int A_x, List<int> A_一覧, int A_次点の票)>();
            foreach (var l_群 in l_向き.GroupBy(x => x.Key.A_始))
            {
                var l_並び = l_群.OrderByDescending(x => x.Value.Count).ThenBy(x => x.Key.A_終).ToList();
                var l_首位の票 = l_並び[0].Value.Count;
                var l_次点の票 = l_並び.Count > 1 ? l_並び[1].Value.Count : 0;
                if (l_首位の票 >= p_要るペア数 && l_首位の票 >= C_首位の優勢比 * l_次点の票)
                {
                    l_首位[l_群.Key] = (l_並び[0].Key.A_終, l_並び[0].Value, l_次点の票);
                }
            }

            var l_候補 = new List<候補の辺>();
            foreach (var l_u in l_首位.Keys.OrderBy(x => x))
            {
                var l_x = l_首位[l_u].A_x;
                if (l_u >= (l_x ^ 1) || l_u / 2 == l_x / 2)
                {
                    continue;
                }

                if (!l_首位.TryGetValue(l_x ^ 1, out var l_逆) || l_逆.A_x != (l_u ^ 1))
                {
                    continue;
                }

                var l_間の見込み = p_挿入長 - StatsUtil.Get_中央値(l_首位[l_u].A_一覧);
                if (l_間の見込み > Consts.ギャップ充填のギャップ長上限)
                {
                    continue;
                }

                l_候補.Add(new 候補の辺(l_u, l_x, l_間の見込み, l_首位[l_u].A_一覧.Count, Math.Max(l_首位[l_u].A_次点の票, l_逆.A_次点の票), l_首位[l_u].A_次点の票, l_逆.A_次点の票));
            }

            return l_候補;
        }

        /// <summary>
        /// 候補の辺の票のうち、両端のどちらでも、反復の写しを見分けるものを数える<br/>
        /// 写しの間で同じ塩基だけを読んだペアは、どの写しから来たかを示さない
        /// </summary>
        /// <param name="p_辺">候補の辺 u→x</param>
        /// <param name="p_読んだ範囲">正準辺ごとの、端へ向かって読んだ範囲 (読み始めの塩基の距離と、配列と一致した長さ)</param>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>写しを見分ける票の数</returns>
        private static int Get_写しを見分ける票の数(候補の辺 p_辺, Dictionary<(int A_始, int A_終), List<((int A_距離, int A_長さ) A_始側, (int A_距離, int A_長さ) A_終側)>> p_読んだ範囲, ReadMinimizerIndex p_索引, string[] p_頂点, int p_リード長)
        {
            var l_鍵 = Get_正準辺(p_辺.A_u, p_辺.A_x);
            var l_始側 = RepeatEntranceFinder.Get_反復の出口(p_索引, p_頂点[l_鍵.A_始], p_リード長);
            var l_終側 = RepeatEntranceFinder.Get_反復の出口(p_索引, p_頂点[l_鍵.A_終 ^ 1], p_リード長);
            return p_読んだ範囲[l_鍵].Count(x => l_始側?.Is見分ける(x.A_始側.A_距離, x.A_始側.A_長さ) != false && l_終側?.Is見分ける(x.A_終側.A_距離, x.A_終側.A_長さ) != false);
        }

        /// <summary>
        /// 2 回目の走査で、候補の辺ごとに、端に当たったペアの両方のリードを集める<br/>
        /// 1 つの辺につき C_局所リード数の上限 本まで、読んだ順に集める<br/>
        /// 集めるのは、どちらかのリードが端の窓に当たった組だけなので、1 回目の走査で窓に当たらなかった組は調べない
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_表">種の索引</param>
        /// <param name="p_ふるい">種の索引のふるい</param>
        /// <param name="p_窓に当たる組">1 回目の走査で、どちらかのリードが窓に当たった組の印 (読んだ順の番号)</param>
        /// <param name="p_ライブラリ群">ペアのファイル</param>
        /// <param name="p_候補">候補の辺</param>
        /// <param name="p_削り群">候補の辺ごとの、端の重なりを削ってから埋める長さ、削らなければ null (削る辺では、相方に種が無いペアも集める)</param>
        /// <param name="p_並列数">並列数</param>
        /// <returns>候補の辺ごとの局所リードと、削る辺で相方に種が無いペアのリード</returns>
        private static (List<読取証拠>[] 読み, List<読取証拠>[] 片側の読み) Get_局所リード群(string[] p_頂点, IReadOnlyDictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> p_表, SeedSieve p_ふるい, List<ulong> p_窓に当たる組, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, List<候補の辺> p_候補, List<(int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)?> p_削り群, int p_並列数)
        {
            var l_候補の鍵 = new Dictionary<(int A_始, int A_終), int>();
            var l_片側の鍵 = new Dictionary<int, (int A_候補, bool A_Isu)>();
            for (var l_候補の番号 = 0; l_候補の番号 < p_候補.Count; l_候補の番号++)
            {
                l_候補の鍵[(p_候補[l_候補の番号].A_u, p_候補[l_候補の番号].A_x ^ 1)] = l_候補の番号;
                if (p_削り群[l_候補の番号] is not null)
                {
                    l_片側の鍵[p_候補[l_候補の番号].A_u] = (l_候補の番号, true);
                    l_片側の鍵[p_候補[l_候補の番号].A_x ^ 1] = (l_候補の番号, false);
                }
            }

            var l_読み = new List<読取証拠>[p_候補.Count];
            var l_片側の読み = new List<読取証拠>[p_候補.Count];
            for (var l_読みの番号 = 0; l_読みの番号 < l_読み.Length; l_読みの番号++)
            {
                l_読み[l_読みの番号] = [];
                l_片側の読み[l_読みの番号] = [];
            }

            var l_結果群 = Get_全ペア(p_ライブラリ群)
                .AsParallel()
                .AsOrdered()
                .WithDegreeOfParallelism(p_並列数)
                .Select((l_ペア, l_番号) => (p_窓に当たる組[l_番号 / C_語のビット数] & (1UL << (l_番号 % C_語のビット数))) != 0UL
                    ? Get_該当の読み(l_ペア.A_順リード, l_ペア.A_逆リード, l_番号, p_頂点, p_表, p_ふるい, l_候補の鍵, l_片側の鍵)
                    : []);
            foreach (var l_群 in l_結果群)
            {
                foreach (var (l_候補番号, l_読取, l_Is片側) in l_群)
                {
                    var l_先 = l_Is片側 ? l_片側の読み[l_候補番号] : l_読み[l_候補番号];
                    if (l_先.Count < C_局所リード数の上限)
                    {
                        l_先.Add(l_読取);
                    }
                }
            }

            return (l_読み, l_片側の読み);
        }

        /// <summary>
        /// ペアの 2 本のリードが、候補の辺の u と x^1 の端に当たるかを調べ、当たれば局所リードを返す<br/>
        /// u に当たったリードはそのまま、x^1 に当たったリードは逆相補にして、u→x の向きで揃える
        /// </summary>
        /// <param name="p_順リード">順リード</param>
        /// <param name="p_逆リード">逆リード</param>
        /// <param name="p_番号">ペアの通し番号 (ペア ID になる)</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_表">種の索引</param>
        /// <param name="p_ふるい">種の索引のふるい</param>
        /// <param name="p_候補の鍵">(u, x^1) から候補の辺の番号への表</param>
        /// <param name="p_片側の鍵">端の重なりを削る辺の u と x^1 から、候補の辺の番号と u の側かへの表 (相方に種が無いペアも集める)</param>
        /// <returns>候補の辺の番号と局所リードと、相方に種が無いペアのリードかの組</returns>
        private static (int A_候補, 読取証拠 A_読取, bool A_Is片側)[] Get_該当の読み(string p_順リード, string p_逆リード, int p_番号, string[] p_頂点, IReadOnlyDictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> p_表, SeedSieve p_ふるい, Dictionary<(int A_始, int A_終), int> p_候補の鍵, Dictionary<int, (int A_候補, bool A_Isu)> p_片側の鍵)
        {
            var l_当たり1 = Get_当たり(p_順リード, p_表, p_頂点, p_ふるい);
            var l_当たり2 = Get_当たり(p_逆リード, p_表, p_頂点, p_ふるい);
            var l_ペアID = p_番号.ToString(CultureInfo.InvariantCulture);
            if (l_当たり1 is { } l_a1 && l_当たり2 is { } l_a2)
            {
                var l_d1 = p_頂点[l_a1.A_頂点].Length - l_a1.A_位置;
                var l_d2 = p_頂点[l_a2.A_頂点].Length - l_a2.A_位置;
                if (l_d1 > 0 && l_d1 <= C_窓長 && l_d2 > 0 && l_d2 <= C_窓長)
                {
                    if (p_候補の鍵.TryGetValue((l_a1.A_頂点, l_a2.A_頂点), out var l_候補1))
                    {
                        return
                        [
                            (l_候補1, new 読取証拠(p_順リード, l_ペアID), false),
                            (l_候補1, new 読取証拠(Util.V_逆相補_曖昧塩基あり(p_逆リード), l_ペアID), false),
                        ];
                    }

                    if (p_候補の鍵.TryGetValue((l_a2.A_頂点, l_a1.A_頂点), out var l_候補2))
                    {
                        return
                        [
                            (l_候補2, new 読取証拠(Util.V_逆相補_曖昧塩基あり(p_順リード), l_ペアID), false),
                            (l_候補2, new 読取証拠(p_逆リード, l_ペアID), false),
                        ];
                    }
                }
            }

            return Get_片側の読み(l_当たり1, p_順リード, p_逆リード, l_ペアID, p_頂点, p_片側の鍵) ?? Get_片側の読み(l_当たり2, p_逆リード, p_順リード, l_ペアID, p_頂点, p_片側の鍵) ?? [];
        }

        /// <summary>
        /// 端の重なりを削る辺で、ペアの一方のリードが u か x^1 の端の窓に当たれば、相方の当たり方を問わず、2 本を u→x の向きで揃えて返す<br/>
        /// u に当たったリードはそのままで相方は逆相補、x^1 に当たったリードは逆相補で相方はそのまま
        /// </summary>
        /// <param name="p_当たり">リードの当たり、無ければ null</param>
        /// <param name="p_当てたリード">当たりを調べたリード</param>
        /// <param name="p_相方">相方のリード</param>
        /// <param name="p_ペアID">ペア ID</param>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_片側の鍵">端の重なりを削る辺の u と x^1 から、候補の辺の番号と u の側かへの表</param>
        /// <returns>候補の辺の番号と局所リードの組、当たらなければ null</returns>
        private static (int A_候補, 読取証拠 A_読取, bool A_Is片側)[]? Get_片側の読み((int A_頂点, int A_位置, int A_種のずれ)? p_当たり, string p_当てたリード, string p_相方, string p_ペアID, string[] p_頂点, Dictionary<int, (int A_候補, bool A_Isu)> p_片側の鍵)
        {
            if (p_当たり is not { } l_当たり || !p_片側の鍵.TryGetValue(l_当たり.A_頂点, out var l_片側))
            {
                return null;
            }

            var l_d = p_頂点[l_当たり.A_頂点].Length - l_当たり.A_位置;
            return l_d is <= 0 or > C_窓長
                ? null
                : l_片側.A_Isu
                    ? [(l_片側.A_候補, new 読取証拠(p_当てたリード, p_ペアID), true), (l_片側.A_候補, new 読取証拠(Util.V_逆相補_曖昧塩基あり(p_相方), p_ペアID), true)]
                    : [(l_片側.A_候補, new 読取証拠(Util.V_逆相補_曖昧塩基あり(p_当てたリード), p_ペアID), true), (l_片側.A_候補, new 読取証拠(p_相方, p_ペアID), true)];
        }

        /// <summary>
        /// 候補の辺ごとに、アンカーの間を局所組み立てで埋める<br/>
        /// 局所リードが無い辺は、埋めずに到達不能とする
        /// </summary>
        /// <param name="p_頂点">頂点の文字列</param>
        /// <param name="p_候補">候補の辺</param>
        /// <param name="p_削り群">候補の辺ごとの、端の重なりを削ってから埋める長さ (u の末尾と x の先頭)、削らなければ null</param>
        /// <param name="p_読み">候補の辺ごとの局所リードと、削る辺で相方に種が無いペアのリード (今のリードで届かないときだけ足して埋め直す)</param>
        /// <returns>埋める配列 (埋まらなければ null)、判定、端の重なりを削って埋めた所に見込みの幅より長い道もあるかの配列</returns>
        private static (string?[] 結果, ギャップ充填判定[] 判定, bool[] 長い道) Get_局所結果群(string[] p_頂点, List<候補の辺> p_候補, List<(int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)?> p_削り群, (List<読取証拠>[] 読み, List<読取証拠>[] 片側の読み) p_読み)
        {
            var l_結果 = new string?[p_候補.Count];
            var l_判定 = new ギャップ充填判定[p_候補.Count];
            var l_長い道 = new bool[p_候補.Count];
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            _ = Parallel.For(0, p_候補.Count, l_並列設定, i =>
            {
                if (p_読み.読み[i].Count + p_読み.片側の読み[i].Count == 0)
                {
                    l_判定[i] = ギャップ充填判定.到達不能;
                    return;
                }

                var (l_u側, l_x側, _, _) = p_削り群[i] ?? (0, 0, 0, 0);
                var l_u文字列 = p_頂点[p_候補[i].A_u][..^l_u側];
                var l_x文字列 = p_頂点[p_候補[i].A_x][l_x側..];
                var (l_ギャップ, l_余裕幅) = Get_局所ギャップ(l_u文字列, l_x文字列, p_候補[i], p_削り群[i]);
                var l_局所判定 = ギャップ充填判定.到達不能;
                l_結果[i] = p_読み.読み[i].Count == 0 ? null : LocalAssembler.Get_適応kの局所結果(l_ギャップ, p_読み.読み[i], C_局所k, out l_局所判定, l_余裕幅);
                if (l_結果[i] is null && l_局所判定 == ギャップ充填判定.到達不能 && p_読み.片側の読み[i].Count > 0)
                {
                    l_結果[i] = LocalAssembler.Get_適応kの局所結果(l_ギャップ, [.. p_読み.読み[i], .. p_読み.片側の読み[i]], C_局所k, out l_局所判定, l_余裕幅);
                }

                l_判定[i] = l_局所判定;
                l_長い道[i] = p_削り群[i] is not null && l_結果[i] is not null && Is長い道がある(l_ギャップ.A_長さ + l_余裕幅, l_ギャップ.A_左アンカー, l_ギャップ.A_右アンカー, [.. p_読み.読み[i], .. p_読み.片側の読み[i]]);
            });
            return (l_結果, l_判定, l_長い道);
        }

        /// <summary>
        /// 端の重なりを削って埋めた所に、見込みの幅の上限より長い道があるか<br/>
        /// 上限 + 1 から上限 + 2 × C_長い道を探す幅 + 1 の長さを、k = C_局所k と C_長い道を探す小さいk の固定の k で探し、どちらかで到達不能でなければ真
        /// </summary>
        /// <param name="p_幅の上限">見込みの間の長さに余裕幅を足した長さ</param>
        /// <param name="p_左">左のアンカー</param>
        /// <param name="p_右">右のアンカー</param>
        /// <param name="p_局所リード">局所リード (相方に種が無いペアのリードも含める)</param>
        /// <returns>長い道があれば真</returns>
        private static bool Is長い道がある(int p_幅の上限, string p_左, string p_右, List<読取証拠> p_局所リード)
        {
            var l_ギャップ = new 局所ギャップ(0, 0, p_幅の上限 + C_長い道を探す幅 + 1, p_左, p_右);
            return new[] { C_局所k, C_長い道を探す小さいk }.Any(k =>
            {
                _ = LocalAssembler.Get_固定kの局所結果(l_ギャップ, p_局所リード, k, out var l_判定, C_長い道を探す幅);
                return l_判定 != ギャップ充填判定.到達不能;
            });
        }

        /// <summary>
        /// 反復の端の辺を、短い反復として長さ不明のギャップで繋ぐか<br/>
        /// 票が C_短い反復で繋ぐのに要るペア数 以上で、短い側の端に競う相手が無く (Is短い側に競う相手が無い)、共有が端の近くに限られ (Is短い反復の端)、多コピーの端でもないときだけ真
        /// </summary>
        /// <param name="p_辺">候補の辺</param>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <param name="p_重なり">u の末尾と x の先頭の重なりの長さ、無ければ null</param>
        /// <param name="p_Is多コピー">多コピーの端か、票が端の濃さに見合わないか</param>
        /// <returns>短い反復として繋ぐなら真</returns>
        private static bool Is短い反復で繋ぐ辺(候補の辺 p_辺, string p_u文字列, string p_x文字列, int? p_重なり, bool p_Is多コピー)
        {
            return p_辺.A_票数 >= C_短い反復で繋ぐのに要るペア数 && Is短い側に競う相手が無い(p_辺.A_票数, p_u文字列.Length, p_x文字列.Length, p_辺.A_u端の次点, p_辺.A_x端の次点) && Is短い反復の端(p_u文字列, p_x文字列, p_重なり) && !p_Is多コピー;
        }

        /// <summary>
        /// 反復の端の辺で、長さ C_窓長 以下の頂点の繋ぐ側の端に入ってくる次点の、C_反復の端に要る優勢比 倍以上の票があるか
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_u長">u の長さ</param>
        /// <param name="p_x長">x の長さ</param>
        /// <param name="p_u端の次点">u の端での次点の票数</param>
        /// <param name="p_x端の次点">x の左端での次点の票数</param>
        /// <returns>短い側の次点に負けなければ真 (両方とも C_窓長 より長ければ真)</returns>
        internal static bool Is短い側に競う相手が無い(int p_票数, int p_u長, int p_x長, int p_u端の次点, int p_x端の次点)
        {
            var l_短い側の次点 = Math.Max(p_u長 <= C_窓長 ? p_u端の次点 : 0, p_x長 <= C_窓長 ? p_x端の次点 : 0);
            return p_票数 >= C_反復の端に要る優勢比 * l_短い側の次点;
        }

        /// <summary>
        /// 票が C_印で繋ぐのに要るペア数 に届かない候補の辺を、印で繋ぐか<br/>
        /// 両端の次点の票がどちらも C_票の少ない辺で許す次点の票 以下のときだけ真 (票が C_印で繋ぐのに要るペア数 以上なら、今の道で繋ぐので偽)
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">u の端と x の左端での次点の票数の大きいほう</param>
        /// <returns>票の少ない辺として印で繋ぐなら真</returns>
        internal static bool Is票の少ない辺を印で繋ぐ(int p_票数, int p_次点の票)
        {
            return p_票数 < C_印で繋ぐのに要るペア数 && p_次点の票 <= C_票の少ない辺で許す次点の票;
        }

        /// <summary>
        /// 辺に、票の上で競う相手が無いか<br/>
        /// 票が C_要るペア数 以上で、両端の次点の票の C_反復の端に要る優勢比 倍以上なら真
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">u の端と x の左端での次点の票数の大きいほう</param>
        /// <returns>競う相手が無ければ真</returns>
        internal static bool Is競う相手の無い辺(int p_票数, int p_次点の票)
        {
            return p_票数 >= C_要るペア数 && p_票数 >= C_反復の端に要る優勢比 * p_次点の票;
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しで、候補の辺を扱うか<br/>
        /// 票の少ない辺 (票が C_要るペア数 未満なら、繋ぐ端の片が短くないもの) か、競う相手の無い反復の端の辺なら真
        /// </summary>
        /// <param name="p_辺">候補の辺</param>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>扱うなら真</returns>
        private static bool Is票の少ない辺だけの橋渡しで扱う辺(候補の辺 p_辺, string p_u文字列, string p_x文字列)
        {
            return (Is票の少ない辺を印で繋ぐ(p_辺.A_票数, p_辺.A_次点の票) && (p_辺.A_票数 >= C_要るペア数 || !Is繋ぐ端の片が短い(p_u文字列, p_x文字列)))
                || (Is競う相手の無い辺(p_辺.A_票数, p_辺.A_次点の票) && Is反復の端(p_u文字列, p_x文字列, Get_重なりの長さ(p_u文字列, p_x文字列)));
        }

        /// <summary>
        /// 繋ぐ端の、ギャップ (N の列か未確認の繋ぎ目の印) の先の片が短いか<br/>
        /// u の末尾か x の先頭の C_対象の最短長 に N か Consts.未確認の繋ぎ目 があれば真
        /// </summary>
        /// <param name="p_u文字列">u の配列 (末尾が繋ぐ端)</param>
        /// <param name="p_x文字列">x の配列 (先頭が繋ぐ端)</param>
        /// <returns>どちらかの端の片が短ければ真</returns>
        internal static bool Is繋ぐ端の片が短い(string p_u文字列, string p_x文字列)
        {
            return p_u文字列.AsSpan(Math.Max(0, p_u文字列.Length - C_対象の最短長)).ContainsAny(Consts.塩基コード.N, Consts.未確認の繋ぎ目) || p_x文字列.AsSpan(0, Math.Min(C_対象の最短長, p_x文字列.Length)).ContainsAny(Consts.塩基コード.N, Consts.未確認の繋ぎ目);
        }

        /// <summary>
        /// 反復の端の辺を、票の少ない辺として長さ不明のギャップで繋ぐか<br/>
        /// 票の少ない辺 (Is票の少ない辺を印で繋ぐ) で、ペアの間の見込みが −C_票の少ない反復の端で許す重なりの見込み 以上のときだけ真
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">u の端と x の左端での次点の票数の大きいほう</param>
        /// <param name="p_間の長さ">ペアの間の見込み (負なら重なり)</param>
        /// <returns>票の少ない反復の端の辺として繋ぐなら真</returns>
        internal static bool Is票の少ない反復の端を繋ぐ(int p_票数, int p_次点の票, int p_間の長さ)
        {
            return Is票の少ない辺を印で繋ぐ(p_票数, p_次点の票) && p_間の長さ >= -C_票の少ない反復の端で許す重なりの見込み;
        }

        /// <summary>
        /// u の末尾と x の先頭が共有する 25-mer が、2 つの端の重なり (写しの違いを含んでよい) の形に並ぶとき、その重なりを両側から削る長さを返す<br/>
        /// u の末尾と x の先頭の窓 (C_窓長) で、どちらの窓でも 1 回だけ現れる 25-mer のうち共有するものが C_端の重なりに要る種数 以上あり、<br/>
        /// x の先頭から進むほど u の端に近づき (u の端からの距離が狭義に減る)、x の先頭と u の端から C_端の重なりの端の余白 以内に届くときだけ、重なりとみなす<br/>
        /// 削る長さは、u 側が最も遠い共有の 25-mer の始まりから端まで、x 側が先頭から最も遠い共有の 25-mer の終わりまで<br/>
        /// 共有が窓の端に届くとき、削ったあとの片が C_アンカー長 より短いとき、削ったあとの端どうしもまだ反復の端 (Is反復の端) のときは null
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>u の末尾から削る長さ、x の先頭から削る長さ、x の先頭の最初の共有より前の長さ、u の末尾の最後の共有より後ろの長さ。重なりの形でなければ null</returns>
        internal static (int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り)? Get_端の重なりの削り長(string p_u文字列, string p_x文字列)
        {
            var l_u末尾 = p_u文字列[Math.Max(0, p_u文字列.Length - C_窓長)..];
            var l_x先頭 = p_x文字列[..Math.Min(C_窓長, p_x文字列.Length)];
            var l_組 = Get_共有の種の組(p_u文字列, p_x文字列);
            if (l_組.Count < C_端の重なりに要る種数)
            {
                return null;
            }

            for (var l_組の番号 = 1; l_組の番号 < l_組.Count; l_組の番号++)
            {
                if (l_組[l_組の番号].A_u距離 >= l_組[l_組の番号 - 1].A_u距離)
                {
                    return null;
                }
            }

            var l_u側 = l_組[0].A_u距離;
            var l_x側 = l_組[^1].A_x位置 + C_種長;
            if (l_組[0].A_x位置 > C_端の重なりの端の余白 || l_組[^1].A_u距離 > C_端の重なりの端の余白 + C_種長)
            {
                return null;
            }

            var l_Is窓の端に届く = l_u側 > l_u末尾.Length - C_種長 || l_x側 > l_x先頭.Length - C_種長;
            return l_Is窓の端に届く || p_u文字列.Length - l_u側 < C_アンカー長 || p_x文字列.Length - l_x側 < C_アンカー長 || Is反復の端(p_u文字列[..^l_u側], p_x文字列[l_x側..], null) ? null : (l_u側, l_x側, l_組[0].A_x位置, l_組[^1].A_u距離 - C_種長);
        }

        /// <summary>
        /// u の末尾と x の先頭の窓 (C_窓長) で、どちらの窓でも 1 回だけ現れる 25-mer のうち共有するものを、x の先頭からの位置と u の端からの距離の組にして返す
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>共有の 25-mer ごとの (x の先頭からの位置, u の末尾の窓の端からの距離)。x の位置の順 (同じなら距離の順)</returns>
        private static List<(int A_x位置, int A_u距離)> Get_共有の種の組(string p_u文字列, string p_x文字列)
        {
            var l_u末尾 = p_u文字列[Math.Max(0, p_u文字列.Length - C_窓長)..];
            var l_x先頭 = p_x文字列[..Math.Min(C_窓長, p_x文字列.Length)];
            var l_u位置 = Get_一度だけの種の位置(l_u末尾);
            var l_x位置 = Get_一度だけの種の位置(l_x先頭);
            var l_組 = new List<(int A_x位置, int A_u距離)>();
            foreach (var (l_キー, l_x始) in l_x位置)
            {
                if (l_x始 >= 0 && l_u位置.TryGetValue(l_キー, out var l_u始) && l_u始 >= 0)
                {
                    l_組.Add((l_x始, l_u末尾.Length - l_u始));
                }
            }

            l_組.Sort();
            return l_組;
        }

        /// <summary>
        /// u の末尾と x の先頭が重なりうる最も長い長さを返す<br/>
        /// u の末尾と x の先頭の窓 (C_窓長) が共有する 25-mer のうち、u の端から最も遠いものの始まりまでの長さと、x の先頭から最も遠いものの終わりまでの長さの、短いほう (共有が無ければ 0)
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>重なりうる最も長い長さ</returns>
        internal static int Get_重なりうる長さ(string p_u文字列, string p_x文字列)
        {
            var l_u末尾 = p_u文字列[Math.Max(0, p_u文字列.Length - C_窓長)..];
            var l_x位置 = Get_種の位置(p_x文字列[..Math.Min(C_窓長, p_x文字列.Length)], p_Is最初: false);
            var l_u側 = 0;
            var l_x側 = 0;
            foreach (var (l_キー, l_u始) in Get_種の位置(l_u末尾, p_Is最初: true))
            {
                if (l_x位置.TryGetValue(l_キー, out var l_x始))
                {
                    l_u側 = Math.Max(l_u側, l_u末尾.Length - l_u始);
                    l_x側 = Math.Max(l_x側, l_x始 + C_種長);
                }
            }

            return Math.Min(l_u側, l_x側);
        }

        /// <summary>
        /// u の末尾と x の先頭の共有 (Get_共有の種の組) が、1 つの重なりの形に並ばず、縦の反復の写しどうしのように入り組むか<br/>
        /// 共有が C_端の重なりに要る種数 以上あり、x の位置の順に並べたとき、u の端からの距離が前の共有以上になる所が 1 つ以上あれば真
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>共有が入り組んでいれば真</returns>
        internal static bool Is共有が入り組む(string p_u文字列, string p_x文字列)
        {
            var l_組 = Get_共有の種の組(p_u文字列, p_x文字列);
            return l_組.Count >= C_端の重なりに要る種数 && l_組.Zip(l_組.Skip(1), static (a, b) => b.A_u距離 >= a.A_u距離).Any(static x => x);
        }

        /// <summary>
        /// 端の重なりを削っても局所組み立てで埋まらない辺で、重なりの 2 つの写しのうち、リードに続けて出てくるほうを返す<br/>
        /// u の写しは最初の共有の 25-mer から u の末尾の余りの手前まで、x の写しは x の先頭の余りから最後の共有の 25-mer の終わりまでで、どちらも削ったあとの両側の片の間に入れる<br/>
        /// 片方の写しだけが Is写しがリードに続けて出る を満たせばその写し、2 つの写しが同じならその写しが満たすときだけ返す。どちらも満たすか、どちらも満たさなければ null
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <param name="p_削り">端の重なりの削る長さと、x の先頭と u の末尾の共有の外の長さ (Get_端の重なりの削り長)</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>選んだ写し、選べなければ null</returns>
        internal static string? Get_リードで選んだ写し(ReadMinimizerIndex p_索引, string p_u文字列, string p_x文字列, (int A_u側, int A_x側, int A_x先頭の余り, int A_u末尾の余り) p_削り, int p_リード長)
        {
            var l_左 = p_u文字列[..^p_削り.A_u側];
            var l_右 = p_x文字列[p_削り.A_x側..];
            var l_u写し = p_u文字列[(p_u文字列.Length - p_削り.A_u側)..(p_u文字列.Length - p_削り.A_u末尾の余り)];
            var l_x写し = p_x文字列[p_削り.A_x先頭の余り..p_削り.A_x側];
            var l_窓長 = Math.Max(ReadMinimizerIndex.C_最短の問い合わせ長, p_リード長 / C_写しを確かめる窓の分母);
            var l_Isu = Is写しがリードに続けて出る(p_索引, l_左, l_u写し, l_右, l_窓長);
            if (l_u写し == l_x写し)
            {
                return l_Isu ? l_u写し : null;
            }

            var l_Isx = Is写しがリードに続けて出る(p_索引, l_左, l_x写し, l_右, l_窓長);
            return l_Isu == l_Isx ? null : l_Isu ? l_u写し : l_x写し;
        }

        /// <summary>
        /// 左の片の末尾、写し、右の片の先頭を繋いだ配列で、写しに 1 塩基以上掛かる長さ p_窓長 の窓が、どれもリードに C_埋め方の支持数の下限 か所以上出てくるか<br/>
        /// 片が窓長 - 1 より短いときと、A・C・G・T 以外を含む窓があるときは偽
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_左">左の片</param>
        /// <param name="p_写し">間に入れる写し</param>
        /// <param name="p_右">右の片</param>
        /// <param name="p_窓長">確かめる窓の長さ</param>
        /// <returns>どの窓もリードに出てくれば真</returns>
        internal static bool Is写しがリードに続けて出る(ReadMinimizerIndex p_索引, string p_左, string p_写し, string p_右, int p_窓長)
        {
            var l_余白 = p_窓長 - 1;
            if (p_左.Length < l_余白 || p_右.Length < l_余白)
            {
                return false;
            }

            var l_繋いだ配列 = string.Concat(p_左.AsSpan(p_左.Length - l_余白), p_写し, p_右.AsSpan(0, l_余白));
            for (var l_繋いだ配列の位置 = 0; l_繋いだ配列の位置 + p_窓長 <= l_繋いだ配列.Length; l_繋いだ配列の位置++)
            {
                var l_窓 = l_繋いだ配列.AsSpan(l_繋いだ配列の位置, p_窓長);
                if (l_窓.IndexOfAnyExcept(Consts.塩基文字) >= 0 || p_索引.Get_出現数(l_窓, C_埋め方の支持数の下限) < C_埋め方の支持数の下限)
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 端の重なりを削って局所組み立てで埋めた配列を、両側の片の C_削って埋めた形を確かめる余白 ずつと繋いだ配列が、リードで確かめられる長さなのにリードに無いか<br/>
        /// 繋いだ配列がリード長以下で A・C・G・T だけのとき、リードに C_埋め方の支持数の下限 か所未満しか出てこなければ真<br/>
        /// 片が余白より短いとき、リード長より長いとき、A・C・G・T 以外を含むときは確かめられないので偽 (埋める)
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u削った後">末尾の重なりを削った u の文字列</param>
        /// <param name="p_埋める配列">局所組み立てで埋めた配列</param>
        /// <param name="p_x削った後">先頭の重なりを削った x の文字列</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>埋めた形がリードに無ければ真</returns>
        internal static bool Is削って埋めた形がリードに無い(ReadMinimizerIndex p_索引, string p_u削った後, string p_埋める配列, string p_x削った後, int p_リード長)
        {
            if (p_u削った後.Length < C_削って埋めた形を確かめる余白 || p_x削った後.Length < C_削って埋めた形を確かめる余白)
            {
                return false;
            }

            var l_繋いだ配列 = string.Concat(p_u削った後.AsSpan(p_u削った後.Length - C_削って埋めた形を確かめる余白), p_埋める配列, p_x削った後.AsSpan(0, C_削って埋めた形を確かめる余白));
            return l_繋いだ配列.Length <= p_リード長
                && l_繋いだ配列.AsSpan().IndexOfAnyExcept(Consts.塩基文字) < 0
                && p_索引.Get_出現数(l_繋いだ配列, C_埋め方の支持数の下限) < C_埋め方の支持数の下限;
        }

        /// <summary>
        /// 見込みの幅より長い道もある、端の重なりを削って埋めた配列を、両側の片の C_長い道もある埋め方を確かめる余白 ずつと繋いだ配列が、リードに C_埋め方の支持数の下限 か所以上出てくるか<br/>
        /// 索引が無いとき、片が余白より短いとき、繋いだ配列がリード長より長いとき、A・C・G・T 以外を含むときは確かめられないので偽 (埋めない)
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u削った後">末尾の重なりを削った u の文字列</param>
        /// <param name="p_埋める配列">局所組み立てで埋めた配列</param>
        /// <param name="p_x削った後">先頭の重なりを削った x の文字列</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>埋めた形がリードにあれば真</returns>
        internal static bool Is長い道もある埋め方がリードにある(ReadMinimizerIndex? p_索引, string p_u削った後, string p_埋める配列, string p_x削った後, int p_リード長)
        {
            if (p_索引 is null || p_u削った後.Length < C_長い道もある埋め方を確かめる余白 || p_x削った後.Length < C_長い道もある埋め方を確かめる余白)
            {
                return false;
            }

            var l_繋いだ配列 = string.Concat(p_u削った後.AsSpan(p_u削った後.Length - C_長い道もある埋め方を確かめる余白), p_埋める配列, p_x削った後.AsSpan(0, C_長い道もある埋め方を確かめる余白));
            return l_繋いだ配列.Length <= p_リード長
                && l_繋いだ配列.AsSpan().IndexOfAnyExcept(Consts.塩基文字) < 0
                && p_索引.Get_出現数(l_繋いだ配列, C_埋め方の支持数の下限) >= C_埋め方の支持数の下限;
        }

        /// <summary>
        /// 配列に現れる 25-mer の正準形ごとの位置を求める<br/>
        /// 2 回以上現れる正準形の位置は -1 にする
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>正準形から位置 (2 回以上なら -1) への表 (A/C/G/T 以外を含む 25-mer は除く)</returns>
        private static Dictionary<ulong, int> Get_一度だけの種の位置(string p_配列)
        {
            var l_表 = new Dictionary<ulong, int>();
            for (var l_配列の位置 = 0; l_配列の位置 + C_種長 <= p_配列.Length; l_配列の位置++)
            {
                if (Is成功_キー(p_配列.AsSpan(l_配列の位置, C_種長), out var l_キー, out _))
                {
                    l_表[l_キー] = l_表.ContainsKey(l_キー) ? -1 : l_配列の位置;
                }
            }

            return l_表;
        }

        /// <summary>
        /// 局所組み立てで埋めた配列が、u の末尾と x の先頭の配列の一致による重なりと食い違い、リードでも確かめられないか<br/>
        /// 重なりの 2 つの写し (u の末尾と x の先頭) と、その間に埋めた配列と、写しの外の C_埋め方を確かめる余白 ずつを繋いだ配列を作る<br/>
        /// それがリード長以下で A・C・G・T だけのとき、リードに C_埋め方の支持数の下限 か所未満しか出てこなければ真<br/>
        /// u か x が重なりと余白より短いとき、リード長より長いとき、A・C・G・T 以外を含むときは確かめられないので偽 (今のまま埋める)
        /// </summary>
        /// <param name="p_索引">リードの索引</param>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_埋める配列">局所組み立てで埋めた配列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <param name="p_重なり長">配列の一致で決めた重なりの長さ</param>
        /// <param name="p_リード長">代表リード長</param>
        /// <returns>埋め方がリードに無ければ真</returns>
        internal static bool Is重なりと食い違う埋め方(ReadMinimizerIndex p_索引, string p_u文字列, string p_埋める配列, string p_x文字列, int p_重なり長, int p_リード長)
        {
            var l_片側の長さ = p_重なり長 + C_埋め方を確かめる余白;
            if (p_u文字列.Length < l_片側の長さ || p_x文字列.Length < l_片側の長さ)
            {
                return false;
            }

            var l_繋いだ配列 = string.Concat(p_u文字列.AsSpan(p_u文字列.Length - l_片側の長さ), p_埋める配列, p_x文字列.AsSpan(0, l_片側の長さ));
            return l_繋いだ配列.Length <= p_リード長
                && l_繋いだ配列.AsSpan().IndexOfAnyExcept(Consts.塩基文字) < 0
                && p_索引.Get_出現数(l_繋いだ配列, C_埋め方の支持数の下限) < C_埋め方の支持数の下限;
        }

        /// <summary>
        /// u の末尾と x の先頭が完全に一致する重なりの長さを、配列の一致で求める (u の末尾の窓は C_重なりを探す窓長)
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <returns>重なりの長さ、決められなければ null</returns>
        private static int? Get_重なりの長さ(string p_u文字列, string p_x文字列)
        {
            var l_窓 = p_u文字列[Math.Max(0, p_u文字列.Length - C_重なりを探す窓長)..];
            return Scaffolder.Get_配列の一致で決めた重なり長(new StringBuilder(l_窓), p_x文字列, C_重なりを探すk長);
        }

        /// <summary>
        /// 候補の辺の両端が反復の端かを調べる<br/>
        /// u の末尾 C_反復を調べる長さ (重なり o があれば最後の o bp を除く) と、x の先頭 C_反復を調べる長さ で、
        /// 両方に現れる正準の 25-mer が C_共有を許す数 を超えれば反復の端とする
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <param name="p_重なり">u の末尾と x の先頭の重なりの長さ、無ければ null</param>
        /// <returns>反復の端なら true</returns>
        internal static bool Is反復の端(string p_u文字列, string p_x文字列, int? p_重なり)
        {
            var l_u末尾 = p_u文字列[Math.Max(0, p_u文字列.Length - C_反復を調べる長さ)..];
            var l_除く = Math.Min(p_重なり ?? 0, l_u末尾.Length);
            l_u末尾 = l_u末尾[..(l_u末尾.Length - l_除く)];
            var l_x先頭 = p_x文字列[..Math.Min(C_反復を調べる長さ, p_x文字列.Length)];
            var l_x種 = Get_種の集合(l_x先頭);
            var l_共有 = 0;
            foreach (var l_キー in Get_種の集合(l_u末尾))
            {
                if (l_x種.Contains(l_キー))
                {
                    l_共有++;
                }
            }

            return l_共有 > C_共有を許す数;
        }

        /// <summary>
        /// 反復の端の組で、u の末尾と x の先頭が共有する 25-mer が、どちらも端から C_短い反復とみなす長さ 以内にだけあるか<br/>
        /// 末尾・先頭の取り方は Is反復の端 と同じ (重なり o があれば u の最後の o bp を除く)
        /// </summary>
        /// <param name="p_u文字列">u の文字列</param>
        /// <param name="p_x文字列">x の文字列</param>
        /// <param name="p_重なり">u の末尾と x の先頭の重なりの長さ、無ければ null</param>
        /// <returns>共有が端の近くに限られていれば true</returns>
        private static bool Is短い反復の端(string p_u文字列, string p_x文字列, int? p_重なり)
        {
            var l_u末尾 = p_u文字列[Math.Max(0, p_u文字列.Length - C_反復を調べる長さ)..];
            var l_除く = Math.Min(p_重なり ?? 0, l_u末尾.Length);
            l_u末尾 = l_u末尾[..(l_u末尾.Length - l_除く)];
            var l_x先頭 = p_x文字列[..Math.Min(C_反復を調べる長さ, p_x文字列.Length)];
            var l_u位置 = Get_種の位置(l_u末尾, p_Is最初: true);
            var l_x位置 = Get_種の位置(l_x先頭, p_Is最初: false);
            foreach (var (l_キー, l_u始) in l_u位置)
            {
                if (l_x位置.TryGetValue(l_キー, out var l_x始) && (l_u末尾.Length - l_u始 > C_短い反復とみなす長さ || l_x始 + C_種長 > C_短い反復とみなす長さ))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// 配列に現れる 25-mer の正準形ごとの位置を求める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is最初">最初の位置を取るか (false なら最後の位置)</param>
        /// <returns>正準形から位置への表 (A/C/G/T 以外を含む 25-mer は除く)</returns>
        private static Dictionary<ulong, int> Get_種の位置(string p_配列, bool p_Is最初)
        {
            var l_表 = new Dictionary<ulong, int>();
            for (var l_配列の位置 = 0; l_配列の位置 + C_種長 <= p_配列.Length; l_配列の位置++)
            {
                if (Is成功_キー(p_配列.AsSpan(l_配列の位置, C_種長), out var l_キー, out _) && (!p_Is最初 || !l_表.ContainsKey(l_キー)))
                {
                    l_表[l_キー] = l_配列の位置;
                }
            }

            return l_表;
        }

        /// <summary>
        /// 配列に現れる 25-mer の正準形の集合を求める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>正準形の集合 (A/C/G/T 以外を含む 25-mer は除く)</returns>
        private static HashSet<ulong> Get_種の集合(string p_配列)
        {
            var l_集合 = new HashSet<ulong>();
            for (var l_配列の位置 = 0; l_配列の位置 + C_種長 <= p_配列.Length; l_配列の位置++)
            {
                if (Is成功_キー(p_配列.AsSpan(l_配列の位置, C_種長), out var l_キー, out _))
                {
                    _ = l_集合.Add(l_キー);
                }
            }

            return l_集合;
        }

        /// <summary>
        /// 配列の 25-mer の正準形と、その向きの印を求める
        /// </summary>
        /// <param name="p_断片">25-mer</param>
        /// <param name="p_正準">正準形の 2 ビット表現</param>
        /// <param name="p_順向き">断片そのものが正準形か</param>
        /// <returns>求めたか (A/C/G/T 以外を含めば false)</returns>
        private static bool Is成功_キー(ReadOnlySpan<char> p_断片, out ulong p_正準, out bool p_順向き)
        {
            var l_順 = 0UL;
            var l_逆 = 0UL;
            foreach (var l_塩基 in p_断片)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(l_塩基);
                if (l_値 < 0)
                {
                    p_正準 = 0UL;
                    p_順向き = false;
                    return false;
                }

                l_順 = (l_順 << 2) | (uint)l_値;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_種長 - 1)));
            }

            p_正準 = Math.Min(l_順, l_逆);
            p_順向き = l_順 == p_正準;
            return true;
        }

        /// <summary>
        /// 配列の 25-mer の正準形を、数えたい正準形の表 (数は 0 で入っている) に数え足す
        /// </summary>
        /// <param name="p_配列">順向きの配列 (対象外も含む)</param>
        /// <param name="p_数">正準形ごとの出現数 (表に無いものは数えない)</param>
        private static void V_数える(string p_配列, Dictionary<ulong, int> p_数)
        {
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            foreach (var l_塩基 in p_配列)
            {
                var l_値 = ReadEndJoiner.Get_塩基値(l_塩基);
                if (l_値 < 0)
                {
                    l_連続 = 0;
                    l_順 = 0UL;
                    l_逆 = 0UL;
                    continue;
                }

                l_順 = ((l_順 << 2) | (uint)l_値) & C_種のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_値) << (2 * (C_種長 - 1)));
                l_連続 = Math.Min(l_連続 + 1, C_種長);
                if (l_連続 < C_種長)
                {
                    continue;
                }

                var l_正準 = Math.Min(l_順, l_逆);
                if (p_数.TryGetValue(l_正準, out var l_数))
                {
                    p_数[l_正準] = l_数 + 1;
                }
            }
        }

        /// <summary>
        /// 1 組のペアの結果 (挿入長の標本、または辺の票)
        /// </summary>
        /// <param name="A_標本あり">挿入長の標本があるか</param>
        /// <param name="A_挿入長">挿入長の標本</param>
        /// <param name="A_票あり">辺の票があるか</param>
        /// <param name="A_始">票の正準辺の始点</param>
        /// <param name="A_終">票の正準辺の終点</param>
        /// <param name="A_和">d1 + d2</param>
        /// <param name="A_窓の頂点1">順リードが窓 (右端 C_窓長) に当たったときの頂点、当たらなければ null</param>
        /// <param name="A_窓の頂点2">逆リードが窓 (右端 C_窓長) に当たったときの頂点、当たらなければ null</param>
        /// <param name="A_始側">始点の右端へ向かって読んだ範囲 (読み始めの塩基の距離と、配列と一致した長さ)</param>
        /// <param name="A_終側">終点の左端へ向かって読んだ範囲</param>
        private readonly record struct 組の結果(bool A_標本あり, int A_挿入長, bool A_票あり, int A_始, int A_終, int A_和, int? A_窓の頂点1, int? A_窓の頂点2, (int A_距離, int A_長さ) A_始側 = default, (int A_距離, int A_長さ) A_終側 = default);

        /// <summary>
        /// 候補の辺 (u→x) と、u と x の端の間の見込み
        /// </summary>
        /// <param name="A_u">始点の頂点</param>
        /// <param name="A_x">終点の頂点</param>
        /// <param name="A_間の長さ">間の見込み (挿入長 − d1 − d2 の中央値)</param>
        /// <param name="A_票数">首位の辺の票数 (ペアの数)</param>
        /// <param name="A_次点の票">u の端と x の左端での次点の票数の大きいほう (次点が無ければ 0)</param>
        /// <param name="A_u端の次点">u の端での次点の票数 (次点が無ければ 0)</param>
        /// <param name="A_x端の次点">x の左端での次点の票数 (次点が無ければ 0)</param>
        private readonly record struct 候補の辺(int A_u, int A_x, int A_間の長さ, int A_票数, int A_次点の票 = 0, int A_u端の次点 = 0, int A_x端の次点 = 0);

        #endregion
    }
}
