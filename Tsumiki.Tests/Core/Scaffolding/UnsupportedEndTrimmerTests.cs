using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終配列の端の、リードに無い形を削る処理 (UnsupportedEndTrimmer) の検証
    /// </summary>
    public class UnsupportedEndTrimmerTests
    {
        #region 定数

        /// <summary>
        /// 真の配列の長さ
        /// </summary>
        private const int C_真の長さ = 2000;

        /// <summary>
        /// リードに無い配列の長さ
        /// </summary>
        private const int C_無い配列の長さ = 40;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_種 = 1717;

        /// <summary>
        /// 代表リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードを切り出す刻み (窓に載るリードは 18 本)
        /// </summary>
        private const int C_刻み = 5;

        /// <summary>
        /// 粗いリードの刻み (窓に載るリードは 4〜5 本)
        /// </summary>
        private const int C_粗い刻み = 20;

        /// <summary>
        /// 配列 ID S1
        /// </summary>
        private const string C_ID_S1 = "S1";

        /// <summary>
        /// 多い本数
        /// </summary>
        private const int C_多い = 20;

        /// <summary>
        /// 塩基でない文字
        /// </summary>
        private const string C_N = "N";

        #endregion

        #region テスト

        /// <summary>
        /// 削り方: 0 本の窓が 10 個続き、隣が 20 本なら、続きの最後の窓の終わりまで削る
        /// </summary>
        [Fact]
        public void 削り方_続きが10個で隣が多ければ削る()
        {
            var l_削り方 = UnsupportedEndTrimmer.Get_削り方(V_並べる((C_多い, 40), (0, 10), (C_多い, 50)));

            Assert.Equal((110, 1, 10, C_多い), l_削り方);
        }

        /// <summary>
        /// 削り方: 0 本の窓が 9 個なら削らない
        /// </summary>
        [Fact]
        public void 削り方_続きが9個なら削らない()
        {
            var l_削り方 = UnsupportedEndTrimmer.Get_削り方(V_並べる((C_多い, 40), (0, 9), (C_多い, 51)));

            Assert.Equal(0, l_削り方.A_削る長さ);
        }

        /// <summary>
        /// 削り方: 隣が両方 9 本なら削らず、片方が 10 本なら削る
        /// </summary>
        [Fact]
        public void 削り方_隣の片方が10本以上なら削る()
        {
            var l_少ない = UnsupportedEndTrimmer.Get_削り方(V_並べる((9, 40), (0, 10), (9, 50)));
            var l_片方 = UnsupportedEndTrimmer.Get_削り方(V_並べる((9, 39), (10, 1), (0, 10), (9, 50)));

            Assert.Equal(0, l_少ない.A_削る長さ);
            Assert.Equal(110, l_片方.A_削る長さ);
        }

        /// <summary>
        /// 削り方: 端に届く続きは、内側の隣だけで決める
        /// </summary>
        [Fact]
        public void 削り方_端に届く続きは内側の隣で決める()
        {
            var l_削り方 = UnsupportedEndTrimmer.Get_削り方(V_並べる((0, 12), (C_多い, 88)));

            Assert.Equal(72, l_削り方.A_削る長さ);
        }

        /// <summary>
        /// 削り方: 印の続きが 2 つあれば、端から遠いほうまで削る
        /// </summary>
        [Fact]
        public void 削り方_遠いほうの続きまで削る()
        {
            var l_削り方 = UnsupportedEndTrimmer.Get_削り方(V_並べる((C_多い, 10), (0, 10), (C_多い, 10), (0, 10), (C_多い, 60)));

            Assert.Equal((100, 2, 10, C_多い), l_削り方);
        }

        /// <summary>
        /// 削り方: N を含む窓は続きを切る
        /// </summary>
        [Fact]
        public void 削り方_Nの窓で続きが切れる()
        {
            List<int?> l_本数 = [.. V_並べる((C_多い, 40), (0, 5)), null, .. V_並べる((0, 5), (C_多い, 49))];

            var l_削り方 = UnsupportedEndTrimmer.Get_削り方(l_本数);

            Assert.Equal(0, l_削り方.A_削る長さ);
        }

        /// <summary>
        /// 左を削る: C = T[300:400] + J + T[400:2000] は、窓 40〜139 がリードに無く、左を 200 bp 削る
        /// </summary>
        [Fact]
        public void 左を削る()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..400], l_J, l_T[400..]);

            var (l_結果, l_統計) = V_削る([(C_ID_S1, l_C)], l_T, C_刻み);

            Assert.Equal(l_T[460..], Assert.Single(l_結果).A_配列);
            Assert.Equal(new 端を削った統計(2, 1, 200, 0, 0), l_統計);
        }

        /// <summary>
        /// 隣が少なければ削らない: 左を削ると同じ配列で、リードの刻みを 20 bp にする
        /// </summary>
        [Fact]
        public void 隣が少なければ削らない()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..400], l_J, l_T[400..]);

            var (l_結果, _) = V_削る([(C_ID_S1, l_C)], l_T, C_粗い刻み);

            Assert.Equal(l_C, Assert.Single(l_結果).A_配列);
        }

        /// <summary>
        /// 端から 500 bp より奥のリードに無い形は削らない
        /// </summary>
        [Fact]
        public void 端から500bpより奥は削らない()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..900], l_J, l_T[900..]);

            var (l_結果, _) = V_削る([(C_ID_S1, l_C)], l_T, C_刻み);

            Assert.Equal(l_C, Assert.Single(l_結果).A_配列);
        }

        /// <summary>
        /// 右を削る: C = T[0:1500] + J + T[1500:1600] は、窓 1440〜1539 がリードに無く、1440 から後ろを削る
        /// </summary>
        [Fact]
        public void 右を削る()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[..1500], l_J, l_T[1500..1600]);

            var (l_結果, l_統計) = V_削る([(C_ID_S1, l_C)], l_T, C_刻み);

            Assert.Equal(l_T[..1440], Assert.Single(l_結果).A_配列);
            Assert.Equal(new 端を削った統計(2, 1, 200, 0, 0), l_統計);
        }

        /// <summary>
        /// 両端を削った残りがリード長未満なら、配列ごと除く
        /// </summary>
        [Fact]
        public void 残りがリード長未満なら配列ごと除く()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..400], l_J, l_T[400..520]);

            var (l_結果, l_統計) = V_削る([(C_ID_S1, l_C)], l_T, C_刻み);

            Assert.Empty(l_結果);
            Assert.Equal(new 端を削った統計(2, 2, 260, 1, 0), l_統計);
        }

        /// <summary>
        /// 環状の配列は削らない
        /// </summary>
        [Fact]
        public void 環状の配列は削らない()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..400], l_J, l_T[400..]);

            var (l_結果, l_統計) = V_削る([($"{C_ID_S1}_{Consts.環状の目印}", l_C)], l_T, C_刻み);

            Assert.Equal(l_C, Assert.Single(l_結果).A_配列);
            Assert.Equal(0, l_統計.A_調べた端の数);
        }

        /// <summary>
        /// 削る所に N があれば、その端は削らない
        /// </summary>
        [Fact]
        public void 削る所にNがあれば削らない()
        {
            var (l_T, l_J) = V_生成();
            var l_C = V_挟む(l_T[300..310] + C_N + l_T[311..400], l_J, l_T[400..]);

            var (l_結果, l_統計) = V_削る([(C_ID_S1, l_C)], l_T, C_刻み);

            Assert.Equal(l_C, Assert.Single(l_結果).A_配列);
            Assert.Equal(new 端を削った統計(2, 0, 0, 0, 1), l_統計);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// (本数, 個数) の組を順に並べた窓の本数を作る
        /// </summary>
        /// <param name="p_組群">本数と個数の組</param>
        /// <returns>窓の本数</returns>
        private static List<int?> V_並べる(params (int A_本数, int A_個数)[] p_組群)
        {
            return [.. p_組群.SelectMany(static x => Enumerable.Repeat<int?>(x.A_本数, x.A_個数))];
        }

        /// <summary>
        /// 真の配列 T と、T に無い配列 J を作る
        /// </summary>
        /// <returns>T と J</returns>
        private static (string A_T, string A_J) V_生成()
        {
            return (V_生成_ゲノム(C_真の長さ, C_種), V_生成_ゲノム(C_無い配列の長さ, C_種 + 1));
        }

        /// <summary>
        /// 左の片と右の片の間に J を挟む。J の両端の塩基は、継ぎ目でリードの形と偶然そろわないよう、向かいの片の塩基と違う塩基にする
        /// </summary>
        /// <param name="p_左">左の片</param>
        /// <param name="p_J">挟む配列</param>
        /// <param name="p_右">右の片</param>
        /// <returns>挟んだ配列</returns>
        private static string V_挟む(string p_左, string p_J, string p_右)
        {
            return p_左 + V_違う塩基(p_右[0]) + p_J[1..^1] + V_違う塩基(p_左[^1]) + p_右;
        }

        /// <summary>
        /// 与えた塩基と違う塩基を返す
        /// </summary>
        /// <param name="p_塩基">塩基</param>
        /// <returns>違う塩基</returns>
        private static char V_違う塩基(char p_塩基)
        {
            return Consts.塩基文字[(Consts.塩基文字.IndexOf(p_塩基) + 1) % Consts.塩基文字.Length];
        }

        /// <summary>
        /// T のリードの索引を作り、配列群の端を削る
        /// </summary>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_T">リードを切り出す真の配列</param>
        /// <param name="p_刻み">リードを切り出す刻み</param>
        /// <returns>削った配列群と統計</returns>
        private static (List<(string A_ID, string A_配列)> A_結果, 端を削った統計 A_統計) V_削る(List<(string A_ID, string A_配列)> p_配列群, string p_T, int p_刻み)
        {
            var l_リード = V_リードの窓(p_T, p_刻み);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード);
            var l_結果 = UnsupportedEndTrimmer.Get_削った配列群(p_配列群, l_索引, C_リード長, out var l_統計);
            return (l_結果, l_統計);
        }

        /// <summary>
        /// 乱数の種を固定した配列 (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成_ゲノム(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列から C_リード長 のリードを刻みごとに切り出す (向きは 1 本おきに逆)
        /// </summary>
        /// <param name="p_配列">切り出す元の配列</param>
        /// <param name="p_刻み">切り出す刻み</param>
        /// <returns>リードの一覧</returns>
        private static List<string> V_リードの窓(string p_配列, int p_刻み)
        {
            return [.. Enumerable.Range(0, ((p_配列.Length - C_リード長) / p_刻み) + 1).Select(i => i % 2 == 0 ? p_配列.Substring(i * p_刻み, C_リード長) : Util.V_逆相補(p_配列.Substring(i * p_刻み, C_リード長)))];
        }

        #endregion
    }
}
