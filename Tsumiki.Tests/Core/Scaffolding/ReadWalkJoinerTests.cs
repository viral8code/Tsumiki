using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 配列の端どうしを、リードの 31-mer を 1 塩基ずつ辿った道で繋ぐ処理 (ReadWalkJoiner) の検証<br/>
    /// 乱数の G (4,000 bp) を A = G[..1800) と B = G[1950..) に分け、深いリード (150 bp、5 bp おきに 2 本ずつ) を G[..1800) と G[1950..) に、<br/>
    /// 穴のリードを R1 = G[1730..1880) と R2 = G[1840..1990) の 1 本ずつ置く。穴の 31-mer は 1 本 (R1 だけ・R2 だけ) か 2 本 (両方) になる
    /// </summary>
    public class ReadWalkJoinerTests
    {
        #region 定数

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 4000;

        /// <summary>
        /// ゲノムの乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 2626;

        /// <summary>
        /// A の終わり (G の位置)
        /// </summary>
        private const int C_Aの終わり = 1800;

        /// <summary>
        /// B の始まり (G の位置)
        /// </summary>
        private const int C_Bの始まり = 1950;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 深いリードをずらす幅
        /// </summary>
        private const int C_リードのずれ = 5;

        /// <summary>
        /// 穴のリード R1 の始まり
        /// </summary>
        private const int C_R1の始まり = 1730;

        /// <summary>
        /// 穴のリード R2 の始まり
        /// </summary>
        private const int C_R2の始まり = 1840;

        /// <summary>
        /// R1 だけが覆う所で、読み誤りを入れる G の位置
        /// </summary>
        private const int C_誤りの位置 = 1810;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 穴を辿って A と B を 1 本にし、1 本のリードにしか無い塩基 (G[1800..1840) と G[1880..1950)) を N にする。ほかの塩基は G のまま
        /// </summary>
        [Fact]
        public void 繋いだ配列群_1本のリードの穴を辿って繋ぎ1本のリードの塩基はNにする()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_索引 = Get_索引(Get_リード群(l_G));

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), l_索引, 1, out var l_統計);

            Assert.Single(l_結果);
            Assert.Equal(Get_期待する配列(l_G), l_結果[0].A_配列);
            Assert.Equal((1, 110), (l_統計.A_繋いだ組数, l_統計.A_Nにした塩基数));
        }

        /// <summary>
        /// 1 本のリードにしか無い所の読み誤り (R1 の G[1810]) は、その塩基が N になるので、繋いだ配列は誤りが無いときと同じ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_1本のリードの読み誤りはNになる()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_リード群 = Get_リード群(l_G);
            var l_R1 = l_リード群.FindIndex(x => x == l_G.Substring(C_R1の始まり, C_リード長));
            l_リード群[l_R1] = Get_置き換えた配列(l_リード群[l_R1], C_誤りの位置 - C_R1の始まり);

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), Get_索引(l_リード群), 1, out _);

            Assert.Single(l_結果);
            Assert.Equal(Get_期待する配列(l_G), l_結果[0].A_配列);
        }

        /// <summary>
        /// 穴の中の 40 bp (G[1860..1900)) を含む 3 本目の配列 C があると、辿った k-mer が配列群に出るので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_穴の中の配列がほかの配列にあれば繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_C = V_生成_ゲノム(600, 7) + l_G[1860..1900] + V_生成_ゲノム(600, 8);
            List<(string A_ID, string A_配列)> l_配列群 = [.. Get_配列群(l_G), ("C", l_C)];

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(l_配列群, Get_索引(Get_リード群(l_G)), 1, out var l_統計);

            Assert.Equal(3, l_結果.Count);
            Assert.Equal(0, l_統計.A_繋いだ組数);
            Assert.True(l_統計.A_ある配列に入った数 >= 2);
        }

        /// <summary>
        /// 穴の中の 60 bp (G[1820..1880)) だけの短い配列 S があっても A と B を繋ぎ、k-mer がすべて道に入った S は外す
        /// </summary>
        [Fact]
        public void 繋いだ配列群_穴の中の短い配列は塞がず道に入れば外す()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            List<(string A_ID, string A_配列)> l_配列群 = [.. Get_配列群(l_G), ("S", l_G[1820..1880])];

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(l_配列群, Get_索引(Get_リード群(l_G)), 1, out var l_統計);

            Assert.Single(l_結果);
            Assert.Equal(Get_期待する配列(l_G), l_結果[0].A_配列);
            Assert.Equal((1, 1), (l_統計.A_繋いだ組数, l_統計.A_外した短い配列数));
        }

        /// <summary>
        /// 穴の中の 40 bp (G[1860..1900)) に乱数の 100 bp を足した短い配列は、A と B を繋いでも道に入りきらないので残す
        /// </summary>
        [Fact]
        public void 繋いだ配列群_道に入りきらない短い配列は残す()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_S = l_G[1860..1900] + V_生成_ゲノム(100, 9);
            List<(string A_ID, string A_配列)> l_配列群 = [.. Get_配列群(l_G), ("S", l_S)];

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(l_配列群, Get_索引(Get_リード群(l_G)), 1, out var l_統計);

            Assert.Equal(2, l_結果.Count);
            Assert.Equal(Get_期待する配列(l_G), l_結果[0].A_配列);
            Assert.Equal(("S", l_S), l_結果[1]);
            Assert.Equal((1, 0), (l_統計.A_繋いだ組数, l_統計.A_外した短い配列数));
        }

        /// <summary>
        /// R1 と、G[1810] だけ違う R1' が 1 本ずつあると、穴を通る道が 2 本になるので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_1本ずつの2つの形があれば繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_リード群 = Get_リード群(l_G);
            l_リード群.Add(Get_置き換えた配列(l_G.Substring(C_R1の始まり, C_リード長), C_誤りの位置 - C_R1の始まり));

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), Get_索引(l_リード群), 1, out var l_統計);

            Assert.Equal(2, l_結果.Count);
            Assert.True(l_統計.A_道が2本以上の数 >= 2);
        }

        /// <summary>
        /// R1 が無く、G[1770..1840) から始まる 31-mer がリードに無いと、道が無いので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_リードが0本の所があれば繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_リード群 = Get_リード群(l_G);
            _ = l_リード群.Remove(l_G.Substring(C_R1の始まり, C_リード長));

            var l_結果 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), Get_索引(l_リード群), 1, out var l_統計);

            Assert.Equal(2, l_結果.Count);
            Assert.True(l_統計.A_道が無い数 >= 2);
        }

        /// <summary>
        /// スレッド数 1 と 4 で、繋いだ配列群と統計が同じ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_スレッド数によらない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_索引 = Get_索引(Get_リード群(l_G));

            var l_1本 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), l_索引, 1, out var l_統計1);
            var l_4本 = ReadWalkJoiner.Get_繋いだ配列群(Get_配列群(l_G), l_索引, 4, out var l_統計4);

            Assert.Equal(l_1本, l_4本);
            Assert.Equal(l_統計1, l_統計4);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の種を固定したゲノム (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>ゲノム</returns>
        private static string V_生成_ゲノム(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// A と B の配列群
        /// </summary>
        /// <param name="p_G">G</param>
        /// <returns>配列の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_配列群(string p_G)
        {
            return [("A", p_G[..C_Aの終わり]), ("B", p_G[C_Bの始まり..])];
        }

        /// <summary>
        /// 深いリード (G[..1800) と G[1950..) の 150 bp の窓を 5 bp おきに 2 本ずつ。半分は逆相補) と、穴のリード R1・R2 を作る
        /// </summary>
        /// <param name="p_G">G</param>
        /// <returns>リードの一覧</returns>
        private static List<string> Get_リード群(string p_G)
        {
            List<string> l_リード群 = [];
            foreach (var (l_始め, l_終わり) in new[] { (0, C_Aの終わり), (C_Bの始まり, p_G.Length) })
            {
                for (var l_位置 = l_始め; l_位置 + C_リード長 <= l_終わり; l_位置 += C_リードのずれ)
                {
                    var l_リード = p_G.Substring(l_位置, C_リード長);
                    l_リード群.Add(l_リード);
                    l_リード群.Add(Util.V_逆相補(l_リード));
                }
            }

            l_リード群.Add(p_G.Substring(C_R1の始まり, C_リード長));
            l_リード群.Add(Util.V_逆相補(p_G.Substring(C_R2の始まり, C_リード長)));
            return l_リード群;
        }

        /// <summary>
        /// 窓 17 のリードの索引を作る
        /// </summary>
        /// <param name="p_リード群">リードの一覧</param>
        /// <returns>索引</returns>
        private static ReadMinimizerIndex Get_索引(List<string> p_リード群)
        {
            return ReadMinimizerIndex.V_構築(() => p_リード群, ReadMinimizerIndex.C_短い問い合わせ用の窓の種数);
        }

        /// <summary>
        /// G のうち、1 本のリードにしか無い塩基 (G[1800..1840) と G[1880..1950)) を N にした配列
        /// </summary>
        /// <param name="p_G">G</param>
        /// <returns>期待する繋いだ配列</returns>
        private static string Get_期待する配列(string p_G)
        {
            var l_塩基 = p_G.ToCharArray();
            Array.Fill(l_塩基, Consts.塩基コード.N, C_Aの終わり, C_R2の始まり - C_Aの終わり);
            Array.Fill(l_塩基, Consts.塩基コード.N, C_R1の始まり + C_リード長, C_Bの始まり - (C_R1の始まり + C_リード長));
            return new string(l_塩基);
        }

        /// <summary>
        /// 配列の 1 塩基をほかの塩基に置き換える
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">置き換える位置</param>
        /// <returns>置き換えた配列</returns>
        private static string Get_置き換えた配列(string p_配列, int p_位置)
        {
            var l_塩基 = p_配列.ToCharArray();
            l_塩基[p_位置] = l_塩基[p_位置] == Consts.塩基コード.A ? Consts.塩基コード.C : Consts.塩基コード.A;
            return new string(l_塩基);
        }

        #endregion
    }
}
