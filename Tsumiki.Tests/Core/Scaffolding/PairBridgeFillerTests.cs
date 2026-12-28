using Tsumiki.Commons;
using Tsumiki.Cores.Pipeline;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 全リードのペアで端どうしを結び、局所組み立てで間を埋めて配列を繋ぐ処理 (PairBridgeFiller) の検証
    /// </summary>
    public class PairBridgeFillerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki pairbridge tests
        /// </summary>
        private const string C_項目_tsumiki_pairbridge_tests = "tsumiki_pairbridge_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 6000;

        /// <summary>
        /// ゲノムの乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 12345;

        /// <summary>
        /// 配列 A の長さ (A = G[0..2800])
        /// </summary>
        private const int C_A長 = 2800;

        /// <summary>
        /// 配列 B の開始 (B = G[2850..6000])
        /// </summary>
        private const int C_B開始 = 2850;

        /// <summary>
        /// 断片の長さ (挿入長)
        /// </summary>
        private const int C_挿入長 = 300;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// 断片の開始の間隔 (密)
        /// </summary>
        private const int C_間隔_密 = 7;

        /// <summary>
        /// 断片の開始の間隔 (疎)
        /// </summary>
        private const int C_間隔_疎 = 200;

        /// <summary>
        /// 間 30 bp の場面での配列 B の開始 (B = G[2830..6000])
        /// </summary>
        private const int C_B開始_間30bp = 2830;

        /// <summary>
        /// 間 30 bp の場面で、A と B を跨ぐ断片の長さ (間の見込みが負になる長さ)
        /// </summary>
        private const int C_跨ぐ断片長_間30bp = 370;

        /// <summary>
        /// 反復の端の場面で、B の先頭に複製する A の末尾の長さ
        /// </summary>
        private const int C_反復の長さ = 300;

        /// <summary>
        /// 反復の端の場面で、A と B を跨ぐ断片の長さ (B の先頭の複製のぶん、読みが B の一意な部分まで届く長さ)
        /// </summary>
        private const int C_跨ぐ断片長_反復 = 450;

        /// <summary>
        /// 重なりで畳む場面で、A の末尾と B の先頭が一致する長さ (本当の重なり)
        /// </summary>
        private const int C_重なりの長さ = 100;

        /// <summary>
        /// リードで確かめる場面で、A の末尾と B の先頭が一致する長さ (繋いだ配列 112 bp がリード長の半分以下になる長さ)
        /// </summary>
        private const int C_確かめる重なりの長さ = 80;

        /// <summary>
        /// リードで確かめる場面で渡す代表リード長
        /// </summary>
        private const int C_確かめるリード長 = 300;

        /// <summary>
        /// 多コピーの場面で足す、単一コピーの配列の本数 (基準の密度を作るのに要る頂点数を超える数)
        /// </summary>
        private const int C_多コピーの配列数 = 10;

        /// <summary>
        /// 多コピーの場面で足す、単一コピーの配列の長さ
        /// </summary>
        private const int C_多コピーの配列の長さ = 1000;

        /// <summary>
        /// 多コピーの場面で足す配列の乱数の種の始まり
        /// </summary>
        private const int C_多コピーの種 = 20000;

        /// <summary>
        /// 多コピーの場面で 2.5 倍にする B の先頭の範囲 (端の窓 C_窓長 と同じ 1000 bp)
        /// </summary>
        private const int C_B先頭の窓 = 1000;

        /// <summary>
        /// 埋め方を重なりと比べる場面の、縦の反復の単位の長さ (局所組み立ての k-mer より長い)
        /// </summary>
        private const int C_縦の反復の単位長 = 69;

        /// <summary>
        /// 埋め方を重なりと比べる場面の、A の末尾と B の先頭の本当の重なり
        /// </summary>
        private const int C_本当の重なり = 6;

        /// <summary>
        /// 縦の反復の片を挟む場面の、反復の単位の長さ
        /// </summary>
        private const int C_挟む単位長 = 350;

        /// <summary>
        /// 縦の反復の片を挟む場面の、ゲノムの中の反復の写しの数
        /// </summary>
        private const int C_挟む写しの数 = 5;

        /// <summary>
        /// 縦の反復の片を挟む場面の、片の長さ (単位 1.5 回分)
        /// </summary>
        private const int C_挟む片の長さ = 525;

        /// <summary>
        /// 縦の反復の片を挟む場面の、配列 B の長さ
        /// </summary>
        private const int C_挟むB長 = 3000;

        /// <summary>
        /// 縦の反復の片を挟む場面の乱数の種の始まり
        /// </summary>
        private const int C_挟む種 = 31000;

        /// <summary>
        /// 周期の無い片の場面で、片の中だけの断片を足す回数 (片の窓を基準の 2 倍より濃くする)
        /// </summary>
        private const int C_片の断片を足す回数 = 3;

        /// <summary>
        /// 反復を越える場面の、反復 R の長さ (橋渡しの対象の最短長 500 以上)
        /// </summary>
        private const int C_越える反復長 = 600;

        /// <summary>
        /// 反復を越える場面の、R の中だけの断片を足す回数 (R の窓を基準の 3 倍より濃くする)
        /// </summary>
        private const int C_越える反復を足す回数 = 12;

        /// <summary>
        /// 反復を越える場面の、R を跨いで A と B を結ぶ長い断片の長さ
        /// </summary>
        private const int C_越える断片長 = 900;

        /// <summary>
        /// 反復を越える場面の、長い断片の始まりの A の末尾からの距離
        /// </summary>
        private const int C_越える断片の始まり = 150;

        /// <summary>
        /// 反復を越える場面の、長い断片の始まりの間隔
        /// </summary>
        private const int C_越える断片の間隔 = 10;

        /// <summary>
        /// 反復を越える場面の乱数の種の始まり
        /// </summary>
        private const int C_越える種 = 32000;

        /// <summary>
        /// 反復を越える辺の判定の単体で使う、反復の長さ
        /// </summary>
        private const int C_判定の反復長 = 713;

        /// <summary>
        /// 反復を越える辺の判定の単体で使う、単一コピーの配列の長さ
        /// </summary>
        private const int C_判定の配列長 = 3000;

        /// <summary>
        /// 反復を越える辺の判定の単体で使う、反復への票数
        /// </summary>
        private const int C_判定の反復への票 = 50;

        /// <summary>
        /// 入り組んだ反復の場面の、縦の反復の単位の長さ
        /// </summary>
        private const int C_入り組む単位長 = 400;

        /// <summary>
        /// 入り組んだ反復の場面の、縦の反復の写しの数
        /// </summary>
        private const int C_入り組む写しの数 = 4;

        /// <summary>
        /// 写しごとに置き換える塩基の百分率
        /// </summary>
        private const int C_写しの変異の百分率 = 5;

        /// <summary>
        /// 百分率の分母
        /// </summary>
        private const int C_百分率の分母 = 100;

        /// <summary>
        /// 入り組んだ反復の場面で、u が持つ縦の反復の長さ
        /// </summary>
        private const int C_入り組むu側の反復長 = 650;

        /// <summary>
        /// 入り組んだ反復の場面で、u と x の間の、どの配列にも無い縦の反復の長さ
        /// </summary>
        private const int C_入り組む抜けの長さ = 300;

        /// <summary>
        /// 入り組んだ反復の場面で、抜けを跨ぐ断片の長さ
        /// </summary>
        private const int C_入り組む断片長 = 700;

        /// <summary>
        /// 入り組んだ反復の場面で、抜けを跨ぐ断片の開始の間隔
        /// </summary>
        private const int C_入り組む断片の間隔 = 15;

        /// <summary>
        /// 入り組んだ反復の場面の乱数の種の始まり
        /// </summary>
        private const int C_入り組む種 = 33000;

        /// <summary>
        /// 共有の判定の単体で使う、1 つの重なりの長さ
        /// </summary>
        private const int C_判定の重なり長 = 300;

        /// <summary>
        /// 片端だけ濃い長い配列の判定の単体で使う、基準の密度
        /// </summary>
        private const double C_判定の基準密度 = 0.1;

        /// <summary>
        /// 片端だけ濃い長い配列の判定の単体で使う、端の窓の長さ (PairBridgeFiller の窓と同じ)
        /// </summary>
        private const int C_判定の窓長 = 1000;

        #endregion

        #region フィールド

        /// <summary>
        /// テストごとの作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを作り、実行時引数を既定に戻す
        /// </summary>
        public PairBridgeFillerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_pairbridge_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 21,
                A_スレッド数 = 1
            };
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 作業ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }
        }

        /// <summary>
        /// 基本: A と B の間 50 bp を、挿入長 300 のペアで埋めて 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void 基本_間50bpをペアと局所組み立てで埋めて1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_ペア("base", l_G, V_断片の開始群(0, 5700, C_間隔_密));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Single(l_結果);
            Assert.Equal(l_G, l_結果[0].A_配列);
            Assert.Equal(C_挿入長, l_統計.A_挿入長);
        }

        /// <summary>
        /// 向き: B を逆相補にして渡しても 1 本になり、G か G の逆相補と一致する
        /// </summary>
        [Fact]
        public void 向き_Bを逆相補で渡しても1本になりGかその逆相補と一致する()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = Util.V_逆相補_曖昧塩基あり(l_G[C_B開始..]);
            var l_ライブラリ = V_書き出し_ペア("rc", l_G, V_断片の開始群(0, 5700, C_間隔_密));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out _);

            Assert.Single(l_結果);
            var l_配列 = l_結果[0].A_配列;
            Assert.True(l_配列 == l_G || l_配列 == Util.V_逆相補_曖昧塩基あり(l_G));
        }

        /// <summary>
        /// 当て方の位置: A の順向き 2700..2800 は (頂点 0, 位置 2700)、d は 100
        /// </summary>
        [Fact]
        public void 当て方の位置_順向きの末尾リードは頂点0の位置2700に当たる()
        {
            var (l_頂点, l_表) = V_A単独の索引();
            var l_A = V_A();

            var l_当たり = PairBridgeFiller.Get_当たり(l_A.Substring(2700, C_リード長), l_表, l_頂点);

            V_当たりを確かめる(l_当たり, 0, 2700, l_頂点, 100);
        }

        /// <summary>
        /// 当て方の位置: A の 2700..2800 の逆相補は (頂点 1, 位置 0)、d は 2800
        /// </summary>
        [Fact]
        public void 当て方の位置_末尾の逆相補リードは頂点1の位置0に当たる()
        {
            var (l_頂点, l_表) = V_A単独の索引();
            var l_A = V_A();

            var l_当たり = PairBridgeFiller.Get_当たり(Util.V_逆相補_曖昧塩基あり(l_A.Substring(2700, C_リード長)), l_表, l_頂点);

            V_当たりを確かめる(l_当たり, 1, 0, l_頂点, 2800);
        }

        /// <summary>
        /// 当て方の位置: A の 0..100 の逆相補は (頂点 1, 位置 2700)、頂点 1 の右端まで d は 100
        /// </summary>
        [Fact]
        public void 当て方の位置_先頭の逆相補リードは頂点1の位置2700に当たる()
        {
            var (l_頂点, l_表) = V_A単独の索引();
            var l_A = V_A();

            var l_当たり = PairBridgeFiller.Get_当たり(Util.V_逆相補_曖昧塩基あり(l_A.Substring(0, C_リード長)), l_表, l_頂点);

            V_当たりを確かめる(l_当たり, 1, 2700, l_頂点, 100);
        }

        /// <summary>
        /// 2 か所にある反復の右端を、反復の中に当たったペアだけで繋がない。反復の手前に当たったペアがあれば繋ぐ
        /// </summary>
        /// <param name="p_反復長">反復の長さ (断片は 400)</param>
        /// <param name="p_Is別の写し">反復の手前が、相手と続かないほうの写しか</param>
        /// <param name="p_Is索引あり">リードの索引があり、写しを見分けるかを調べるか</param>
        /// <param name="p_配列数">結果の配列の数</param>
        [Theory]
        [InlineData(800, true, true, 2)]
        [InlineData(800, true, false, 1)]
        [InlineData(800, false, true, 2)]
        [InlineData(150, false, true, 1)]
        public void 断片より長い反復の端は写しを見分ける票が無ければ繋がない(int p_反復長, bool p_Is別の写し, bool p_Is索引あり, int p_配列数)
        {
            var l_反復 = V_生成_ゲノム(p_反復長, 41000);
            var l_手前群 = new[] { V_生成_ゲノム(2000, 41001), V_生成_ゲノム(2000, 41002) };
            var l_X1 = V_生成_ゲノム(2000, 41003);
            var l_G = l_手前群[0] + l_反復 + l_X1 + V_生成_ゲノム(2000, 41004) + l_手前群[1] + l_反復 + V_生成_ゲノム(2000, 41005);
            var l_断片群 = V_断片群(Enumerable.Range(0, (l_G.Length - 400) / 10).Select(i => 10 * i), 400);
            var l_リード = l_断片群.SelectMany(x => new[] { l_G.Substring(x.A_開始, C_リード長), l_G.Substring(x.A_開始 + x.A_断片長 - C_リード長, C_リード長) }).ToList();
            List<(string A_ID, string A_配列)> l_配列群 = [("U", l_手前群[p_Is別の写し ? 1 : 0] + l_反復), ("X", l_X1)];
            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, this.V_書き出し_断片("long_repeat", l_G, l_断片群), out _, p_Is索引あり ? () => ReadMinimizerIndex.V_構築(() => l_リード) : null, C_リード長);
            Assert.Equal(p_配列数, l_結果.Count);
        }

        /// <summary>
        /// 反復の端は繋がない: A の末尾 1,000 bp を含む別の配列 C があると、A の右端の種が捨てられ、繋がらない
        /// </summary>
        [Fact]
        public void 反復の端は繋がない_末尾1000bpが別配列にもあれば繋がらない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_C = V_生成_ゲノム(500, 7001) + l_A[(C_A長 - 1000)..] + V_生成_ゲノム(500, 7002);
            var l_ライブラリ = V_書き出し_ペア("repeat", l_G, V_断片の開始群(0, 5700, C_間隔_密));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B), ("c", l_C)], l_ライブラリ, out var l_統計);

            Assert.Equal(3, l_結果.Count);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
        }

        /// <summary>
        /// 票が足りない: ペアの間隔が 200 bp なら A と B を結ぶペアが無く、元の 2 本のまま
        /// </summary>
        [Fact]
        public void 票が足りないと繋がらない_間隔200bpでは元の2本のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_ペア("sparse", l_G, V_断片の開始群(0, 5700, C_間隔_疎));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out _);

            Assert.Equal(2, l_結果.Count);
            Assert.Equal(l_A, l_結果[0].A_配列);
            Assert.Equal(l_B, l_結果[1].A_配列);
        }

        /// <summary>
        /// 埋まらないときは繋がない: 間の配列を含むリードを除くと、票はあっても埋まらず、票が 10 組未満なので元の 2 本のまま
        /// </summary>
        [Fact]
        public void 埋まらないときは繋がない_間の配列を含むリードが無ければ元の2本のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_ペア("gap", l_G, V_間を読まない開始群());

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡し: 上と同じ埋まらない場面で、票は 10 組未満だが両端に競う相手の票が無いので、N 列で 1 本に繋ぐ (見込み 50 bp + 削った 60 bp = 110 個)
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_埋まらず競う相手が無ければN列で繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_ペア("gap_late", l_G, V_間を読まない開始群());

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(l_A[..^30] + new string('N', 110) + l_B[30..], Assert.Single(l_結果).A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(1, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しでも畳めれば畳む: A の末尾 100 bp と B の先頭 100 bp が同じで、A と B を跨ぐ断片は 6 組だけ。
        /// 競う相手の票が無い票の少ない辺で、埋まらないが重なりがあるので、N を入れずに重なりで畳んで G の 1 本にする
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_端が重なれば畳んで繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[(C_A長 - C_重なりの長さ)..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2520, 2670, 30), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("overlap_late", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(l_G, Assert.Single(l_結果).A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(1, l_統計.A_重なりで畳んだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 印で繋ぐ: 間を跨ぐリードが無く埋まらなくても、A と B を結ぶペアが 10 組以上あれば、N 列で 1 本に繋ぐ。
        /// 両側の片の端 30 bp を削り、N 列は見込み 50 bp + 削った 60 bp = 110 個
        /// </summary>
        [Fact]
        public void 印で繋ぐ_埋まらなくても票が10組以上あればN列で1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2650, 2698, 3), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("mark", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Single(l_結果);
            Assert.Equal(l_A[..^30] + new string('N', 110) + l_B[30..], l_結果[0].A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(1, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しは、票が 10 組以上の辺を扱わない: 上と同じ場面でも候補の辺にならず、元の 2 本のまま
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_票が10組以上の辺は扱わない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2650, 2698, 3), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("mark_late", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
        }

        /// <summary>
        /// 印で繋がない: 埋まらず、A と B を結ぶペアが 10 組未満 (6 組) なら、両端に競う相手の票が無くても元の 2 本のまま
        /// </summary>
        [Fact]
        public void 印で繋がない_埋まらず票が10組未満なら元の2本のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_少ない跨ぐ開始群(), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("fewmark_first", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しで印で繋ぐ: 埋まらず、A と B を結ぶペアが 10 組未満 (6 組) でも、両端に競う相手の票が無ければ、N 列で 1 本に繋ぐ。
        /// 両側の片の端 30 bp を削り、N 列は見込み 50 bp + 削った 60 bp = 110 個
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_票が10組未満でも競う相手が無ければN列で1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_少ない跨ぐ開始群(), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("fewmark", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(l_A[..^30] + new string('N', 110) + l_B[30..], Assert.Single(l_結果).A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(1, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(1, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しでも、次点があれば扱わない: A と B を結ぶペアが 6 組の場面に、A の末尾と別の配列 C の先頭を結ぶペアを 2 組足す。
        /// A の端の次点の票が 2 (6 は 2 の 3 倍なので候補の辺にはなる) で、許す次点の票 (1) を超えるので、扱わずに A・B・C の 3 本のまま
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_次点が2組あれば元のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_C = V_生成_ゲノム(C_挟むB長, C_ゲノムの種 + 1);
            var l_AC = l_A + l_C;
            var l_ライブラリ = V_書き出し_断片("fewmark_ab", l_G, V_場面の断片群(C_B開始, V_少ない跨ぐ開始群(), C_挿入長));
            l_ライブラリ.AddRange(V_書き出し_断片("fewmark_c", l_C, V_断片群(V_断片の開始群(0, l_C.Length - C_挿入長, C_間隔_密), C_挿入長)));
            l_ライブラリ.AddRange(V_書き出し_断片("fewmark_ac", l_AC, V_断片群([2650, 2662], C_挿入長)));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B), ("c", l_C)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal([l_A, l_B, l_C], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しは 2 組の票でも扱う: A と B を跨ぐ断片が 2 組だけで、両端に競う相手の票が無い。
        /// 埋まらず、N 列 (見込み 50 bp + 削った 60 bp = 110 個) で 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_跨ぐ断片が2組でも競う相手が無ければN列で1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_断片("two_late", l_G, V_場面の断片群(C_B開始, [2650, 2668], C_挿入長));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(l_A[..^30] + new string('N', 110) + l_B[30..], Assert.Single(l_結果).A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(1, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しでも、跨ぐ断片が 1 組だけなら候補の辺にならず、元の 2 本のまま
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_跨ぐ断片が1組なら元の2本のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_断片("one_late", l_G, V_場面の断片群(C_B開始, [2650], C_挿入長));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 1 回目の橋渡しは、跨ぐ断片が 2 組だけなら候補の辺にしない (相手を決める票数の下限は 5 のまま)
        /// </summary>
        [Fact]
        public void 一回目の橋渡しは跨ぐ断片が2組なら候補の辺にしない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_断片("two_first", l_G, V_場面の断片群(C_B開始, [2650, 2668], C_挿入長));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_候補の辺の数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しで、A と B を結ぶ 2 組に、A の末尾と別の配列 C の先頭を結ぶ 1 組を足す。
        /// 首位の 2 票が次点の 1 票の 3 倍に届かないので候補の辺にならず、A・B・C の 3 本のまま
        /// </summary>
        [Fact]
        public void 票の少ない辺だけ_2組の辺に次点が1組あれば元のまま()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_C = V_生成_ゲノム(C_挟むB長, C_ゲノムの種 + 1);
            var l_AC = l_A + l_C;
            var l_ライブラリ = V_書き出し_断片("two_ab", l_G, V_場面の断片群(C_B開始, [2650, 2668], C_挿入長));
            l_ライブラリ.AddRange(V_書き出し_断片("two_c", l_C, V_断片群(V_断片の開始群(0, l_C.Length - C_挿入長, C_間隔_密), C_挿入長)));
            l_ライブラリ.AddRange(V_書き出し_断片("two_ac", l_AC, V_断片群([2659], C_挿入長)));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B), ("c", l_C)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal([l_A, l_B, l_C], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_候補の辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 票の少ない辺だけの橋渡しで、A の p_N列の始まり から N 100 個の列を入れる (N の列の先の片は A の末尾まで)。p_Is印 なら N の列の代わりに未確認の繋ぎ目の印を 1 文字置く。
        /// 跨ぐ断片が 2 組なら、片が 200 bp (印なら 299 bp) で 500 bp 未満のときは候補の辺にせず、600 bp なら N 列で 1 本に繋ぐ。跨ぐ断片が 6 組なら、片が短くても今どおり繋ぐ
        /// </summary>
        /// <param name="p_N列の始まり">A の中の N の列の始まり</param>
        /// <param name="p_Is6組">真なら跨ぐ断片を 6 組、偽なら 2 組にする</param>
        /// <param name="p_Is繋ぐ">1 本に繋ぐと期待するか</param>
        /// <param name="p_Is印">真なら N の列の代わりに未確認の繋ぎ目の印を置く</param>
        [Theory]
        [InlineData(2500, false, false, false)]
        [InlineData(2100, false, true, false)]
        [InlineData(2500, true, true, false)]
        [InlineData(2500, false, false, true)]
        public void 票の少ない辺だけ_N列の先の片が短ければ票が5組未満の辺は繋がない(int p_N列の始まり, bool p_Is6組, bool p_Is繋ぐ, bool p_Is印)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = p_Is印 ? l_G[..p_N列の始まり] + Consts.未確認の繋ぎ目 + l_G[(p_N列の始まり + 1)..C_A長] : l_G[..p_N列の始まり] + new string('N', 100) + l_G[(p_N列の始まり + 100)..C_A長];
            var l_B = l_G[C_B開始..];
            var l_ライブラリ = V_書き出し_断片($"npiece_{p_N列の始まり}_{p_Is6組}_{p_Is印}", l_G, V_場面の断片群(C_B開始, p_Is6組 ? V_少ない跨ぐ開始群() : [2650, 2668], C_挿入長));
            string[] l_期待 = p_Is繋ぐ ? [l_A[..^30] + new string('N', 110) + l_B[30..]] : [l_A, l_B];

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(l_期待, l_結果.Select(x => x.A_配列));
            Assert.Equal(p_Is繋ぐ ? 1 : 0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 繋ぐ端の片が短いかの判定: u の末尾か x の先頭の 500 bp に N か未確認の繋ぎ目の印 (n) があるときだけ真
        /// </summary>
        /// <param name="p_u">u の配列の形 (u、ギャップの文字、端の片の長さ)</param>
        /// <param name="p_x">x の配列の形 (x、ギャップの文字、端の片の長さ)</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData("u500", "x500", false)]
        [InlineData("uN499", "x500", true)]
        [InlineData("uN500", "x500", false)]
        [InlineData("u500", "xN499", true)]
        [InlineData("un499", "x500", true)]
        [InlineData("u500", "xn499", true)]
        [InlineData("un500", "xn500", false)]
        public void 繋ぐ端の片が短いかの判定_端の500bpにNか印があるときだけ真(string p_u, string p_x, bool p_期待)
        {
            static string V_作る(string p_形)
            {
                var l_長さ = int.Parse(p_形.TrimStart('u', 'x', 'N', Consts.未確認の繋ぎ目));
                var l_片 = new string('A', l_長さ);
                var l_ギャップ = p_形[1] is 'N' or Consts.未確認の繋ぎ目 ? p_形[1].ToString() : string.Empty;
                return p_形[0] == 'u' ? new string('C', 100) + l_ギャップ + l_片 : l_片 + l_ギャップ + new string('C', 100);
            }

            Assert.Equal(p_期待, PairBridgeFiller.Is繋ぐ端の片が短い(V_作る(p_u), V_作る(p_x)));
        }

        /// <summary>
        /// 票の少ない辺として印で繋ぐかの判定: 票が 10 未満で次点が 1 以下のときだけ真。票が 10 以上なら今の道で繋ぐので偽
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">両端の次点の票の大きいほう</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(9, 1, true)]
        [InlineData(9, 2, false)]
        [InlineData(10, 0, false)]
        [InlineData(5, 0, true)]
        public void 票の少ない辺を印で繋ぐかの判定_票が10未満で次点が1以下のときだけ真(int p_票数, int p_次点の票, bool p_期待)
        {
            Assert.Equal(p_期待, PairBridgeFiller.Is票の少ない辺を印で繋ぐ(p_票数, p_次点の票));
        }

        /// <summary>
        /// 間の見込みが負: 間 30 bp で、跨ぐ断片の長さ 370 により間の見込みは −40 (旧下限 −30 より小さい)。
        /// 候補になり、票が 10 組以上なので、埋まれば埋めて、埋まらなければ印で 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void 間の見込みが負でも候補になり票が10組以上なら1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始_間30bp..];
            var l_跨ぐ開始群 = V_断片の開始群(2612, 2650, 2);
            var l_断片群 = V_場面の断片群(C_B開始_間30bp, l_跨ぐ開始群, C_跨ぐ断片長_間30bp);
            var l_ライブラリ = V_書き出し_断片("neg", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(C_挿入長, l_統計.A_挿入長);
            Assert.Equal(1, l_統計.A_埋めて繋いだ辺の数 + l_統計.A_印で繋いだ辺の数);
            Assert.Single(l_結果);
            if (l_統計.A_印で繋いだ辺の数 == 1)
            {
                Assert.Equal(l_A[..^30] + new string('N', 70) + l_B[30..], l_結果[0].A_配列);
            }
        }

        /// <summary>
        /// 反復の端は繋がない (共有の 25-mer): B の先頭に A の末尾 300 bp と同じ配列を置く。票があっても反復の端として除き、繋がない。
        /// 票は 10 組未満で競う相手も無いが、ペアの間の見込みが 100 bp を超える重なりで、隣り合うならライブラリに無い長さの断片が要るので、票の少ない辺だけの橋渡しでも繋がない
        /// </summary>
        /// <param name="p_Is票の少ない辺だけ">票の少ない辺だけの橋渡しか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 反復の端は繋がない_先頭に末尾の複製があれば除いて繋がない(bool p_Is票の少ない辺だけ)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_A[(C_A長 - C_反復の長さ)..] + l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2440, 2470, 5), C_跨ぐ断片長_反復);
            var l_ライブラリ = V_書き出し_断片("dupend_" + p_Is票の少ない辺だけ, l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: p_Is票の少ない辺だけ);

            Assert.Equal(2, l_結果.Count);
            Assert.Equal(l_A, l_結果[0].A_配列);
            Assert.Equal(l_B, l_結果[1].A_配列);
            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal(1, l_統計.A_反復の端で除いた数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(0, l_統計.A_重なりで畳んだ辺の数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 短い反復の端は N の列で繋ぐ: 100 bp の単位が 3 回並ぶ縦列反復で、A が 3 つ目の単位の途中で終わり、B が 1 つ目の単位の途中から始まる。
        /// 共有は端から 250 bp 以内で、跨ぐペアが 57 組あるので、A + 長さ不明のギャップ (N 100 個) + B の 1 本にする
        /// </summary>
        [Fact]
        public void 短い反復の端はNの列で繋ぐ_縦列反復を挟み票が20組以上なら1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_単位 = V_生成_ゲノム(100, 4242);
            var l_Gt = l_G[..C_A長] + l_単位 + l_単位 + l_単位 + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + 250)];
            var l_B = l_Gt[(C_A長 + 50)..];
            var l_断片群 = V_断片群(V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密).Where(s => s + C_挿入長 <= l_A.Length || s >= C_A長 + 50), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2600, 2770, 3), 500));
            var l_ライブラリ = V_書き出し_断片("tandem", l_Gt, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal(l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B, Assert.Single(l_結果).A_配列);
            Assert.Equal(1, l_統計.A_短い反復を印で繋いだ数);
            Assert.Equal(0, l_統計.A_反復の端で除いた数);
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 短い反復の端で端の重なりの削り長が取れる辺は、先に削って埋め、埋まらなければ N の列で繋ぐ: A = G[..3000) と B = G[2800..) が 200 bp 重なる。<br/>
        /// 共有は端から 200 bp 以内で、跨ぐペアが 34 組あるので短い反復の辺になる。重なりを読むリードがあれば、A の末尾 200 bp と B の先頭 200 bp を削って局所組み立てで埋め、G の 1 本にする。<br/>
        /// 無ければ埋まらず、A + 長さ不明のギャップ (N 100 個) + B の 1 本にする (反復の端としては数えない)
        /// </summary>
        /// <param name="p_Is重なりを読むリードあり">挿入長 300 の断片を G 全体から出すか (出さなければ、重なりに掛からない断片と、A と B を跨ぐ長い断片だけ)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 短い反復の端_削り長が取れれば削って埋め埋まらなければNの列で繋ぐ(bool p_Is重なりを読むリードあり)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..3000];
            var l_B = l_G[2800..];
            var l_断片群 = p_Is重なりを読むリードあり ? V_断片群(V_断片の開始群(0, l_G.Length - C_挿入長, C_間隔_密), C_挿入長) : V_断片群(V_断片の開始群(0, l_G.Length - C_挿入長, C_間隔_密).Where(s => s + C_挿入長 <= 2800 || s >= 3000), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2600, 2700, 3), 500));
            var l_ライブラリ = V_書き出し_断片(p_Is重なりを読むリードあり ? "shorttrim" : "shorttrim_gap", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal(p_Is重なりを読むリードあり ? l_G : l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B, Assert.Single(l_結果).A_配列);
            Assert.Equal(p_Is重なりを読むリードあり ? 1 : 0, l_統計.A_端の重なりを削って埋めた数);
            Assert.Equal(p_Is重なりを読むリードあり ? 0 : 1, l_統計.A_短い反復を印で繋いだ数);
            Assert.Equal(0, l_統計.A_反復の端で除いた数);
        }

        /// <summary>
        /// 短い反復の端は、局所組み立てで埋まらなければ写しの選びでは繋がず、N の列で繋ぐ: G の 2,800 の所に 120 bp の写し R を、86 bp の間 M をおいて 2 つ入れる。<br/>
        /// A = P + R + M[..10)、B = M[76..) + R + Q は、A の末尾と B の先頭が R で重なる形だが、本当は間に M ともう 1 つの R がある。ペアの断片は継ぎ目から離れた所と A と B を跨ぐ 500 bp だけで、局所組み立ては R に届かず埋まらない。<br/>
        /// 写しの選びは R の両脇の短い窓がリード (G 全体) に出るかだけを見るので、M と R を飛ばしても通る。使わずに、A + 長さ不明のギャップ (N 100 個) + B の 1 本にする
        /// </summary>
        [Fact]
        public void 短い反復の端_埋まらなければ写しの選びでは繋がずNの列で繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_写し = V_生成_ゲノム(120, 4243);
            var l_Gt = l_G[..C_A長] + l_写し + V_生成_ゲノム(86, 4244) + l_写し + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + 130)];
            var l_B = l_Gt[(C_A長 + 196)..];
            var l_全体の断片 = V_断片群(V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密), C_挿入長);
            var l_リード = l_全体の断片.SelectMany(x => new[] { l_Gt.Substring(x.A_開始, C_リード長), l_Gt.Substring(x.A_開始 + x.A_断片長 - C_リード長, C_リード長) }).ToList();
            var l_断片群 = l_全体の断片.Where(x => x.A_開始 + C_挿入長 <= 2600 || x.A_開始 >= 3400).ToList();
            l_断片群.AddRange(V_断片群(V_断片の開始群(2600, 2700, 3), 500));
            var l_ライブラリ = V_書き出し_断片("shortcopy", l_Gt, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, () => ReadMinimizerIndex.V_構築(() => l_リード), C_リード長);

            Assert.Equal((0, 1), (l_統計.A_写しをリードで選んで繋いだ数, l_統計.A_短い反復を印で繋いだ数));
            Assert.Equal(l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B, Assert.Single(l_結果).A_配列);
        }

        /// <summary>
        /// 削って埋めた所に見込みの幅より長い道もあり、両脇と繋いだ形をリードで確かめられなければ埋めない: G の 2,800 の所に写し R を、間 M をおいて 2 つ入れる。A = P + R + M[..10)、B = M[^10..) + R + Q を、跨ぐ 900 bp の断片で繋ぐ。<br/>
        /// 重なりを削ると R を 1 つに畳んだ道が見込みの幅に収まって埋まるが、本当の R + M + R は幅の外にあり、長い道を探すと届く。両脇 30 bp と繋いだ形はリード長 (100) を超えて確かめられない。<br/>
        /// 畳んだ配列では繋がず、A + 長さ不明のギャップ (N 100 個) + B の 1 本にする
        /// </summary>
        /// <param name="p_間">M の長さ</param>
        /// <param name="p_写し長">R の長さ</param>
        [Theory]
        [InlineData(200, 120)]
        [InlineData(150, 150)]
        [InlineData(250, 100)]
        public void 削って埋める_長い道もありリードで確かめられなければ畳んで埋めない(int p_間, int p_写し長)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_写し = V_生成_ゲノム(p_写し長, 4243);
            var l_Gt = l_G[..C_A長] + l_写し + V_生成_ゲノム(p_間, 4244) + l_写し + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + p_写し長 + 10)];
            var l_B = l_Gt[(C_A長 + p_写し長 + p_間 - 10)..];
            var l_断片群 = V_断片群(V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2500, 2700, 3), 900));
            var l_ライブラリ = V_書き出し_断片($"longpath_{p_間}_{p_写し長}", l_Gt, l_断片群);
            var l_リード = l_断片群.SelectMany(x => new[] { l_Gt.Substring(x.A_開始, C_リード長), l_Gt.Substring(x.A_開始 + x.A_断片長 - C_リード長, C_リード長) }).ToList();

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, () => ReadMinimizerIndex.V_構築(() => l_リード), C_リード長);

            Assert.Equal((0, 0, 1), (l_統計.A_端の重なりを削って埋めた数, l_統計.A_写しをリードで選んで繋いだ数, l_統計.A_短い反復を印で繋いだ数));
            Assert.Equal(l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B, Assert.Single(l_結果).A_配列);
        }

        /// <summary>
        /// 票の少ない短い反復の端は、重なる見込みなら繋がない: 上と同じ縦列反復の場面 (A と B は 200 bp 重なる) で、跨ぐペアを 8 組に減らす。
        /// 両端に競う相手の票は無いが、ペアの間の見込みが 100 bp を超える重なりで、隣り合うならライブラリに無い長さの断片が要るので、反復の端として除き 2 本のまま
        /// </summary>
        [Fact]
        public void 短い反復の端_票が10組未満でペアの見込みで重なるなら繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_単位 = V_生成_ゲノム(100, 4242);
            var l_Gt = l_G[..C_A長] + l_単位 + l_単位 + l_単位 + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + 250)];
            var l_B = l_Gt[(C_A長 + 50)..];
            var l_断片群 = V_断片群(V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密).Where(s => s + C_挿入長 <= l_A.Length || s >= C_A長 + 50), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2600, 2770, 3).Where(static (s, i) => i % 8 == 0), 500));
            var l_ライブラリ = V_書き出し_断片("tandem_few", l_Gt, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_票の少ない辺を印で繋いだ数);
            Assert.Equal(1, l_統計.A_反復の端で除いた数);
        }

        /// <summary>
        /// 競う相手の無い反復の端は、長さ不明のギャップで繋ぐ: 上と同じ縦列反復の場面 (A と B は 200 bp 重なる) に、片の中の 500 bp の断片を足す。
        /// A の末尾 250 bp と B の先頭 250 bp が反復で、250 bp まで重なりうるので、ペアの間の見込み (約 −400) は、断片長の上限で決めた下限 (約 −260) から 250 を引いた値より大きい。A + N 100 個 + B の 1 本にする (片は削らない)。
        /// A の末尾と別の配列 C の先頭を結ぶペアが 2 組あれば、票が 2 位の 10 倍に届かないので繋がない
        /// </summary>
        /// <param name="p_競う組数">A と C を結ぶペアの数</param>
        [Theory]
        [InlineData(0)]
        [InlineData(2)]
        public void 競う相手の無い反復の端_長さ不明のギャップで繋ぐ(int p_競う組数)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_単位 = V_生成_ゲノム(100, 4242);
            var l_Gt = l_G[..C_A長] + l_単位 + l_単位 + l_単位 + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + 250)];
            var l_B = l_Gt[(C_A長 + 50)..];
            var l_C = V_生成_ゲノム(C_挟むB長, C_ゲノムの種 + 1);
            var l_断片群 = V_断片群(V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密).Where(s => s + C_挿入長 <= l_A.Length || s >= C_A長 + 50), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(0, 2000, 50), 500));
            l_断片群.AddRange(V_断片群(V_断片の開始群(2600, 2770, 3).Where(static (s, i) => i % 8 == 0), 500));
            var l_ライブラリ = V_書き出し_断片("repeat_alone_" + p_競う組数, l_Gt, l_断片群);
            l_ライブラリ.AddRange(V_書き出し_断片("repeat_alone_c_" + p_競う組数, l_C, V_断片群(V_断片の開始群(0, l_C.Length - C_挿入長, C_間隔_密), C_挿入長)));
            l_ライブラリ.AddRange(V_書き出し_断片("repeat_alone_ac_" + p_競う組数, l_A + l_C, V_断片群(new[] { 2650, 2662 }.Take(p_競う組数), 500)));

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B), ("c", l_C)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(p_競う組数 == 0 ? [l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B, l_C] : [l_A, l_B, l_C], l_結果.Select(x => x.A_配列));
            Assert.Equal(p_競う組数 == 0 ? 1 : 0, l_統計.A_票の少ない辺を印で繋いだ数);
        }

        /// <summary>
        /// 辺に競う相手が無いかの判定: 票が 5 以上で、次点の 10 倍以上のときだけ真
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">両端の次点の票の大きいほう</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(5, 0, true)]
        [InlineData(4, 0, false)]
        [InlineData(10, 1, true)]
        [InlineData(9, 1, false)]
        [InlineData(51, 9, false)]
        public void 競う相手の無い辺の判定_票が5以上で次点の10倍以上のときだけ真(int p_票数, int p_次点の票, bool p_期待)
        {
            Assert.Equal(p_期待, PairBridgeFiller.Is競う相手の無い辺(p_票数, p_次点の票));
        }

        /// <summary>
        /// 短い側に競う相手が無いかの判定: 長さ 1,000 bp 以下の頂点の、繋ぐ側の端の次点だけを見て、票がその 10 倍以上なら真
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_u長">u の長さ</param>
        /// <param name="p_x長">x の長さ</param>
        /// <param name="p_u端の次点">u の端での次点の票数</param>
        /// <param name="p_x端の次点">x の左端での次点の票数</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(25, 1000, 50000, 7, 9, false)]   // u だけ短い: 次点 7、25 < 70
        [InlineData(25, 1001, 50000, 7, 9, true)]    // どちらも長い: 次点を数えない
        [InlineData(89, 50000, 1000, 7, 9, false)]   // x だけ短い: 次点 9、89 < 90
        [InlineData(90, 50000, 1000, 7, 9, true)]    // ちょうど 10 倍
        [InlineData(30, 147474, 634, 5, 0, true)]    // 長い u の端の次点 5 (短い x をまたいだペア) は数えない
        [InlineData(25, 1758, 526, 0, 7, false)]     // 短い x の左端に別の配列が 7 票で入る
        [InlineData(70, 1000, 1000, 7, 3, true)]     // 両方短い: 大きいほう 7 の、ちょうど 10 倍
        [InlineData(69, 1000, 1000, 3, 7, false)]
        public void 短い側に競う相手が無いかの判定_短い頂点の端の次点だけを見る(int p_票数, int p_u長, int p_x長, int p_u端の次点, int p_x端の次点, bool p_期待)
        {
            Assert.Equal(p_期待, PairBridgeFiller.Is短い側に競う相手が無い(p_票数, p_u長, p_x長, p_u端の次点, p_x端の次点));
        }

        /// <summary>
        /// 票が濃さに見合わないかの判定: 薄いほうの端の比が 1.5 未満なら票によらず偽。1.5 以上なら、票が 5 × 比 に届かないときだけ真
        /// </summary>
        /// <param name="p_比">薄いほうの端の密度 ÷ 基準の密度</param>
        /// <param name="p_票数">辺の票数</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(1.04, 5, false)]
        [InlineData(1.49, 2, false)]
        [InlineData(1.5, 7, true)]
        [InlineData(1.5, 8, false)]
        [InlineData(6.0, 17, true)]
        [InlineData(6.0, 30, false)]
        [InlineData(0.9, 1, false)]
        public void 票が濃さに見合わないかの判定_比が1点5以上で票が5倍の比に届かないときだけ真(double p_比, int p_票数, bool p_期待)
        {
            Assert.Equal(p_期待, PairBridgeFiller.Is票が濃さの比に見合わない(p_比, p_票数));
        }

        /// <summary>
        /// 重なりうる長さ: u の末尾と x の先頭に同じ 100 bp を、端からの余りの長さを変えて置く。u の端から共有の始まりまでと、x の先頭から共有の終わりまでの、短いほう。共有が無ければ 0
        /// </summary>
        /// <param name="p_u余り">u の共有より後ろの長さ</param>
        /// <param name="p_x余り">x の共有より前の長さ</param>
        /// <param name="p_Is共有あり">共有を置くか</param>
        /// <param name="p_期待">期待する長さ</param>
        [Theory]
        [InlineData(10, 60, true, 110)]
        [InlineData(80, 60, true, 160)]
        [InlineData(0, 0, true, 100)]
        [InlineData(10, 60, false, 0)]
        public void 重なりうる長さ_共有の端からの広がりの短いほう(int p_u余り, int p_x余り, bool p_Is共有あり, int p_期待)
        {
            var l_共有 = V_生成_ゲノム(100, 4245);
            var l_u文字列 = V_生成_ゲノム(1000, 4246) + (p_Is共有あり ? l_共有 : V_生成_ゲノム(100, 4250)) + V_生成_ゲノム(p_u余り, 4247);
            var l_x文字列 = V_生成_ゲノム(p_x余り, 4248) + l_共有 + V_生成_ゲノム(1000, 4249);

            Assert.Equal(p_期待, PairBridgeFiller.Get_重なりうる長さ(l_u文字列, l_x文字列));
        }

        /// <summary>
        /// 隣り合うなら起こりえない長さのペアだけで結ばれた端は、N で繋がない: A の先にある反復 R のもう 1 つの写しが、B の先頭から 450 bp 入った所にある。
        /// A と R を結ぶ断片 (300 bp) は B の中の R に当たるが、A と B が隣り合うなら 700 bp を超える断片になる。
        /// A の末尾が R の中へ 100 bp 入り込み、反復の端になっているときも繋がない
        /// </summary>
        /// <param name="p_入り込む長さ">A の末尾が R の中へ入り込む長さ</param>
        [Theory]
        [InlineData(0)]
        [InlineData(100)]
        public void 票の少ない辺_隣り合うなら長すぎるペアだけならNで繋がない(int p_入り込む長さ)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_R = V_生成_ゲノム(300, 4244);
            var l_A = l_G[..C_A長] + l_R[..p_入り込む長さ];
            var l_B = l_G[C_A長..(C_A長 + 450)] + l_R + l_G[(C_A長 + 450)..];
            var l_全体 = l_G[..C_A長] + l_R + l_B;
            var l_断片群 = V_断片群(V_断片の開始群(0, l_全体.Length - C_挿入長, C_間隔_密).Where(s => s + C_挿入長 <= l_A.Length || s >= C_A長 + l_R.Length), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2610 + p_入り込む長さ, 2690 + p_入り込む長さ, 10), C_挿入長));
            var l_ライブラリ = V_書き出し_断片("impossible_pair_" + p_入り込む長さ, l_全体, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: true);

            Assert.Equal(1, l_統計.A_候補の辺の数);
            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
        }

        /// <summary>
        /// 票の少ない短い反復の端: 60 bp の単位が 3 回並ぶ縦列反復で、A が 3 つ目の単位の途中で終わり、B がその続きから始まる (重ならず、間 0)。
        /// 断片はどれも 500 bp で、跨ぐペアは 7 組。短い反復の辺 (票 10 以上) にはならず反復の端の辺として残る。
        /// 1 回目の橋渡しでは繋がない。票の少ない辺だけの橋渡しでは、両端に競う相手の票が無く、ペアの間の見込みも重ならないので、
        /// ほかの繋ぎ方を決めたあとに A + 長さ不明のギャップ (N 100 個) + B の 1 本にする
        /// </summary>
        /// <param name="p_Is票の少ない辺だけ">票の少ない辺だけの橋渡しか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 短い反復の端_票が10組未満なら票の少ない辺だけの橋渡しで最後に長さ不明のギャップで繋ぐ(bool p_Is票の少ない辺だけ)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_単位 = V_生成_ゲノム(60, 4243);
            var l_Gt = l_G[..C_A長] + l_単位 + l_単位 + l_単位 + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + 150)];
            var l_B = l_Gt[(C_A長 + 150)..];
            var l_断片群 = V_断片群(V_断片の開始群(0, l_Gt.Length - 500, C_間隔_密).Where(s => s + 500 <= l_A.Length || s >= l_A.Length), 500);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2590, 2700, 18), 500));
            var l_ライブラリ = V_書き出し_断片("tandem_few_apart_" + p_Is票の少ない辺だけ, l_Gt, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_Is票の少ない辺だけ: p_Is票の少ない辺だけ);

            Assert.Equal(p_Is票の少ない辺だけ ? [l_A + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_B] : [l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_短い反復を印で繋いだ数);
            Assert.Equal(p_Is票の少ない辺だけ ? 1 : 0, l_統計.A_票の少ない辺を印で繋いだ数);
            Assert.Equal(p_Is票の少ない辺だけ ? 0 : 1, l_統計.A_反復の端で除いた数);
        }

        /// <summary>
        /// 票の少ない反復の端の辺として繋ぐかの判定: 票の少ない辺で、ペアの間の見込みが −100 以上のときだけ真
        /// </summary>
        /// <param name="p_票数">首位の辺の票数</param>
        /// <param name="p_次点の票">両端の次点の票の大きいほう</param>
        /// <param name="p_間の長さ">ペアの間の見込み</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(7, 0, -100, true)]
        [InlineData(7, 0, -101, false)]
        [InlineData(7, 2, 0, false)]
        [InlineData(10, 0, 0, false)]
        public void 票の少ない反復の端を繋ぐかの判定_票の少ない辺で間の見込みが負100以上のときだけ真(int p_票数, int p_次点の票, int p_間の長さ, bool p_期待)
        {
            Assert.Equal(p_期待, PairBridgeFiller.Is票の少ない反復の端を繋ぐ(p_票数, p_次点の票, p_間の長さ));
        }

        /// <summary>
        /// 長い反復の端をほかの k で繋ぐ: B の先頭に A の末尾 450 bp の写しを置いた反復の端の辺でも、ほかの k の contig (G[1800..3850)) が<br/>
        /// A の末尾と B の先頭の一意な錨の間を繋ぎ、その配列がリード (G の 250 bp の窓、5 bp おき) に続けて出てくるので、その配列で G の 1 本にする
        /// </summary>
        [Fact]
        public void 長い反復の端をほかのkで繋ぐ_ほかのkのcontigが両端の錨を繋げばその配列で1本にする()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_A[(C_A長 - 450)..] + l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2200, 2320, 3), 650);
            var l_ライブラリ = V_書き出し_断片("longdup_otherk", l_G, l_断片群);
            var l_リード = Enumerable.Range(0, ((l_G.Length - 250) / 5) + 1).Select(i => l_G.Substring(i * 5, 250)).ToList();
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード.Concat(l_リード).ToList());

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, () => l_索引, 250, [l_G[1800..3850]]);

            Assert.Equal(l_G, Assert.Single(l_結果).A_配列);
            Assert.Equal((1, 0), (l_統計.A_ほかのkで繋いだ数, l_統計.A_反復の端で除いた数));
        }

        /// <summary>
        /// 長い反復の端は繋がない: B の先頭に A の末尾 450 bp の写しを置く。跨ぐペアが 20 組以上あっても、共有が端から 400 bp を超えるので繋がない
        /// </summary>
        [Fact]
        public void 長い反復の端は繋がない_共有が400bpを超えれば票が多くても繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_A[(C_A長 - 450)..] + l_G[C_B開始..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2200, 2320, 3), 650);
            var l_ライブラリ = V_書き出し_断片("longdup", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal([l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(1, l_統計.A_反復の端で除いた数);
            Assert.Equal(0, l_統計.A_短い反復を印で繋いだ数);
        }

        /// <summary>
        /// 重なりで畳む: A の末尾 100 bp と B の先頭 100 bp が同じ (本当の重なり)。間を読むリードが無く埋まらないので、重なりで畳んで A + B[100..] に繋ぐ
        /// </summary>
        [Fact]
        public void 重なりで畳む_末尾と先頭が100bp重なれば畳んで1本に繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[(C_A長 - C_重なりの長さ)..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2510, 2670, 10), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("overlap", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Single(l_結果);
            Assert.Equal(l_A + l_B[C_重なりの長さ..], l_結果[0].A_配列);
            Assert.Equal(l_G, l_結果[0].A_配列);
            Assert.Equal(1, l_統計.A_重なりで畳んだ辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
        }

        /// <summary>
        /// 重なりをリードで確かめる: A の末尾と B の先頭が 80 bp 重なり、埋まらない場面で、繋いだ配列 (112 bp) を含むリードが索引に無ければ畳まずに A + 印 + B で繋ぐ。
        /// 含むリードが 2 本あるときと、索引を渡さないときは今のまま畳む
        /// </summary>
        /// <param name="p_索引のリード数">索引に入れる、繋いだ配列を含むリードの本数 (負なら索引を渡さない)</param>
        /// <param name="p_Is畳む">畳むはずか</param>
        [Theory]
        [InlineData(0, false)]
        [InlineData(2, true)]
        [InlineData(-1, true)]
        public void 重なりをリードで確かめる_繋いだ配列がリードに無ければ畳まずに印で繋ぐ(int p_索引のリード数, bool p_Is畳む)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[(C_A長 - C_確かめる重なりの長さ)..];
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2510, 2670, 10), C_挿入長);
            var l_ライブラリ = V_書き出し_断片("confirm", l_G, l_断片群);
            var l_索引 = ReadMinimizerIndex.V_構築(() => Enumerable.Range(0, Math.Max(0, p_索引のリード数)).Select(i => l_G.Substring(2680 + (10 * i), 150)).ToList());

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_索引のリード数 < 0 ? null : () => l_索引, C_確かめるリード長);

            Assert.Single(l_結果);
            Assert.Equal(p_Is畳む ? l_G : l_A + Consts.未確認の繋ぎ目 + l_B, l_結果[0].A_配列);
            Assert.Equal(p_Is畳む ? 1 : 0, l_統計.A_重なりで畳んだ辺の数);
            Assert.Equal(p_Is畳む ? 0 : 1, l_統計.A_リードに無い重なりを印で繋いだ数);
        }

        /// <summary>
        /// 埋め方を重なりと比べる: 69 bp の単位 c が 2 回並ぶ所で、A は 1 つ目の c で終わり、B は 1 つ目の c の最後の 6 bp から始まる (本当の重なりは 6 bp)。<br/>
        /// A の末尾の 6 bp を c の末尾と同じにしたので、A の末尾と B の先頭は 75 bp 一致し、局所組み立ては c を 1 回余分に回る 63 bp で埋める。<br/>
        /// 2 つの写しと埋めた配列を繋いだ配列 (215 bp) が索引に無ければ、埋めずに重なりの扱いに回し、重なりもリードに無いので A + 印 + B で繋ぐ。<br/>
        /// 繋いだ配列を含むリードが 2 本あるときと、索引を渡さないときは今のまま埋める
        /// </summary>
        /// <param name="p_埋めた形のリード数">索引に入れる、繋いだ配列そのもののリードの本数 (負なら索引を渡さない)</param>
        /// <param name="p_Is埋める">今のまま埋めるはずか</param>
        [Theory]
        [InlineData(0, false)]
        [InlineData(2, true)]
        [InlineData(-1, true)]
        public void 埋め方を重なりと比べる_縦の反復を余分に回った埋め方がリードに無ければ埋めずに印で繋ぐ(int p_埋めた形のリード数, bool p_Is埋める)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_単位 = V_生成_ゲノム(C_縦の反復の単位長, 4343);
            var l_Gt = l_G[..(C_A長 - C_本当の重なり)] + l_単位[^C_本当の重なり..] + l_単位 + l_単位 + l_G[C_A長..];
            var l_A = l_Gt[..(C_A長 + C_縦の反復の単位長)];
            var l_B = l_Gt[(C_A長 + C_縦の反復の単位長 - C_本当の重なり)..];
            var l_埋めた配列 = l_単位[..^C_本当の重なり];
            var l_一致の長さ = C_縦の反復の単位長 + C_本当の重なり;
            var l_埋めた形 = l_A[^(l_一致の長さ + 1)..] + l_埋めた配列 + l_B[..(l_一致の長さ + 1)];
            var l_ライブラリ = V_書き出し_ペア("tandemfill", l_Gt, V_断片の開始群(0, l_Gt.Length - C_挿入長, C_間隔_密));
            var l_索引 = ReadMinimizerIndex.V_構築(() => Enumerable.Range(0, 10).Select(i => l_Gt.Substring(2650 + (10 * i), 250)).Concat(Enumerable.Repeat(l_埋めた形, Math.Max(0, p_埋めた形のリード数))).ToList());

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計, p_埋めた形のリード数 < 0 ? null : () => l_索引, C_確かめるリード長);

            Assert.Equal(215, l_埋めた形.Length);
            Assert.Equal(p_Is埋める ? l_A + l_埋めた配列 + l_B : l_A + Consts.未確認の繋ぎ目 + l_B, Assert.Single(l_結果).A_配列);
            Assert.Equal(p_Is埋める ? 1 : 0, l_統計.A_埋めて繋いだ辺の数);
            Assert.Equal(p_Is埋める ? 0 : 1, l_統計.A_重なりと食い違う埋め方の数);
            Assert.Equal(p_Is埋める ? 0 : 1, l_統計.A_リードに無い重なりを印で繋いだ数);
            Assert.Equal(0, l_統計.A_重なりで畳んだ辺の数);
        }

        /// <summary>
        /// 埋め方の確かめ: u の末尾と x の先頭が 80 bp 一致し、間に 40 bp を埋めたとき、繋いだ配列 (81 + 40 + 81 = 202 bp) を含むリードが 2 本あれば食い違わない (偽)、無ければ真。<br/>
        /// リード長が 202 bp 未満なら確かめられないので偽、埋めた配列に N があっても偽
        /// </summary>
        /// <param name="p_リード数">索引に入れる、繋いだ配列そのもののリードの本数</param>
        /// <param name="p_リード長">渡すリード長</param>
        /// <param name="p_IsNを含む">埋めた配列の先頭を N にするか</param>
        /// <param name="p_期待">期待する戻り値</param>
        [Theory]
        [InlineData(2, 250, false, false)]
        [InlineData(1, 250, false, true)]
        [InlineData(0, 250, false, true)]
        [InlineData(0, 201, false, false)]
        [InlineData(0, 250, true, false)]
        public void 埋め方の確かめ_写しと埋めた配列を繋いだ配列がリードに無ければ真(int p_リード数, int p_リード長, bool p_IsNを含む, bool p_期待)
        {
            var l_一致 = V_生成_ゲノム(80, 5151);
            var l_u = V_生成_ゲノム(300, 5152) + l_一致;
            var l_x = l_一致 + V_生成_ゲノム(300, 5153);
            var l_埋めた配列 = V_生成_ゲノム(40, 5154);
            var l_繋いだ配列 = l_u[^81..] + l_埋めた配列 + l_x[..81];
            var l_索引 = ReadMinimizerIndex.V_構築(() => Enumerable.Repeat(l_繋いだ配列, p_リード数).ToList());
            var l_渡す埋めた配列 = p_IsNを含む ? "N" + l_埋めた配列[1..] : l_埋めた配列;

            Assert.Equal(202, l_繋いだ配列.Length);
            Assert.Equal(p_期待, PairBridgeFiller.Is重なりと食い違う埋め方(l_索引, l_u, l_渡す埋めた配列, l_x, 80, p_リード長));
        }

        /// <summary>
        /// 長い道もある埋め方の確かめ: 削った後の u の末尾 30 bp、埋めた 40 bp、削った後の x の先頭 30 bp を繋いだ配列 (100 bp) を含むリードが 2 本あれば真、1 本以下なら偽。<br/>
        /// リード長が 100 bp 未満、u が 30 bp より短い、埋めた配列に N がある、索引が無いときは確かめられないので偽
        /// </summary>
        /// <param name="p_リード数">索引に入れる、繋いだ配列そのもののリードの本数</param>
        /// <param name="p_リード長">渡すリード長</param>
        /// <param name="p_u長">削った後の u の長さ</param>
        /// <param name="p_IsNを含む">埋めた配列の先頭を N にするか</param>
        /// <param name="p_Is索引あり">索引を渡すか</param>
        /// <param name="p_期待">期待する戻り値</param>
        [Theory]
        [InlineData(2, 100, 300, false, true, true)]
        [InlineData(1, 100, 300, false, true, false)]
        [InlineData(0, 100, 300, false, true, false)]
        [InlineData(2, 99, 300, false, true, false)]
        [InlineData(2, 100, 29, false, true, false)]
        [InlineData(2, 100, 300, true, true, false)]
        [InlineData(2, 100, 300, false, false, false)]
        public void 長い道もある埋め方の確かめ_両脇30bpと繋いだ形がリードに2本以上あれば真(int p_リード数, int p_リード長, int p_u長, bool p_IsNを含む, bool p_Is索引あり, bool p_期待)
        {
            var l_u = V_生成_ゲノム(p_u長, 5161);
            var l_x = V_生成_ゲノム(300, 5162);
            var l_埋めた配列 = V_生成_ゲノム(40, 5163);
            var l_繋いだ配列 = l_u[^Math.Min(30, l_u.Length)..] + l_埋めた配列 + l_x[..30];
            var l_索引 = p_Is索引あり ? ReadMinimizerIndex.V_構築(() => Enumerable.Repeat(l_繋いだ配列, p_リード数).ToList()) : null;
            var l_渡す埋めた配列 = p_IsNを含む ? "N" + l_埋めた配列[1..] : l_埋めた配列;

            Assert.Equal(p_期待, PairBridgeFiller.Is長い道もある埋め方がリードにある(l_索引, l_u, l_渡す埋めた配列, l_x, p_リード長));
        }

        /// <summary>
        /// 端の重なりを削って埋め直す: A = G[..3000) と B の先頭が G[2550..3000) で 450 bp 重なり、B の写しだけ G[2750..2792) の 42 bp が欠ける。<br/>
        /// 共有が端から 400 bp を超えるので短い反復にはならないが、2 つの端の重なりの形なので、A の末尾 450 bp と B の先頭 408 bp を削って局所組み立てで埋め直し、G の 1 本にする。<br/>
        /// 重なりの中を読むリードが無ければ埋まらず、今のとおり反復の端として繋がない
        /// </summary>
        /// <param name="p_Is重なりを読むリードあり">挿入長 300 の断片を G 全体から出すか (出さなければ、A と B を跨ぐ長い断片だけ)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 端の重なりを削って埋め直す_写しの欠けた重なりを局所組み立てで埋めて1本に繋ぐ(bool p_Is重なりを読むリードあり)
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..3000];
            var l_B = l_G[2550..2750] + l_G[2792..];
            var l_断片群 = p_Is重なりを読むリードあり ? V_断片群(V_断片の開始群(0, l_G.Length - C_挿入長, C_間隔_密), C_挿入長) : V_断片群(V_断片の開始群(0, 5700, C_間隔_密).Where(s => s + C_挿入長 <= 2550 || s >= 3000), C_挿入長);
            l_断片群.AddRange(V_断片群(V_断片の開始群(2380, 2440, 3), 650));
            var l_ライブラリ = V_書き出し_断片("trimfill", l_G, l_断片群);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群([("a", l_A), ("b", l_B)], l_ライブラリ, out var l_統計);

            Assert.Equal(p_Is重なりを読むリードあり ? [l_G] : [l_A, l_B], l_結果.Select(x => x.A_配列));
            Assert.Equal(p_Is重なりを読むリードあり ? 1 : 0, l_統計.A_端の重なりを削って埋めた数);
            Assert.Equal(p_Is重なりを読むリードあり ? 0 : 1, l_統計.A_反復の端で除いた数);
            Assert.Equal(0, l_統計.A_短い反復を印で繋いだ数);
        }

        /// <summary>
        /// 端の重なりの削り長: u = U(1500) + O(450)。x の先頭を O にすると (450, 450)、O から 42 bp を欠いた写しにすると (450, 408)。<br/>
        /// x の先頭に乱数の 60 bp を置くと先頭に届かないので null、O の後半と前半を入れ替えると順がそろわないので null
        /// </summary>
        /// <param name="p_場面">x の先頭の作り方</param>
        /// <param name="p_u側">期待する u 側の削る長さ (null なら戻り値が null)</param>
        /// <param name="p_x側">期待する x 側の削る長さ</param>
        [Theory]
        [InlineData("一致", 450, 450)]
        [InlineData("欠け", 450, 408)]
        [InlineData("先頭に別の配列", null, 0)]
        [InlineData("入れ替え", null, 0)]
        public void 端の重なりの削り長_重なりの形のときだけ削る長さを返す(string p_場面, int? p_u側, int p_x側)
        {
            var l_O = V_生成_ゲノム(450, 6161);
            var l_u = V_生成_ゲノム(1500, 6162) + l_O;
            var l_W = V_生成_ゲノム(1500, 6163);
            var l_x先頭 = p_場面 switch
            {
                "一致" => l_O,
                "欠け" => l_O[..200] + l_O[242..],
                "先頭に別の配列" => V_生成_ゲノム(60, 6164) + l_O,
                _ => l_O[225..] + l_O[..225],
            };

            var l_結果 = PairBridgeFiller.Get_端の重なりの削り長(l_u, l_x先頭 + l_W);

            Assert.Equal(p_u側 is { } l_u側 ? (l_u側, p_x側, 0, 0) : null, l_結果);
        }

        /// <summary>
        /// 写しをリードで選ぶ: 12 bp の単位 c が 14 回並ぶ縦の反復を挟む G で、u = L + c×14 + R[..200)、x = c×4 + R (x の写しは単位が 10 個少ない)。<br/>
        /// 削る長さは (168 + 200, 48 + 200)。索引に G の 250 bp の窓 (5 bp おき) を入れると、u の写しだけがリードに続けて出てくるので u の写しを返す。<br/>
        /// 索引に x の形の窓を入れると x の写し、どちらの形も入れると決められないので null、何も入れなければ null
        /// </summary>
        /// <param name="p_索引の形">索引に入れるリードの形 (G、x の形、両方、無し)</param>
        /// <param name="p_期待">期待する写し (u、x、null)</param>
        [Theory]
        [InlineData("G", "u")]
        [InlineData("x の形", "x")]
        [InlineData("両方", null)]
        [InlineData("無し", null)]
        public void 写しをリードで選ぶ_リードに続けて出てくる写しだけを返す(string p_索引の形, string? p_期待)
        {
            var l_単位 = V_生成_ゲノム(12, 7171);
            var l_L = V_生成_ゲノム(1500, 7172);
            var l_R = V_生成_ゲノム(1500, 7173);
            var l_長い反復 = string.Concat(Enumerable.Repeat(l_単位, 14));
            var l_短い反復 = string.Concat(Enumerable.Repeat(l_単位, 4));
            var l_u = l_L + l_長い反復 + l_R[..200];
            var l_x = l_短い反復 + l_R;
            var l_G = l_L + l_長い反復 + l_R;
            var l_x形 = l_L + l_短い反復 + l_R;
            var l_削り = (l_長い反復.Length + 200, l_短い反復.Length + 200, 0, 0);
            List<string> l_窓(string p_配列) => [.. Enumerable.Range(0, (p_配列.Length - 250) / 5).Select(i => p_配列.Substring(i * 5, 250))];
            var l_リード = p_索引の形 switch
            {
                "G" => l_窓(l_G),
                "x の形" => l_窓(l_x形),
                "両方" => [.. l_窓(l_G), .. l_窓(l_x形)],
                _ => [],
            };
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード.Concat(l_リード).ToList());

            var l_結果 = PairBridgeFiller.Get_リードで選んだ写し(l_索引, l_u, l_x, l_削り, 250);

            Assert.Equal(p_期待 switch { "u" => l_長い反復 + l_R[..200], "x" => l_短い反復 + l_R[..200], _ => null }, l_結果);
        }

        /// <summary>
        /// 多コピーの片はつながない: 埋まらないが票が多い場面で、単一コピーの配列を 10 本足し、B の全体から出るリードを 2.5 倍にすると、
        /// B の先頭の端は多コピーの片と見なして繋がず、統計の多コピーの端で除いた数は 1
        /// </summary>
        [Fact]
        public void 多コピーの片はつながない_Bの全体のリードを増やすと繋がず多コピーの端で除く()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_配列群 = V_多コピーの配列群(l_G[..C_A長], l_G[C_B開始..]);
            var l_ライブラリ = V_書き出し_多コピーの場面("multi_whole", l_G, p_B先頭を増やす: true, p_B全体を増やす: true);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count, l_結果.Count);
            Assert.Contains(l_配列群[0].A_配列, l_結果.Select(x => x.A_配列));
            Assert.Contains(l_配列群[1].A_配列, l_結果.Select(x => x.A_配列));
            Assert.DoesNotContain(l_結果, x => x.A_配列.Contains('N'));
            Assert.Equal(1, l_統計.A_多コピーの端で除いた数);
            Assert.Equal(0, l_統計.A_片端だけ濃い端を多コピーとしなかった数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
        }

        /// <summary>
        /// 片端だけ濃い長い配列: 同じ場面で B の先頭 1000 bp から出るリードだけを 2.5 倍にすると、B (3,150 bp) の反対の端と A の端は単一コピーの濃さなので、
        /// 被覆の偏りとみて多コピーの端とせず、印の N 列で 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void 片端だけ濃い長い配列_B先頭のリードだけを増やすと被覆の偏りとみて印で繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            var l_ライブラリ = V_書き出し_多コピーの場面("multi_head", l_G, p_B先頭を増やす: true);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count - 1, l_結果.Count);
            Assert.Contains(l_A[..^30] + new string('N', 110) + l_B[30..], l_結果.Select(x => x.A_配列));
            Assert.Equal(1, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_多コピーの端で除いた数);
            Assert.Equal(1, l_統計.A_片端だけ濃い端を多コピーとしなかった数);
        }

        /// <summary>
        /// 片端だけ濃い長い配列の判定: 頂点 0 = u、1 = u の逆、2 = x、3 = x の逆、基準の密度 0.1 で、窓の当たり数から比を決める
        /// </summary>
        /// <param name="p_u長">u の長さ</param>
        /// <param name="p_x長">x の長さ</param>
        /// <param name="p_u左の比">u の左端の窓の比</param>
        /// <param name="p_u右の比">u の右端の窓の比</param>
        /// <param name="p_x左の比">x の左端の窓の比</param>
        /// <param name="p_x右の比">x の右端の窓の比</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(3000, 3000, 1.0, 2.5, 1.0, 1.0, true)]
        [InlineData(1500, 3000, 1.0, 2.5, 1.0, 1.0, false)]
        [InlineData(3000, 3000, 2.5, 2.5, 1.0, 1.0, false)]
        [InlineData(3000, 3000, 1.0, 2.5, 1.9, 1.0, false)]
        [InlineData(3000, 3000, 1.0, 1.0, 2.5, 1.0, true)]
        [InlineData(3000, 3000, 1.0, 4.5, 1.0, 1.0, false)]
        public void 片端だけ濃い長い配列の判定_濃い端の配列が長く反対の端と相手が単一コピーの濃さのときだけ真(int p_u長, int p_x長, double p_u左の比, double p_u右の比, double p_x左の比, double p_x右の比, bool p_期待)
        {
            var l_頂点 = new[] { new string('A', p_u長), new string('A', p_u長), new string('C', p_x長), new string('C', p_x長) };
            var l_当たり数 = new[] { p_u右の比, p_u左の比, p_x右の比, p_x左の比 }.Select(static r => (int)Math.Round(r * C_判定の基準密度 * C_判定の窓長)).ToArray();

            Assert.Equal(p_期待, PairBridgeFiller.Is片端だけ濃い長い配列(l_当たり数, l_頂点, 0, 2, C_判定の基準密度));
        }

        /// <summary>
        /// 多コピーの片の検査: 同じ場面で B の先頭のリードを増やさなければ、今どおり印の N 列で繋ぎ、多コピーの端で除く数は 0
        /// </summary>
        [Fact]
        public void 多コピーの片の検査_B先頭のリードを増やさなければ今どおり印で繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            var l_ライブラリ = V_書き出し_多コピーの場面("multi_plain", l_G, p_B先頭を増やす: false);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count - 1, l_結果.Count);
            Assert.Contains(l_A[..^30] + new string('N', 110) + l_B[30..], l_結果.Select(x => x.A_配列));
            Assert.Equal(1, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_多コピーの端で除いた数);
        }

        /// <summary>
        /// 多コピーの片の検査 (両側が濃い): A の末尾 1000 bp と B の先頭 1000 bp の断片を同じだけ 2.5 倍にすると、被覆の偏りとみて多コピーとせず、印の N 列で繋ぐ
        /// </summary>
        [Fact]
        public void 多コピーの片の検査_両側の窓が同じだけ濃ければ繋ぐ()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            var l_ライブラリ = V_書き出し_多コピーの場面("multi_both", l_G, p_B先頭を増やす: true, p_A末尾も増やす: true);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count - 1, l_結果.Count);
            Assert.Equal(1, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_多コピーの端で除いた数);
        }

        /// <summary>
        /// 多コピーの片の検査 (両側がずっと濃い): A の末尾 1000 bp と B の先頭 1000 bp の断片を 5 回ずつ足し (約 6 倍)、跨ぐペアは 17 組のままにすると、
        /// 票が濃さに見合わないので繋がず、統計の多コピーの端で除いた数は 1
        /// </summary>
        [Fact]
        public void 多コピーの片の検査_両側の窓がずっと濃いのに票が少なければ繋がない()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_A = l_G[..C_A長];
            var l_B = l_G[C_B開始..];
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            var l_ライブラリ = V_書き出し_多コピーの場面("multi_dense", l_G, p_B先頭を増やす: true, p_A末尾も増やす: true, p_足す回数: 5);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count, l_結果.Count);
            Assert.DoesNotContain(l_結果, x => x.A_配列.Contains('N'));
            Assert.Equal(1, l_統計.A_多コピーの端で除いた数);
            Assert.Equal(0, l_統計.A_印で繋いだ辺の数);
            Assert.Equal(0, l_統計.A_埋めて繋いだ辺の数);
        }

        /// <summary>
        /// 縦の反復の片を挟む: A・単位 350 bp の反復 5 回・B のゲノムを、A、片 P (単位 1.5 回分)、B の 3 本で渡し、A の末尾の窓のリードを 2.5 倍にすると、
        /// A → P は先に繋がり、多コピーの端の P → B を 500 個以上の N 列で繋いで 1 本になり、縦の反復の片で繋いだ数は 1、多コピーの端で除いた数は 0
        /// </summary>
        [Fact]
        public void 縦の反復の片を挟む_反対の端が繋がり相手が単一コピーならN列で1本に繋ぐ()
        {
            var (l_G, l_A, l_P, l_B) = V_縦の反復の場面(p_Is周期あり: true);
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            l_配列群.Insert(1, ("p", l_P));
            var l_ライブラリ = V_書き出し_縦の反復の場面("tandem_join", l_G, p_A末尾を増やす: true, p_片を足す回数: 0);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count - 2, l_結果.Count);
            Assert.Equal(1, l_統計.A_縦の反復の片で繋いだ数);
            Assert.Equal(0, l_統計.A_多コピーの端で除いた数);
            var l_繋いだ配列 = l_結果.Select(x => x.A_配列).Select(x => x.EndsWith(l_B, StringComparison.Ordinal) ? x : Util.V_逆相補_曖昧塩基あり(x)).Single(x => x.EndsWith(l_B, StringComparison.Ordinal));
            var l_Bの前 = l_繋いだ配列[..^l_B.Length];
            var l_N列の長さ = l_Bの前.Length - l_Bの前.TrimEnd('N').Length;
            Assert.True(l_N列の長さ >= PairBridgeFiller.C_縦の反復のN列の最小数);
            Assert.EndsWith(l_P[C_挿入長..], l_Bの前.TrimEnd('N'), StringComparison.Ordinal);
            Assert.StartsWith(l_A[..(C_A長 - C_挿入長)], l_繋いだ配列, StringComparison.Ordinal);
        }

        /// <summary>
        /// 縦の反復の片を挟む (片に周期が無い): 同じ形で、片を周期の無い 525 bp にして片の中だけの断片を 3 回ずつ足すと、
        /// A → P は繋がるが、P → B は多コピーの端として繋がず、縦の反復の片で繋いだ数は 0、多コピーの端で除いた数は 1
        /// </summary>
        [Fact]
        public void 縦の反復の片を挟む_片に周期が無ければ繋がない()
        {
            var (l_G, l_A, l_P, l_B) = V_縦の反復の場面(p_Is周期あり: false);
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            l_配列群.Insert(1, ("p", l_P));
            var l_ライブラリ = V_書き出し_縦の反復の場面("tandem_noperiod", l_G, p_A末尾を増やす: true, p_片を足す回数: C_片の断片を足す回数);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count - 1, l_結果.Count);
            Assert.Contains(l_B, l_結果.Select(x => x.A_配列));
            Assert.Equal(0, l_統計.A_縦の反復の片で繋いだ数);
            Assert.Equal(1, l_統計.A_多コピーの端で除いた数);
        }

        /// <summary>
        /// 縦の反復の片を挟む (片の反対の端が空き): A の末尾のリードを増やさないと、A → P も多コピーの端になって繋がらず、
        /// P → B も繋がない。縦の反復の片で繋いだ数は 0、多コピーの端で除いた数は 2
        /// </summary>
        [Fact]
        public void 縦の反復の片を挟む_片の反対の端が繋がっていなければ繋がない()
        {
            var (l_G, l_A, l_P, l_B) = V_縦の反復の場面(p_Is周期あり: true);
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            l_配列群.Insert(1, ("p", l_P));
            var l_ライブラリ = V_書き出し_縦の反復の場面("tandem_open", l_G, p_A末尾を増やす: false, p_片を足す回数: 0);

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(l_配列群.Count, l_結果.Count);
            Assert.DoesNotContain(l_結果, x => x.A_配列.Contains('N'));
            Assert.Equal(0, l_統計.A_縦の反復の片で繋いだ数);
            Assert.Equal(2, l_統計.A_多コピーの端で除いた数);
        }

        /// <summary>
        /// 縦の反復の片で繋ぐ N 列の長さ: 周期のある 525 bp の片で、片の比・相手の比・票数・片の長さの条件を満たすときだけ、
        /// max(500, round((片の比 − 1) × 片の長さ)) を返す
        /// </summary>
        /// <param name="p_片の長さ">片の長さ (単位 350 bp の繰り返しを切る長さ)</param>
        /// <param name="p_片の比">片の濃さの比</param>
        /// <param name="p_相手の比">相手の濃さの比</param>
        /// <param name="p_票数">票数</param>
        /// <param name="p_期待">期待する N 列の長さ、繋がないなら null</param>
        [Theory]
        [InlineData(525, 3.0, 1.0, 20, 1050)]
        [InlineData(525, 1.5, 1.0, 20, 500)]
        [InlineData(525, 3.0, 1.0, 9, null)]
        [InlineData(525, 3.0, 1.9, 20, null)]
        [InlineData(525, 10.5, 1.0, 20, null)]
        [InlineData(1050, 3.0, 1.0, 20, null)]
        public void 縦の反復の片で繋ぐN列の長さ_条件を満たすときだけ推定の長さを返す(int p_片の長さ, double p_片の比, double p_相手の比, int p_票数, int? p_期待)
        {
            var l_単位 = V_生成_ゲノム(C_挟む単位長, C_挟む種 + 1);
            var l_片 = string.Concat(Enumerable.Repeat(l_単位, 4))[..p_片の長さ];

            Assert.Equal(p_期待, PairBridgeFiller.Get_縦の反復の片で繋ぐN列の長さ(l_片, p_片の比, p_相手の比, p_票数));
        }

        /// <summary>
        /// 縦の反復の片の検査: 単位 294 bp を 2 回と 59 bp 続けた 647 bp の片は、後ろの写しの 20 か所を変えても真 (ずらし 294 で一致 92%)、40 か所変えると偽 (86%)。
        /// 乱数の 769 bp と、単位 500 bp に 90 bp 続けた片 (重なりが 100 bp 未満) は偽
        /// </summary>
        /// <param name="p_単位長">単位の長さ、0 なら乱数の片</param>
        /// <param name="p_片の長さ">片の長さ</param>
        /// <param name="p_変える数">後ろの写しで変える塩基の数</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(294, 647, 0, true)]
        [InlineData(294, 647, 20, true)]
        [InlineData(294, 647, 40, false)]
        [InlineData(0, 769, 0, false)]
        [InlineData(500, 590, 0, false)]
        public void 縦の反復の片の検査_ずらした自分と9割以上重なるときだけ真(int p_単位長, int p_片の長さ, int p_変える数, bool p_期待)
        {
            var l_片 = p_単位長 == 0 ? V_生成_ゲノム(p_片の長さ, C_挟む種 + 2) : string.Concat(Enumerable.Repeat(V_生成_ゲノム(p_単位長, C_挟む種 + 3), 3))[..p_片の長さ];
            var l_文字 = l_片.ToCharArray();
            for (var l_変える = 0; l_変える < p_変える数; l_変える++)
            {
                var l_位置 = p_単位長 + (l_変える * 7);
                l_文字[l_位置] = l_文字[l_位置] == 'A' ? 'C' : 'A';
            }

            Assert.Equal(p_期待, PairBridgeFiller.Is縦の反復の片(new string(l_文字)));
        }

        /// <summary>
        /// 反復を越える辺の判定: 頂点 0/1 = A、2/3 = 反復 R (713 bp、9 倍の濃さ)、4/5 = B、6/7 = C。A → R が 50 票、A → B が 4 票、
        /// B^1 → R^1 が 50 票、B^1 → A^1 が 4 票のとき (0, 4, 713) を 1 つ選ぶ。票が 2、次点 (A → C) が 2、互いでない (B^1 の相手が C^1)、
        /// A の出る辺が埋まっている、B の左端の比が 2.0、A の票の 1 位が R でない (A → B が 1 位) のときは選ばない
        /// </summary>
        /// <param name="p_場面">0 基本、1 票が 2、2 次点が多い、3 互いでない、4 A の出る辺が埋まっている、5 B の左端が濃い、6 1 位が R でない</param>
        /// <param name="p_期待する数">選ぶ辺の数</param>
        [Theory]
        [InlineData(0, 1)]
        [InlineData(1, 0)]
        [InlineData(2, 0)]
        [InlineData(3, 0)]
        [InlineData(4, 0)]
        [InlineData(5, 0)]
        [InlineData(6, 0)]
        public void 反復を越える辺の判定_互いに選び合い票が足りるときだけ選ぶ(int p_場面, int p_期待する数)
        {
            var l_票数 = p_場面 == 1 ? 2 : 4;
            var l_向きの票数 = new Dictionary<int, List<(int A_先, int A_票数)>>
            {
                [0] = p_場面 == 6 ? new List<(int A_先, int A_票数)> { (4, l_票数), (2, C_判定の反復への票) } : new List<(int A_先, int A_票数)> { (2, C_判定の反復への票), (4, l_票数) },
                [5] = new List<(int A_先, int A_票数)> { (3, C_判定の反復への票), (p_場面 == 3 ? 7 : 1, l_票数) },
            };
            if (p_場面 == 2)
            {
                l_向きの票数[0].Add((6, 2));
            }

            var l_長さ = new[] { C_判定の配列長, C_判定の配列長, C_判定の反復長, C_判定の反復長, C_判定の配列長, C_判定の配列長, C_判定の配列長, C_判定の配列長 };
            var l_比 = new[] { 1D, 1D, 9D, 9D, 1D, p_場面 == 5 ? 2D : 1D, 1D, 1D };
            var l_出る空き = Enumerable.Repeat(true, l_長さ.Length).ToArray();
            var l_入る空き = Enumerable.Repeat(true, l_長さ.Length).ToArray();
            if (p_場面 == 4)
            {
                l_出る空き[0] = false;
                l_入る空き[1] = false;
            }

            var l_結果 = PairBridgeFiller.Get_反復を越える辺(l_向きの票数, l_長さ, l_比, l_出る空き, l_入る空き, static (_, _) => 0);

            Assert.Equal(p_期待する数, l_結果.Count);
            if (p_期待する数 == 1)
            {
                Assert.Equal((0, 4, C_判定の反復長), l_結果[0]);
            }
        }

        /// <summary>
        /// 反復を越える N 列の長さ: A → R → B の R (713 bp) に、A の末尾が 100 bp、B の先頭が 80 bp 入り込んでいれば 713 − 180 = 533。
        /// 片側しか重ならなければ 713、2 つの重なりの和が R より長ければ下限の 10
        /// </summary>
        /// <param name="p_左の重なり">A の末尾と R の先頭の重なり</param>
        /// <param name="p_右の重なり">R の末尾と B の先頭の重なり</param>
        /// <param name="p_期待">N 列の長さ</param>
        [Theory]
        [InlineData(100, 80, 533)]
        [InlineData(100, 0, 713)]
        [InlineData(400, 400, 10)]
        public void 反復を越えるN列の長さ_両側の重なりを引く(int p_左の重なり, int p_右の重なり, int p_期待)
        {
            var l_向きの票数 = new Dictionary<int, List<(int A_先, int A_票数)>>
            {
                [0] = [(2, C_判定の反復への票), (4, 4)],
                [5] = [(3, C_判定の反復への票), (1, 4)],
            };
            var l_重なり = new Dictionary<(int, int), int> { [(0, 2)] = p_左の重なり, [(3, 1)] = p_左の重なり, [(2, 4)] = p_右の重なり, [(5, 3)] = p_右の重なり };
            int[] l_長さ = [C_判定の配列長, C_判定の配列長, C_判定の反復長, C_判定の反復長, C_判定の配列長, C_判定の配列長];

            var l_結果 = PairBridgeFiller.Get_反復を越える辺(l_向きの票数, l_長さ, [1D, 1D, 9D, 9D, 1D, 1D], [.. l_長さ.Select(static _ => true)], [.. l_長さ.Select(static _ => true)], (l_前, l_後) => l_重なり[(l_前, l_後)]);

            Assert.Equal([(0, 4, p_期待)], l_結果);
        }

        /// <summary>
        /// 端の一致の長さ: 末尾 60 bp を共有すれば 60、共有が 24 bp なら 0 (25 bp から数える)、無関係なら 0
        /// </summary>
        /// <param name="p_共有">共有する長さ</param>
        /// <param name="p_期待">返す長さ</param>
        [Theory]
        [InlineData(60, 60)]
        [InlineData(24, 0)]
        [InlineData(0, 0)]
        public void 端の一致の長さ_末尾と先頭の一番長い一致を返す(int p_共有, int p_期待)
        {
            var l_前 = V_生成_ゲノム(C_A長, C_ゲノムの種);
            var l_後 = l_前[(l_前.Length - p_共有)..] + V_生成_ゲノム(C_挟むB長, C_越える種 + 1);

            Assert.Equal(p_期待, PairBridgeFiller.Get_端の一致の長さ(l_前, l_後));
        }

        /// <summary>
        /// 正準辺の票を向きに直す: (0, 4) の 3 票と (0, 2) の 5 票は、0 から [2, 4] の順、5 から [1]、3 から [1] になる
        /// </summary>
        [Fact]
        public void 向きの票数_正準辺を両向きに直し票の多い順に並べる()
        {
            var l_票 = new Dictionary<(int A_始, int A_終), List<int>>
            {
                [(0, 4)] = [300, 310, 320],
                [(0, 2)] = [200, 210, 220, 230, 240],
            };

            var l_結果 = PairBridgeFiller.Get_向きの票数(l_票);

            Assert.Equal(new (int, int)[] { (2, 5), (4, 3) }, l_結果[0]);
            Assert.Equal(new (int, int)[] { (1, 3) }, l_結果[5]);
            Assert.Equal(new (int, int)[] { (1, 5) }, l_結果[3]);
        }

        /// <summary>
        /// 反復を越える場面: A (2,800)・R (600、中の断片を 12 回ずつ足して濃くする)・B (3,000) のゲノムを、A、R、B と単一コピーの配列 10 本で渡し、
        /// R を跨いで A と B を結ぶ 900 bp の断片を 4 本足すと、A と B が N 600 個 (R の長さ) で 1 本になり、R は残り、反復を越えて繋いだ数は 1。
        /// 長い断片が 2 本なら繋がない
        /// </summary>
        /// <param name="p_長い断片の数">R を跨ぐ長い断片の数</param>
        /// <param name="p_期待する数">反復を越えて繋ぐ辺の数</param>
        [Theory]
        [InlineData(4, 1)]
        [InlineData(2, 0)]
        public void 反復を越える場面_跨ぐペアが足りればN列で繋ぐ(int p_長い断片の数, int p_期待する数)
        {
            var l_A = V_生成_ゲノム(C_A長, C_ゲノムの種);
            var l_R = V_生成_ゲノム(C_越える反復長, C_越える種);
            var l_B = V_生成_ゲノム(C_挟むB長, C_越える種 + 1);
            var l_G = l_A + l_R + l_B;
            var l_配列群 = V_多コピーの配列群(l_A, l_B);
            l_配列群.Insert(1, ("r", l_R));
            var l_断片群 = V_断片群(V_断片の開始群(0, l_G.Length - C_挿入長, C_間隔_密), C_挿入長);
            var l_Rの中 = l_断片群.Where(x => x.A_開始 >= C_A長 && x.A_開始 + C_挿入長 <= C_A長 + C_越える反復長).ToList();
            for (var l_越える反復を足す回数の番号 = 0; l_越える反復を足す回数の番号 < C_越える反復を足す回数; l_越える反復を足す回数の番号++)
            {
                l_断片群.AddRange(l_Rの中);
            }

            l_断片群.AddRange(V_断片群(Enumerable.Range(0, p_長い断片の数).Select(i => C_A長 - C_越える断片の始まり + (i * C_越える断片の間隔)), C_越える断片長));
            var l_ライブラリ = V_書き出し_断片("skip_" + p_長い断片の数, l_G, l_断片群);
            for (var l_多コピーの配列 = 0; l_多コピーの配列 < C_多コピーの配列数; l_多コピーの配列++)
            {
                var l_配列 = V_生成_ゲノム(C_多コピーの配列の長さ, C_多コピーの種 + l_多コピーの配列);
                l_ライブラリ.AddRange(V_書き出し_断片("skip_" + p_長い断片の数 + "_" + l_多コピーの配列, l_配列, V_断片群(V_断片の開始群(0, 700, C_間隔_密), C_挿入長)));
            }

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(p_期待する数, l_統計.A_反復を越えて繋いだ数);
            Assert.Equal(l_配列群.Count - p_期待する数, l_結果.Count);
            Assert.Contains(l_R, l_結果.Select(x => x.A_配列));
            if (p_期待する数 == 1)
            {
                var l_繋いだ形 = l_A + new string('N', C_越える反復長) + l_B;
                Assert.Contains(l_結果, x => x.A_配列 == l_繋いだ形 || x.A_配列 == Util.V_逆相補_曖昧塩基あり(l_繋いだ形));
            }
        }

        /// <summary>
        /// 共有の判定: u の末尾と x の先頭が縦の反復の別々の写し (400 bp の単位、写しごとに 5% の置換) を持てば入り組む。
        /// 1 つの重なり (300 bp) を共有するだけなら入り組まず、無関係の配列どうしも入り組まない
        /// </summary>
        /// <param name="p_場面">0 縦の反復、1 1 つの重なり、2 無関係</param>
        /// <param name="p_期待">入り組むか</param>
        [Theory]
        [InlineData(0, true)]
        [InlineData(1, false)]
        [InlineData(2, false)]
        public void 共有の判定_縦の反復の写しどうしのときだけ入り組む(int p_場面, bool p_期待)
        {
            var l_A = V_生成_ゲノム(C_A長, C_入り組む種 + 1);
            var l_B = V_生成_ゲノム(C_挟むB長, C_入り組む種 + 2);
            var l_写し = V_縦の反復の写し群();
            var l_重なり = V_生成_ゲノム(C_判定の重なり長, C_入り組む種 + 3);
            var (l_u, l_x) = p_場面 switch
            {
                0 => (l_A + l_写し[0] + l_写し[1], l_写し[2] + l_写し[3] + l_B),
                1 => (l_A + l_重なり, l_重なり + l_B),
                _ => (l_A, l_B),
            };

            Assert.Equal(p_期待, PairBridgeFiller.Is共有が入り組む(l_u, l_x));
        }

        /// <summary>
        /// 入り組んだ反復の場面: A (2,800)・縦の反復 (400 bp の単位の写し 4 つ、写しごとに 5% の置換)・B (3,000) のゲノムを、
        /// A と反復の前の 650 bp (u)、反復の後ろの 650 bp と B (x)、単一コピーの配列 10 本で渡す (間の 300 bp はどの配列にも無い)。
        /// 抜けを跨いで u と x を結ぶ 700 bp の断片を 12 本足すと、u と x が N 100 個で 1 本になり、入り組んだ反復の端で繋いだ数は 1。
        /// 跨ぐ断片が 6 本なら (票が 10 未満) 繋がない
        /// </summary>
        /// <param name="p_跨ぐ断片の数">抜けを跨ぐ断片の数</param>
        /// <param name="p_期待する数">入り組んだ反復の端で繋ぐ辺の数</param>
        [Theory]
        [InlineData(12, 1)]
        [InlineData(6, 0)]
        public void 入り組んだ反復の場面_跨ぐペアが足りれば長さ不明のギャップで繋ぐ(int p_跨ぐ断片の数, int p_期待する数)
        {
            var l_A = V_生成_ゲノム(C_A長, C_入り組む種 + 1);
            var l_B = V_生成_ゲノム(C_挟むB長, C_入り組む種 + 2);
            var l_反復 = string.Concat(V_縦の反復の写し群());
            var l_G = l_A + l_反復 + l_B;
            var l_u = l_A + l_反復[..C_入り組むu側の反復長];
            var l_x = l_反復[(C_入り組むu側の反復長 + C_入り組む抜けの長さ)..] + l_B;
            var l_配列群 = V_多コピーの配列群(l_u, l_x);
            var l_断片群 = V_断片群(V_断片の開始群(0, l_G.Length - C_挿入長, C_間隔_密), C_挿入長);
            var l_跨ぐ始まり = l_u.Length + C_入り組む抜けの長さ - (C_入り組む断片長 - C_リード長);
            l_断片群.AddRange(V_断片群(Enumerable.Range(0, p_跨ぐ断片の数).Select(i => l_跨ぐ始まり + (i * C_入り組む断片の間隔)), C_入り組む断片長));
            var l_ライブラリ = V_書き出し_断片("tangle_" + p_跨ぐ断片の数, l_G, l_断片群);
            for (var l_多コピーの配列 = 0; l_多コピーの配列 < C_多コピーの配列数; l_多コピーの配列++)
            {
                var l_配列 = V_生成_ゲノム(C_多コピーの配列の長さ, C_多コピーの種 + l_多コピーの配列);
                l_ライブラリ.AddRange(V_書き出し_断片("tangle_" + p_跨ぐ断片の数 + "_" + l_多コピーの配列, l_配列, V_断片群(V_断片の開始群(0, 700, C_間隔_密), C_挿入長)));
            }

            var l_結果 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計);

            Assert.Equal(p_期待する数, l_統計.A_入り組んだ反復の端で繋いだ数);
            Assert.Equal(1 - p_期待する数, l_統計.A_反復の端で除いた数);
            Assert.Equal(l_配列群.Count - p_期待する数, l_結果.Count);
            if (p_期待する数 == 1)
            {
                var l_繋いだ形 = l_u + new string('N', FinalAssemblyPipeline.C_長さ不明のギャップ長) + l_x;
                Assert.Contains(l_結果, x => x.A_配列 == l_繋いだ形 || x.A_配列 == Util.V_逆相補_曖昧塩基あり(l_繋いだ形));
            }
        }

        /// <summary>
        /// スレッド数 1 と 4 で、出力が同じになる
        /// </summary>
        [Fact]
        public void スレッド数1と4で出力が同じになる()
        {
            var l_G = V_生成_ゲノム(C_ゲノム長, C_ゲノムの種);
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("a", l_G[..C_A長]), ("b", l_G[C_B開始..]) };
            var l_ライブラリ = V_書き出し_ペア("threads", l_G, V_断片の開始群(0, 5700, C_間隔_密));

            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = 21, A_スレッド数 = 1 };
            var l_一 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計一);
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = 21, A_スレッド数 = 4 };
            var l_四 = PairBridgeFiller.Get_繋いだ配列群(l_配列群, l_ライブラリ, out var l_統計四);

            Assert.Equal(l_一, l_四);
            Assert.Equal(l_統計一, l_統計四);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 区間 [p_始, p_終) が間 [C_A長, C_B開始) と重なるか
        /// </summary>
        /// <param name="p_始">区間の始め</param>
        /// <param name="p_終">区間の終わり (含まない)</param>
        /// <returns>重なるなら true</returns>
        private static bool V_重なる(int p_始, int p_終)
        {
            return p_始 < C_B開始 && p_終 > C_A長;
        }

        /// <summary>
        /// 断片の開始の並びを作る
        /// </summary>
        /// <param name="p_始">最初の開始</param>
        /// <param name="p_終">最後の開始 (含む)</param>
        /// <param name="p_間隔">間隔</param>
        /// <returns>開始の並び</returns>
        private static List<int> V_断片の開始群(int p_始, int p_終, int p_間隔)
        {
            var l_一覧 = new List<int>();
            for (var l_インデックス = p_始; l_インデックス <= p_終; l_インデックス += p_間隔)
            {
                l_一覧.Add(l_インデックス);
            }

            return l_一覧;
        }

        /// <summary>
        /// 乱数の種を固定したゲノム (ACGT のみ) を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>ゲノム</returns>
        private static string V_生成_ゲノム(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 縦の反復の写しを作る: 単位 (C_入り組む単位長) を C_入り組む写しの数 回写し、写しごとに塩基の C_写しの変異の百分率 % を別の塩基に置き換える
        /// </summary>
        /// <returns>写しの並び</returns>
        private static List<string> V_縦の反復の写し群()
        {
            var l_単位 = V_生成_ゲノム(C_入り組む単位長, C_入り組む種);
            var l_写し群 = new List<string>();
            for (var l_入り組む写し = 0; l_入り組む写し < C_入り組む写しの数; l_入り組む写し++)
            {
                var l_乱数 = new Random(C_入り組む種 + 10 + l_入り組む写し);
                var l_文字 = l_単位.ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.Next(C_百分率の分母) < C_写しの変異の百分率)
                    {
                        l_文字[l_文字の位置] = "ACGT"[("ACGT".IndexOf(l_文字[l_文字の位置]) + 1 + l_乱数.Next(3)) % 4];
                    }
                }

                l_写し群.Add(new string(l_文字));
            }

            return l_写し群;
        }

        /// <summary>
        /// A (= G[0..2800]) を作る
        /// </summary>
        /// <returns>配列 A</returns>
        private static string V_A()
        {
            return V_生成_ゲノム(C_ゲノム長, C_ゲノムの種)[..C_A長];
        }

        /// <summary>
        /// A だけを対象にした頂点の文字列と種の索引を作る
        /// </summary>
        /// <returns>頂点の文字列と種の索引</returns>
        private static (string[] 頂点, Dictionary<ulong, (int A_頂点, int A_位置, bool A_順向き)> 表) V_A単独の索引()
        {
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("a", V_A()) };
            var l_頂点 = PairBridgeFiller.Get_頂点群(l_配列群, out var l_対象);
            var l_表 = PairBridgeFiller.Get_種の索引(l_頂点, l_対象);
            return (l_頂点, l_表);
        }

        /// <summary>
        /// 当たりの頂点と位置、および d (頂点の長さ − 位置) を確かめる
        /// </summary>
        /// <param name="p_当たり">当たり</param>
        /// <param name="p_頂点">期待する頂点</param>
        /// <param name="p_位置">期待する位置</param>
        /// <param name="p_頂点群">頂点の文字列</param>
        /// <param name="p_d">期待する d</param>
        private static void V_当たりを確かめる((int A_頂点, int A_位置, int A_種のずれ)? p_当たり, int p_頂点, int p_位置, string[] p_頂点群, int p_d)
        {
            Assert.True(p_当たり.HasValue);
            Assert.Equal(p_頂点, p_当たり.Value.A_頂点);
            Assert.Equal(p_位置, p_当たり.Value.A_位置);
            Assert.Equal(p_d, p_頂点群[p_当たり.Value.A_頂点].Length - p_当たり.Value.A_位置);
        }

        /// <summary>
        /// 断片ごとに FASTQ のペア (R1 = 先頭 100 bp、R2 = 末尾 100 bp の逆相補) を書き出す
        /// </summary>
        /// <param name="p_接頭辞">ファイル名の接頭辞</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_開始群">断片の開始の並び</param>
        /// <returns>ライブラリ (順リードと逆リードのパス)</returns>
        private List<(string A_順リード, string A_逆リード)> V_書き出し_ペア(string p_接頭辞, string p_ゲノム, IReadOnlyList<int> p_開始群)
        {
            return V_書き出し_断片(p_接頭辞, p_ゲノム, V_断片群(p_開始群, C_挿入長));
        }

        /// <summary>
        /// 断片ごとに FASTQ のペアを書き出す (断片の長さは断片ごと。R1 = 先頭 100 bp、R2 = 末尾 100 bp の逆相補)
        /// </summary>
        /// <param name="p_接頭辞">ファイル名の接頭辞</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_断片群">断片の開始と長さの並び</param>
        /// <returns>ライブラリ (順リードと逆リードのパス)</returns>
        private List<(string A_順リード, string A_逆リード)> V_書き出し_断片(string p_接頭辞, string p_ゲノム, IReadOnlyList<(int A_開始, int A_断片長)> p_断片群)
        {
            var l_パス1 = Path.Combine(this._作業ディレクトリ, p_接頭辞 + "_1.fq");
            var l_パス2 = Path.Combine(this._作業ディレクトリ, p_接頭辞 + "_2.fq");
            using var l_書き込み1 = new StreamWriter(l_パス1);
            using var l_書き込み2 = new StreamWriter(l_パス2);
            for (var l_断片群の番号 = 0; l_断片群の番号 < p_断片群.Count; l_断片群の番号++)
            {
                var (l_s, l_長さ) = p_断片群[l_断片群の番号];
                var l_R1 = p_ゲノム.Substring(l_s, C_リード長);
                var l_R2 = Util.V_逆相補_曖昧塩基あり(p_ゲノム.Substring(l_s + l_長さ - C_リード長, C_リード長));
                l_書き込み1.WriteLine($"@pair{l_断片群の番号}/1\n{l_R1}\n+\n{new string('I', C_リード長)}");
                l_書き込み2.WriteLine($"@pair{l_断片群の番号}/2\n{l_R2}\n+\n{new string('I', C_リード長)}");
            }

            return [(l_パス1, l_パス2)];
        }

        /// <summary>
        /// 開始の並びに同じ断片の長さを付ける
        /// </summary>
        /// <param name="p_開始群">断片の開始の並び</param>
        /// <param name="p_断片長">断片の長さ</param>
        /// <returns>断片の開始と長さの並び</returns>
        private static List<(int A_開始, int A_断片長)> V_断片群(IEnumerable<int> p_開始群, int p_断片長)
        {
            return p_開始群.Select(s => (s, p_断片長)).ToList();
        }

        /// <summary>
        /// 印・間の場面の断片の並びを作る: A と B の中だけの挿入長 300 の断片 (A と B を跨がないもの) と、A と B を跨ぐ断片
        /// </summary>
        /// <param name="p_B開始">配列 B の開始 (ゲノムの位置)</param>
        /// <param name="p_跨ぐ開始群">A と B を跨ぐ断片の開始の並び</param>
        /// <param name="p_跨ぐ断片長">A と B を跨ぐ断片の長さ</param>
        /// <returns>断片の開始と長さの並び</returns>
        private static List<(int A_開始, int A_断片長)> V_場面の断片群(int p_B開始, IEnumerable<int> p_跨ぐ開始群, int p_跨ぐ断片長)
        {
            var l_一覧 = V_断片群(V_断片の開始群(0, 5700, C_間隔_密).Where(s => s + C_挿入長 <= C_A長 || s >= p_B開始), C_挿入長);
            l_一覧.AddRange(V_断片群(p_跨ぐ開始群, p_跨ぐ断片長));
            return l_一覧;
        }

        /// <summary>
        /// 印の場面で、A と B を跨ぐ断片を 6 組だけにした開始の並び (2650 から 9 bp おき)
        /// </summary>
        /// <returns>断片の開始の並び</returns>
        private static List<int> V_少ない跨ぐ開始群()
        {
            return [.. V_断片の開始群(2650, 2698, 3).Where(static (s, i) => i % 3 == 0)];
        }

        /// <summary>
        /// 密な断片の並びから、どちらかのリードが A と B の間 (2800〜2850) に掛かるものを除いた開始の並び
        /// </summary>
        /// <returns>断片の開始の並び</returns>
        private static List<int> V_間を読まない開始群()
        {
            return [.. V_断片の開始群(0, 5700, C_間隔_密).Where(static s => !V_重なる(s, s + C_リード長) && !V_重なる(s + 200, s + 300))];
        }

        /// <summary>
        /// 多コピーの場面の配列群を作る: A と B、それに単一コピーの配列を C_多コピーの配列数 本足す
        /// </summary>
        /// <param name="p_A">配列 A</param>
        /// <param name="p_B">配列 B</param>
        /// <returns>配列群 (ID と配列)</returns>
        private static List<(string A_ID, string A_配列)> V_多コピーの配列群(string p_A, string p_B)
        {
            var l_配列群 = new List<(string A_ID, string A_配列)> { ("a", p_A), ("b", p_B) };
            for (var l_多コピーの配列 = 0; l_多コピーの配列 < C_多コピーの配列数; l_多コピーの配列++)
            {
                l_配列群.Add(($"x{l_多コピーの配列}", V_生成_ゲノム(C_多コピーの配列の長さ, C_多コピーの種 + l_多コピーの配列)));
            }

            return l_配列群;
        }

        /// <summary>
        /// 多コピーの場面のリードを書き出す: 印・間の場面の断片に、必要なら B の先頭 1000 bp の断片を 2.5 倍にし、
        /// 足した単一コピーの配列それぞれの断片も書き出す
        /// </summary>
        /// <param name="p_接頭辞">ファイル名の接頭辞</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_B先頭を増やす">true なら B の先頭 1000 bp の断片を 2.5 倍にする</param>
        /// <param name="p_A末尾も増やす">true なら A の末尾 1000 bp の中だけの断片も同じく 2.5 倍にする</param>
        /// <param name="p_足す回数">1 以上なら、増やす断片を 2.5 倍にする代わりに、それぞれこの回数だけ足す</param>
        /// <param name="p_B全体を増やす">true なら B の先頭の窓だけでなく、B の中の断片をすべて増やす</param>
        /// <returns>ライブラリ (順リードと逆リードのパス)</returns>
        private List<(string A_順リード, string A_逆リード)> V_書き出し_多コピーの場面(string p_接頭辞, string p_ゲノム, bool p_B先頭を増やす, bool p_A末尾も増やす = false, int p_足す回数 = 0, bool p_B全体を増やす = false)
        {
            var l_断片群 = V_場面の断片群(C_B開始, V_断片の開始群(2650, 2698, 3), C_挿入長);
            if (p_B先頭を増やす)
            {
                var l_追加 = new List<(int A_開始, int A_断片長)>();
                var l_番号 = 0;
                foreach (var l_断片 in l_断片群)
                {
                    if ((l_断片.A_開始 >= C_B開始 && (p_B全体を増やす || l_断片.A_開始 < C_B開始 + C_B先頭の窓)) || (p_A末尾も増やす && l_断片.A_開始 >= C_A長 - C_B先頭の窓 && l_断片.A_開始 + C_挿入長 <= C_A長))
                    {
                        if (p_足す回数 > 0)
                        {
                            l_追加.AddRange(Enumerable.Repeat(l_断片, p_足す回数));
                            continue;
                        }

                        l_追加.Add(l_断片);
                        if (l_番号 % 2 == 0)
                        {
                            l_追加.Add(l_断片);
                        }

                        l_番号++;
                    }
                }

                l_断片群.AddRange(l_追加);
            }

            var l_ライブラリ = V_書き出し_断片(p_接頭辞, p_ゲノム, l_断片群);
            for (var l_多コピーの配列 = 0; l_多コピーの配列 < C_多コピーの配列数; l_多コピーの配列++)
            {
                var l_配列 = V_生成_ゲノム(C_多コピーの配列の長さ, C_多コピーの種 + l_多コピーの配列);
                l_ライブラリ.AddRange(V_書き出し_断片(p_接頭辞 + "_" + l_多コピーの配列, l_配列, V_断片群(V_断片の開始群(0, 700, C_間隔_密), C_挿入長)));
            }

            return l_ライブラリ;
        }

        /// <summary>
        /// 縦の反復の片を挟む場面のゲノムと配列を作る<br/>
        /// 周期ありなら、ゲノム = A + 単位 (350 bp) の 5 回 + B、片 P = 単位 + 単位の前半 175 bp。周期なしなら、ゲノム = A + P + B で、P は乱数の 525 bp
        /// </summary>
        /// <param name="p_Is周期あり">片を縦の反復の片にするか</param>
        /// <returns>ゲノム、配列 A、片 P、配列 B</returns>
        private static (string G, string A, string P, string B) V_縦の反復の場面(bool p_Is周期あり)
        {
            var l_A = V_生成_ゲノム(C_A長, C_ゲノムの種);
            var l_B = V_生成_ゲノム(C_挟むB長, C_挟む種);
            if (!p_Is周期あり)
            {
                var l_片 = V_生成_ゲノム(C_挟む片の長さ, C_挟む種 + 4);
                return (l_A + l_片 + l_B, l_A, l_片, l_B);
            }

            var l_単位 = V_生成_ゲノム(C_挟む単位長, C_挟む種 + 5);
            var l_反復 = string.Concat(Enumerable.Repeat(l_単位, C_挟む写しの数));
            return (l_A + l_反復 + l_B, l_A, l_反復[..C_挟む片の長さ], l_B);
        }

        /// <summary>
        /// 縦の反復の片を挟む場面のリードを書き出す: ゲノム全体に挿入長 300 の断片を密に置き、必要なら A の末尾 1000 bp から始まる断片 (反復へ跨ぐものも含む) を 2.5 倍にし、
        /// 片 (A の直後の C_挟む片の長さ) の中だけの断片を指定の回数ずつ足す。足した単一コピーの配列それぞれの断片も書き出す
        /// </summary>
        /// <param name="p_接頭辞">ファイル名の接頭辞</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_A末尾を増やす">true なら A の末尾 1000 bp から始まる断片を 2.5 倍にする</param>
        /// <param name="p_片を足す回数">片の中だけの断片を足す回数</param>
        /// <returns>ライブラリ (順リードと逆リードのパス)</returns>
        private List<(string A_順リード, string A_逆リード)> V_書き出し_縦の反復の場面(string p_接頭辞, string p_ゲノム, bool p_A末尾を増やす, int p_片を足す回数)
        {
            var l_断片群 = V_断片群(V_断片の開始群(0, p_ゲノム.Length - C_挿入長, C_間隔_密), C_挿入長);
            var l_追加 = new List<(int A_開始, int A_断片長)>();
            var l_番号 = 0;
            foreach (var l_断片 in l_断片群)
            {
                if (p_A末尾を増やす && l_断片.A_開始 >= C_A長 - C_B先頭の窓 && l_断片.A_開始 < C_A長)
                {
                    l_追加.Add(l_断片);
                    if (l_番号 % 2 == 0)
                    {
                        l_追加.Add(l_断片);
                    }

                    l_番号++;
                }

                if (l_断片.A_開始 >= C_A長 && l_断片.A_開始 + C_挿入長 <= C_A長 + C_挟む片の長さ)
                {
                    l_追加.AddRange(Enumerable.Repeat(l_断片, p_片を足す回数));
                }
            }

            l_断片群.AddRange(l_追加);
            var l_ライブラリ = V_書き出し_断片(p_接頭辞, p_ゲノム, l_断片群);
            for (var l_多コピーの配列 = 0; l_多コピーの配列 < C_多コピーの配列数; l_多コピーの配列++)
            {
                var l_配列 = V_生成_ゲノム(C_多コピーの配列の長さ, C_多コピーの種 + l_多コピーの配列);
                l_ライブラリ.AddRange(V_書き出し_断片(p_接頭辞 + "_" + l_多コピーの配列, l_配列, V_断片群(V_断片の開始群(0, 700, C_間隔_密), C_挿入長)));
            }

            return l_ライブラリ;
        }

        #endregion
    }
}
