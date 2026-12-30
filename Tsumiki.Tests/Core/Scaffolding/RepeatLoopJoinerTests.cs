using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Scaffolding;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 両端が同じ反復に入る配列を前後と繋ぐ処理 (RepeatLoopJoiner) の検証<br/>
    /// 乱数の配列 左・間・右 (各 1,500 bp) を反復 (600 bp) で結んだ 左 → 反復 → 間 → 反復 → 右 を、反復の両端 90 bp ずつを残して 4 本に切り分けて渡す
    /// </summary>
    public class RepeatLoopJoinerTests
    {
        #region 定数

        /// <summary>
        /// 反復でない配列の長さ
        /// </summary>
        private const int C_脇の長さ = 1500;

        /// <summary>
        /// 切り分けた配列に残す、反復の端の長さ
        /// </summary>
        private const int C_重なり = 90;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 深さを見る、繋ぐ側の長さ
        /// </summary>
        private const int C_周りの長さ = 3000;

        /// <summary>
        /// リードをずらす幅
        /// </summary>
        private const int C_リードのずれ = 3;

        #endregion

        #region フィールド

        /// <summary>
        /// 左の配列、間の配列、右の配列、反復
        /// </summary>
        private static readonly string _左 = V_生成(C_脇の長さ, 1), _間 = V_生成(C_脇の長さ, 2), _右 = V_生成(C_脇の長さ, 3), _反復 = V_生成(600, 4);

        /// <summary>
        /// 繋ぐ側だけが深い左の配列と右の配列
        /// </summary>
        private static readonly string _長い左 = V_生成(8 * C_脇の長さ, 10), _長い右 = V_生成(8 * C_脇の長さ, 11);

        /// <summary>
        /// 切り分ける前のゲノム
        /// </summary>
        private static readonly string _ゲノム = _左 + _反復 + _間 + _反復 + _右;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 4 本から元の並びが 1 塩基も違わずに戻り、反復だけの配列は消える。どの配列が逆向きでも同じ
        /// </summary>
        /// <param name="p_逆向き">逆相補で渡す配列の番号 (0: 左、1: 反復、2: 間、3: 右。-1 ならどれも順向き)</param>
        [Theory]
        [InlineData(-1)]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(2)]
        [InlineData(3)]
        public void 繋いだ配列群_元の並びに戻る(int p_逆向き)
        {
            var l_配列群 = Get_切り分けた配列群().Select((x, l_番号) => l_番号 == p_逆向き ? (x.A_ID, Util.V_逆相補(x.A_配列)) : x).ToList();

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群(l_配列群, Get_索引(_ゲノム), C_リード長, out var l_統計);

            var l_配列 = Assert.Single(l_結果).A_配列;
            Assert.Equal(_ゲノム, p_逆向き == 0 ? Util.V_逆相補(l_配列) : l_配列);
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 関わらない配列は、順も ID も配列も変わらない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_ほかの配列は変えない()
        {
            var l_ほか = V_生成(C_脇の長さ, 5);

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群([.. Get_切り分けた配列群(), ("other", l_ほか)], Get_索引(_ゲノム, l_ほか), C_リード長, out _);

            Assert.Equal([("left", _ゲノム), ("other", l_ほか)], l_結果);
        }

        /// <summary>
        /// 間の配列が 500 bp なら繋ぎ、499 bp なら繋がない (反復の端 90 bp ずつを含む長さ)
        /// </summary>
        /// <param name="p_間の長さ">間の配列の長さ</param>
        /// <param name="p_繋ぐ組数">繋ぐはずの端の組の数</param>
        [Theory]
        [InlineData(500, 2)]
        [InlineData(499, 0)]
        public void 繋いだ配列群_間が短ければ繋がない(int p_間の長さ, int p_繋ぐ組数)
        {
            var l_間 = _間[..(p_間の長さ - (2 * C_重なり))];

            _ = RepeatLoopJoiner.Get_繋いだ配列群(Get_切り分けた配列群(l_間), Get_索引(_左 + _反復 + l_間 + _反復 + _右), C_リード長, out var l_統計);

            Assert.Equal(p_繋ぐ組数, l_統計.A_繋いだ組数);
        }

        /// <summary>
        /// 手前と先が同じ配列の両端なら、環が 1 つか 2 つか決まらないので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_手前と先が同じ配列なら繋がない()
        {
            List<(string A_ID, string A_配列)> l_配列群 = [("outer", _反復[^C_重なり..] + _左 + _反復[..C_重なり]), ("repeat", _反復), ("inner", _反復[^C_重なり..] + _間 + _反復[..C_重なり])];

            V_確認_変わらない(l_配列群, 0, _左 + _反復 + _間 + _反復 + _左[..C_リード長]);
        }

        /// <summary>
        /// 反復の後ろに来る配列が 3 本あれば、コピー数が 2 でないので繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_反復の相手が3本なら繋がない()
        {
            var l_ほか = V_生成(C_脇の長さ, 5);

            V_確認_変わらない([.. Get_切り分けた配列群(), ("other", _反復[^C_重なり..] + l_ほか)], 0, _ゲノム, _反復 + l_ほか);
        }

        /// <summary>
        /// 手前の配列の末尾が、反復のほかの配列にも重なるなら繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_端がほかの配列にも重なれば繋がない()
        {
            var l_ほか = V_生成(C_脇の長さ, 5);

            V_確認_変わらない([.. Get_切り分けた配列群(), ("other", _反復[(C_重なり - 20)..C_重なり] + l_ほか)], 0, _ゲノム, l_ほか);
        }

        /// <summary>
        /// 反復に N があれば繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_反復にNがあれば繋がない()
        {
            var l_配列群 = Get_切り分けた配列群();
            l_配列群[1] = ("repeat", _反復[..300] + "N" + _反復[301..]);

            V_確認_変わらない(l_配列群, 0, _ゲノム);
        }

        /// <summary>
        /// 環状の配列は、間の配列とみなさない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_環状の配列は繋がない()
        {
            var l_配列群 = Get_切り分けた配列群();
            l_配列群[2] = ($"inner_{Consts.環状の目印}", l_配列群[2].A_配列);

            V_確認_変わらない(l_配列群, 0, _ゲノム);
        }

        /// <summary>
        /// 間の配列がほかの 3 倍深ければ、別の環 (プラスミド) か反復がまとまったものとみて繋がない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_間が深ければ繋がない()
        {
            V_確認_変わらない(Get_切り分けた配列群(), 1, _ゲノム, _間, _間);
        }

        /// <summary>
        /// 反復の 2 コピーが違えば、最初に違う塩基から最後に違う塩基までを両方のコピーで N にして繋ぎ、反復の配列は残す
        /// </summary>
        /// <param name="p_最初">最初に違う塩基の、反復の中の位置</param>
        /// <param name="p_最後">最後に違う塩基の、反復の中の位置</param>
        /// <param name="p_逆向き">反復を逆相補で渡すか</param>
        [Theory]
        [InlineData(300, 300, false)]
        [InlineData(250, 350, false)]
        [InlineData(250, 350, true)]
        public void 繋いだ配列群_コピーが違う区間はNにする(int p_最初, int p_最後, bool p_逆向き)
        {
            var l_違う反復 = p_最初 == p_最後 ? Get_変えた配列(_反復, p_最初) : Get_変えた配列(Get_変えた配列(_反復, p_最初), p_最後);
            var l_伏せた反復 = _反復[..p_最初] + new string('N', p_最後 - p_最初 + 1) + _反復[(p_最後 + 1)..];
            var l_配列群 = Get_切り分けた配列群();
            l_配列群[1] = ("repeat", p_逆向き ? Util.V_逆相補(_反復) : _反復);

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群(l_配列群, Get_索引(_左 + _反復 + _間 + l_違う反復 + _右), C_リード長, out var l_統計);

            Assert.Equal([("left", _左 + l_伏せた反復 + _間 + l_伏せた反復 + _右), l_配列群[1]], l_結果);
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 1), l_統計);
        }

        /// <summary>
        /// 違う塩基に続くリードが 4 分の 1 に満たなければ (40 本に対して 10 本)、コピーの違いとみなさない
        /// </summary>
        [Fact]
        public void 繋いだ配列群_違うリードが少なければNにしない()
        {
            var l_違う断片 = Get_変えた配列(_反復, 300)[180..360];

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群(Get_切り分けた配列群(), Get_索引(_ゲノム, l_違う断片), C_リード長, out var l_統計);

            Assert.Equal(("left", _ゲノム), Assert.Single(l_結果));
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 間がほかの配列より深くても、手前と先の繋ぐ側が同じだけ深ければ繋ぐ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_周りも同じだけ深ければ繋ぐ()
        {
            var l_ほか = V_生成(20 * C_脇の長さ, 9);

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群([.. Get_長い脇の配列群(), ("other", l_ほか)], Get_索引(_長い左 + _反復 + _間 + _反復 + _長い右, _長い左[^C_周りの長さ..] + _反復 + _間 + _反復 + _長い右[..C_周りの長さ], l_ほか), C_リード長, out var l_統計);

            Assert.Equal(2, l_結果.Count);
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 間が手前と先の繋ぐ側より深くても、全体の深さと同じなら繋ぐ (繋ぐ側だけが浅い)
        /// </summary>
        [Fact]
        public void 繋いだ配列群_繋ぐ側だけが浅ければ繋ぐ()
        {
            _ = RepeatLoopJoiner.Get_繋いだ配列群(Get_長い脇の配列群(), Get_索引(_長い左 + _反復 + _間 + _反復 + _長い右, _長い左[..^C_周りの長さ], _間, _長い右[C_周りの長さ..]), C_リード長, out var l_統計);

            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 間が全体と繋ぐ側の 3 分の 1 の深さなら、コピー数の少ないプラスミドとみて繋がない。周りの深さを見る長さより短ければ繋ぐ (反復の端 90 bp ずつを含む長さ)
        /// </summary>
        /// <param name="p_間の長さ">間の配列の長さ</param>
        /// <param name="p_浅い数">浅いので繋がないはずの反復の数</param>
        /// <param name="p_繋ぐ組数">繋ぐはずの端の組の数</param>
        [Theory]
        [InlineData(3000, 1, 0)]
        [InlineData(2999, 0, 2)]
        public void 繋いだ配列群_長い間が浅ければ繋がない(int p_間の長さ, int p_浅い数, int p_繋ぐ組数)
        {
            var l_間 = V_生成(p_間の長さ - (2 * C_重なり), 12);

            _ = RepeatLoopJoiner.Get_繋いだ配列群(Get_長い脇の配列群(l_間), Get_索引(_長い左 + _反復 + l_間 + _反復 + _長い右, _長い左, _長い左, _長い右, _長い右), C_リード長, out var l_統計);

            Assert.Equal((p_浅い数, p_繋ぐ組数), (l_統計.A_浅い数, l_統計.A_繋いだ組数));
        }

        /// <summary>
        /// 間が全体より浅くても、手前と先の繋ぐ側が同じだけ浅ければ繋ぐ
        /// </summary>
        [Fact]
        public void 繋いだ配列群_周りも同じだけ浅ければ繋ぐ()
        {
            var l_間 = V_生成(3 * C_脇の長さ, 12);
            var (l_左の奥, l_右の奥) = (_長い左[..^C_周りの長さ], _長い右[C_周りの長さ..]);

            _ = RepeatLoopJoiner.Get_繋いだ配列群(Get_長い脇の配列群(l_間), Get_索引(_長い左 + _反復 + l_間 + _反復 + _長い右, l_左の奥, l_左の奥, l_右の奥, l_右の奥), C_リード長, out var l_統計);

            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 間が手前と先の繋ぐ側より浅くても、全体の深さと同じなら繋ぐ (繋ぐ側だけが深い)
        /// </summary>
        [Fact]
        public void 繋いだ配列群_繋ぐ側だけが深ければ繋ぐ()
        {
            var l_間 = V_生成(3 * C_脇の長さ, 12);
            var (l_左の端, l_右の端) = (_長い左[^C_周りの長さ..], _長い右[..C_周りの長さ]);

            _ = RepeatLoopJoiner.Get_繋いだ配列群(Get_長い脇の配列群(l_間), Get_索引(_長い左 + _反復 + l_間 + _反復 + _長い右, l_左の端, l_左の端, l_右の端, l_右の端), C_リード長, out var l_統計);

            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(1, 0, 0, 2, 0), l_統計);
        }

        /// <summary>
        /// 輪が 2 つ続き、1 つ目の先が 2 つ目の手前なら、1 本に繋がる
        /// </summary>
        [Fact]
        public void 繋いだ配列群_続く2つの輪を1本に繋ぐ()
        {
            var (l_間2, l_右2, l_反復2) = (V_生成(C_脇の長さ, 6), V_生成(C_脇の長さ, 7), V_生成(700, 8));
            var l_ゲノム = _ゲノム + l_反復2 + l_間2 + l_反復2 + l_右2;
            var l_配列群 = Get_切り分けた配列群();
            l_配列群[3] = ("right", l_配列群[3].A_配列 + l_反復2[..C_重なり]);
            l_配列群.AddRange([("repeat2", l_反復2), ("inner2", l_反復2[^C_重なり..] + l_間2 + l_反復2[..C_重なり]), ("right2", l_反復2[^C_重なり..] + l_右2)]);

            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群(l_配列群, Get_索引(l_ゲノム), C_リード長, out var l_統計);

            Assert.Equal(("left", l_ゲノム), Assert.Single(l_結果));
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(2, 0, 0, 4, 0), l_統計);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 組も繋がず、配列が元のままであることを確かめる
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_深い数">深いので繋がなかったはずの反復の数</param>
        /// <param name="p_ゲノム群">リードで覆うゲノムの配列</param>
        private static void V_確認_変わらない(List<(string A_ID, string A_配列)> p_配列群, int p_深い数, params string[] p_ゲノム群)
        {
            var l_結果 = RepeatLoopJoiner.Get_繋いだ配列群(p_配列群, Get_索引(p_ゲノム群), C_リード長, out var l_統計);

            Assert.Equal(p_配列群, l_結果);
            Assert.Equal(new 両端が同じ反復の配列を繋いだ統計(0, p_深い数, 0, 0, 0), l_統計);
        }

        /// <summary>
        /// ゲノムを、反復とその前後の 4 本に切り分ける
        /// </summary>
        /// <param name="p_間">間の配列、null なら 1,500 bp のもの</param>
        /// <returns>左・反復・間・右の順の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_切り分けた配列群(string? p_間 = null)
        {
            return [("left", _左 + _反復[..C_重なり]), ("repeat", _反復), ("inner", _反復[^C_重なり..] + (p_間 ?? _間) + _反復[..C_重なり]), ("right", _反復[^C_重なり..] + _右)];
        }

        /// <summary>
        /// 左と右が長いゲノムを、反復とその前後の 4 本に切り分ける
        /// </summary>
        /// <param name="p_間">間の配列、null なら 1,500 bp のもの</param>
        /// <returns>左・反復・間・右の順の ID と配列</returns>
        private static List<(string A_ID, string A_配列)> Get_長い脇の配列群(string? p_間 = null)
        {
            return [("left", _長い左 + _反復[..C_重なり]), ("repeat", _反復), ("inner", _反復[^C_重なり..] + (p_間 ?? _間) + _反復[..C_重なり]), ("right", _反復[^C_重なり..] + _長い右)];
        }

        /// <summary>
        /// 1 塩基だけ変えた配列を作る
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_位置">変える位置</param>
        /// <returns>変えた配列 (A と C、G と T を入れ替える)</returns>
        private static string Get_変えた配列(string p_配列, int p_位置)
        {
            return p_配列[..p_位置] + "CATG"["ACGT".IndexOf(p_配列[p_位置])] + p_配列[(p_位置 + 1)..];
        }

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string V_生成(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        /// <summary>
        /// ゲノムを等間隔のリードで覆った索引を作る
        /// </summary>
        /// <param name="p_ゲノム群">ゲノムの配列</param>
        /// <returns>リードの索引</returns>
        private static ReadMinimizerIndex Get_索引(params string[] p_ゲノム群)
        {
            List<string> l_リード群 = [.. p_ゲノム群.SelectMany(static x => Enumerable.Range(0, ((x.Length - C_リード長) / C_リードのずれ) + 1).Select(l_番号 => x.Substring(l_番号 * C_リードのずれ, C_リード長)))];
            return ReadMinimizerIndex.V_構築(() => l_リード群);
        }

        #endregion
    }
}
