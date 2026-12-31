using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 残った N の列を、両脇のリードの道で埋める処理 (FlankReadPathFiller) の検証<br/>
    /// 乱数の G (1,000 bp) の 500〜560 を N 100 個に替えた配列を、G から切り出した 100 bp のリードで埋める
    /// </summary>
    public class FlankReadPathFillerTests
    {
        #region 定数

        /// <summary>
        /// 配列の ID
        /// </summary>
        private const string C_ID = "S1";

        /// <summary>
        /// 乱数のゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 1_000;

        /// <summary>
        /// ゲノムの乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 20_261_222;

        /// <summary>
        /// 隙間の始まり
        /// </summary>
        private const int C_隙間の始め = 500;

        /// <summary>
        /// 隙間の終わり (含まない)
        /// </summary>
        private const int C_隙間の終わり = 560;

        /// <summary>
        /// N の列の長さ
        /// </summary>
        private const int C_Nの数 = 100;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// 2 通りの配列で変える塩基の位置
        /// </summary>
        private const int C_変える位置 = 530;

        /// <summary>
        /// 隙間を 1 本だけで渡るリードの始まり
        /// </summary>
        private const int C_渡るリードの始め = 440;

        /// <summary>
        /// 隙間を 1 本だけで渡るリードの長さ
        /// </summary>
        private const int C_渡るリードの長さ = 160;

        /// <summary>
        /// 確かな塩基の品質
        /// </summary>
        private const byte C_高い品質 = 35;

        /// <summary>
        /// 確かでない塩基の品質
        /// </summary>
        private const byte C_低い品質 = 10;

        #endregion

        #region 内部変数

        /// <summary>
        /// 乱数のゲノム
        /// </summary>
        private readonly string _ゲノム;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// ゲノムを作り、スレッド数を決める
        /// </summary>
        public FlankReadPathFillerTests()
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 2 };
            var l_乱数 = new Random(C_ゲノムの種);
            this._ゲノム = string.Concat(Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 隙間を覆うリードが 1 本ずつしか無くても、品質が高ければ正しい配列で埋める
        /// </summary>
        [Fact]
        public void V_品質の高いリードなら1本でも埋める()
        {
            var l_結果 = Get_埋めた結果(this.Get_リード群(this._ゲノム, 1, C_高い品質), out var l_統計, out var l_残る列の数);
            Assert.Equal(this._ゲノム, l_結果);
            Assert.Equal(1, l_統計.A_埋めた数);
            Assert.Equal(new Dictionary<int, int> { [0] = 0 }, l_残る列の数[C_ID]);
        }

        /// <summary>
        /// 1 つの N の列に集まるリードが上限を超えたら、道があっても埋めない
        /// </summary>
        [Fact]
        public void V_集まるリードが上限を超えたら埋めない()
        {
            var l_リード群 = this.Get_リード群(this._ゲノム, 1, C_高い品質);
            var l_結果 = FlankReadPathFiller.Get_埋めた配列群([(C_ID, this.Get_隙間のある配列())], () => Enumerable.Repeat(l_リード群, FlankReadPathFiller.C_集めるリードの上限).SelectMany(static x => x).Take(FlankReadPathFiller.C_集めるリードの上限 * 2), out var l_統計, out _)[0].A_配列;
            Assert.Equal(this.Get_隙間のある配列(), l_結果);
            Assert.Equal((0, 0, 1), (l_統計.A_埋めた数, l_統計.A_確かな塩基だけの数, l_統計.A_道が多い数));
        }

        /// <summary>
        /// 出現数の下限を渡すと、品質によらず、下限の本数がそろった道だけで埋める
        /// </summary>
        /// <param name="p_本数">同じ所のリードの本数</param>
        /// <param name="p_品質">リードの品質</param>
        /// <param name="p_Is埋める">埋めるはずか</param>
        [Theory]
        [InlineData(1, C_高い品質, false)]
        [InlineData(2, C_高い品質, false)]
        [InlineData(3, C_低い品質, true)]
        public void V_出現数の下限を渡すと下限に届く道だけで埋める(int p_本数, byte p_品質, bool p_Is埋める)
        {
            var l_リード群 = this.Get_リード群(this._ゲノム, p_本数, p_品質);
            var l_結果 = FlankReadPathFiller.Get_埋めた配列群([(C_ID, this.Get_隙間のある配列())], () => l_リード群, out var l_統計, out _, 3)[0].A_配列;
            Assert.Equal(p_Is埋める ? this._ゲノム : this.Get_隙間のある配列(), l_結果);
            Assert.Equal((p_Is埋める ? 1 : 0, 0), (l_統計.A_埋めた数, l_統計.A_確かな塩基だけの数));
        }

        /// <summary>
        /// 品質の低いリードが 2 本ずつあれば道だけで埋め、道の途中に 1 本だけの k-mer があれば、塩基ごとの支えを見て埋める
        /// </summary>
        /// <param name="p_本数">同じ所のリードの本数 (50 bp ずれたリードとも重なるので、1 本でも塩基は 2 本が支える)</param>
        /// <param name="p_Is道だけ">道だけで埋めるはずか</param>
        [Theory]
        [InlineData(1, false)]
        [InlineData(2, true)]
        public void V_品質の低いリードは2本そろった塩基だけを書く(int p_本数, bool p_Is道だけ)
        {
            var l_結果 = Get_埋めた結果(this.Get_リード群(this._ゲノム, p_本数, C_低い品質), out var l_統計, out var l_残る列の数);
            Assert.Equal(this._ゲノム, l_結果);
            Assert.Equal((p_Is道だけ ? 1 : 0, p_Is道だけ ? 0 : 1), (l_統計.A_埋めた数, l_統計.A_確かな塩基だけの数));
            Assert.Equal(new Dictionary<int, int> { [0] = 0 }, l_残る列の数[C_ID]);
        }

        /// <summary>
        /// 品質の低いリード 1 本だけが渡る所は、長さを合わせて N にし、2 本以上が支える塩基だけを書く
        /// </summary>
        [Fact]
        public void V_1本だけが支える塩基はNにする()
        {
            var l_リード群 = this.Get_リード群(this._ゲノム, 2, C_高い品質).Where(x => !this.Is触れる(x.A_順, 510, 550)).Append(Get_ペア(this._ゲノム.Substring(C_渡るリードの始め, C_渡るリードの長さ), C_低い品質)).ToList();
            var l_結果 = Get_埋めた結果(l_リード群, out var l_統計, out var l_残る列の数);
            Assert.Equal(1, l_統計.A_確かな塩基だけの数);
            Assert.Equal(this._ゲノム.Length, l_結果.Length);
            for (var l_位置 = 0; l_位置 < l_結果.Length; l_位置++)
            {
                var l_支え = l_リード群.Count(x => this.Is触れる(x.A_順, l_位置, l_位置 + 1));
                Assert.Equal(l_位置 is >= C_隙間の始め and < C_隙間の終わり && l_支え < 2 ? 'N' : this._ゲノム[l_位置], l_結果[l_位置]);
            }

            Assert.Equal(new Dictionary<int, int> { [0] = 1 }, l_残る列の数[C_ID]);
        }

        /// <summary>
        /// 1 本ずつのリードが 1 塩基だけ違えば、その塩基だけを N にする
        /// </summary>
        [Fact]
        public void V_1本ずつのリードが違う塩基はNにする()
        {
            var l_リード群 = this.Get_リード群(this._ゲノム, 2, C_高い品質).Where(x => !this.Is触れる(x.A_順, 510, 550)).ToList();
            l_リード群.Add(Get_ペア(this._ゲノム.Substring(C_渡るリードの始め, C_渡るリードの長さ), C_低い品質));
            l_リード群.Add(Get_ペア(this.Get_1塩基変えたゲノム().Substring(C_渡るリードの始め, C_渡るリードの長さ), C_低い品質));
            var l_結果 = Get_埋めた結果(l_リード群, out var l_統計, out _);
            Assert.Equal(1, l_統計.A_確かな塩基だけの数);
            Assert.Equal(string.Concat(this._ゲノム.AsSpan(0, C_変える位置), "N", this._ゲノム.AsSpan(C_変える位置 + 1)), l_結果);
        }

        /// <summary>
        /// 間が k-mer より長い縦列反復なら、写しの数が決まらないので変えない
        /// </summary>
        [Fact]
        public void V_縦列反復の間は変えない()
        {
            var l_単位 = this._ゲノム.Substring(100, 40);
            var l_ゲノム = string.Concat(this._ゲノム.AsSpan(0, C_隙間の始め), string.Concat(Enumerable.Repeat(l_単位, 4)), this._ゲノム.AsSpan(C_隙間の終わり));
            var l_配列 = string.Concat(this._ゲノム.AsSpan(0, C_隙間の始め), new string('N', C_Nの数), this._ゲノム.AsSpan(C_隙間の終わり));
            Assert.Equal(l_配列, FlankReadPathFiller.Get_埋めた配列群([(C_ID, l_配列)], () => this.Get_リード群(l_ゲノム, 1, C_低い品質), out var l_統計, out _)[0].A_配列);
            Assert.Equal(0, l_統計.A_確かな塩基だけの数 + l_統計.A_埋めた数);
        }

        /// <summary>
        /// 長さが決まった列の手前と奥で、長さ不明の列の番号が正しくずれることを検証する
        /// </summary>
        [Fact]
        public void Get_変えた後の番号_残った列の数だけずれる()
        {
            Assert.Equal([3, 6], FlankReadPathFiller.Get_変えた後の番号(new HashSet<int> { 0, 2, 5 }, new Dictionary<int, int> { [0] = 0, [1] = 3, [3] = 1 }).Order());
        }

        /// <summary>
        /// 1 塩基だけ違う 2 通りの道があれば、共通の所を埋め、違う 1 塩基だけを N にする
        /// </summary>
        [Fact]
        public void V_道が2本なら共通の所だけを埋める()
        {
            var l_別の形 = this.Get_1塩基変えたゲノム();
            var l_結果 = Get_埋めた結果([.. this.Get_リード群(this._ゲノム, 2, C_高い品質), .. this.Get_リード群(l_別の形, 2, C_高い品質)], out var l_統計, out var l_残る列の数);
            Assert.Equal(string.Concat(this._ゲノム.AsSpan(0, C_変える位置), "N", this._ゲノム.AsSpan(C_変える位置 + 1)), l_結果);
            Assert.Equal(1, l_統計.A_一部を埋めた数);
            Assert.Equal(new Dictionary<int, int> { [0] = 1 }, l_残る列の数[C_ID]);
        }

        /// <summary>
        /// 隙間を覆うリードが無ければ、配列を変えない
        /// </summary>
        [Fact]
        public void V_道が無ければ変えない()
        {
            var l_リード群 = this.Get_リード群(this._ゲノム, 2, C_高い品質).Where(x => !x.A_順.Contains(this._ゲノム.Substring(C_変える位置 - 5, 10), StringComparison.Ordinal) && !Util.V_逆相補(x.A_順).Contains(this._ゲノム.Substring(C_変える位置 - 5, 10), StringComparison.Ordinal));
            Assert.Equal(this.Get_隙間のある配列(), Get_埋めた結果([.. l_リード群], out var l_統計, out _));
            Assert.Equal(1, l_統計.A_道が無い数);
        }

        /// <summary>
        /// 両脇の片が 20 bp 重なるときは、重なりを 1 回だけ残して畳む
        /// </summary>
        [Fact]
        public void V_重なる両脇を畳む()
        {
            var l_配列 = string.Concat(this._ゲノム.AsSpan(0, C_隙間の始め + 20), new string('N', C_Nの数), this._ゲノム.AsSpan(C_隙間の始め));
            var l_結果 = FlankReadPathFiller.Get_埋めた配列群([(C_ID, l_配列)], () => this.Get_リード群(this._ゲノム, 2, C_高い品質), out _, out _);
            Assert.Equal(this._ゲノム, l_結果[0].A_配列);
        }

        /// <summary>
        /// 片から隙間へ読み進んだリードの多くが、埋めた形と食い違えば埋めない
        /// </summary>
        [Fact]
        public void V_食い違うリードが多ければ埋めない()
        {
            var l_乱数 = new Random(C_ゲノムの種 + 1);
            var l_別の続き = string.Concat(Enumerable.Range(0, 40).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            var l_食い違うリード = string.Concat(this._ゲノム.AsSpan(C_隙間の始め - 60, 60), l_別の続き);
            var l_リード群 = this.Get_リード群(this._ゲノム, 1, C_高い品質).Concat(Enumerable.Repeat(Get_ペア(l_食い違うリード, C_高い品質), 50)).ToList();
            Assert.Equal(this.Get_隙間のある配列(), Get_埋めた結果(l_リード群, out var l_統計, out _));
            Assert.Equal(1, l_統計.A_食い違う数);
        }

        /// <summary>
        /// N の列が無ければ、リードを読まずに元の配列を返す
        /// </summary>
        [Fact]
        public void V_Nの列が無ければリードを読まない()
        {
            var l_結果 = FlankReadPathFiller.Get_埋めた配列群([(C_ID, this._ゲノム)], static () => throw new InvalidOperationException(), out var l_統計, out _);
            Assert.Equal(this._ゲノム, l_結果[0].A_配列);
            Assert.Equal(0, l_統計.A_対象数);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードが、ゲノムの区間に掛かるか
        /// </summary>
        /// <param name="p_リード">リードの配列 (どちらの向きでも)</param>
        /// <param name="p_始め">区間の始まり</param>
        /// <param name="p_終わり">区間の終わり (含まない)</param>
        /// <returns></returns>
        private bool Is触れる(string p_リード, int p_始め, int p_終わり)
        {
            var l_位置 = Math.Max(this._ゲノム.IndexOf(p_リード, StringComparison.Ordinal), this._ゲノム.IndexOf(Util.V_逆相補(p_リード), StringComparison.Ordinal));
            return l_位置 >= 0 && l_位置 < p_終わり && l_位置 + p_リード.Length > p_始め;
        }

        /// <summary>
        /// 隙間のある配列を 1 本だけ渡して埋めた結果
        /// </summary>
        /// <param name="p_リード群">リードの組</param>
        /// <param name="p_統計">結果の統計</param>
        /// <param name="p_残る列の数">長さが決まった列の番号と、残った N の列の数</param>
        /// <returns>埋めた後の配列</returns>
        private string Get_埋めた結果(List<(string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質)> p_リード群, out 両脇の道で埋めた統計 p_統計, out Dictionary<string, Dictionary<int, int>> p_残る列の数)
        {
            return FlankReadPathFiller.Get_埋めた配列群([(C_ID, this.Get_隙間のある配列())], () => p_リード群, out p_統計, out p_残る列の数)[0].A_配列;
        }

        /// <summary>
        /// ゲノムの隙間を N に替えた配列
        /// </summary>
        /// <returns>配列</returns>
        private string Get_隙間のある配列()
        {
            return string.Concat(this._ゲノム.AsSpan(0, C_隙間の始め), new string('N', C_Nの数), this._ゲノム.AsSpan(C_隙間の終わり));
        }

        /// <summary>
        /// 隙間の中の 1 塩基を変えたゲノム
        /// </summary>
        /// <returns>配列</returns>
        private string Get_1塩基変えたゲノム()
        {
            return string.Concat(this._ゲノム.AsSpan(0, C_変える位置), this._ゲノム[C_変える位置] == 'A' ? "C" : "A", this._ゲノム.AsSpan(C_変える位置 + 1));
        }

        /// <summary>
        /// 配列を 50 bp おきに切り出したリード (1 本おきに逆向き)
        /// </summary>
        /// <param name="p_配列">切り出す配列</param>
        /// <param name="p_本数">同じ所のリードの本数</param>
        /// <param name="p_品質">全部の塩基の品質</param>
        /// <returns>リードの組 (逆リードは空)</returns>
        private List<(string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質)> Get_リード群(string p_配列, int p_本数, byte p_品質)
        {
            return [.. Enumerable.Range(0, ((p_配列.Length - C_リード長) / 50) + 1).SelectMany(x => Enumerable.Range(0, p_本数).Select(_ => Get_ペア(x % 2 == 0 ? p_配列.Substring(x * 50, C_リード長) : Util.V_逆相補(p_配列.Substring(x * 50, C_リード長)), p_品質)))];
        }

        /// <summary>
        /// 逆リードの無いリードの組
        /// </summary>
        /// <param name="p_配列">リードの配列</param>
        /// <param name="p_品質">全部の塩基の品質</param>
        /// <returns>リードの組</returns>
        private static (string A_順, byte[] A_順の品質, string A_逆, byte[] A_逆の品質) Get_ペア(string p_配列, byte p_品質)
        {
            return (p_配列, [.. Enumerable.Repeat(p_品質, p_配列.Length)], string.Empty, []);
        }

        #endregion
    }
}
