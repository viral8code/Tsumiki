using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// k の間で環を突き合わせる処理の検証
    /// </summary>
    public class CircleReconcilerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの接頭辞
        /// </summary>
        private const string C_接頭辞 = "tsumiki_false_circle_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 環の配列 ID
        /// </summary>
        private const string C_環のID = "SCAFFOLD2_circular";

        /// <summary>
        /// 線状の配列 ID
        /// </summary>
        private const string C_線状のID = "SCAFFOLD1";

        /// <summary>
        /// 環の k
        /// </summary>
        private const int C_環のk長 = 43;

        /// <summary>
        /// 環より大きい k
        /// </summary>
        private const int C_大きいk長 = 93;

        #endregion

        #region メンバ変数

        /// <summary>
        /// 一時ディレクトリ
        /// </summary>
        private readonly string _一時ディレクトリ = Directory.CreateDirectory(Path.Combine(Path.GetTempPath(), C_接頭辞 + Guid.NewGuid().ToString(C_GUID書式))).FullName;

        /// <summary>
        /// 環の配列
        /// </summary>
        private readonly string _環 = Get_乱数配列(2000, 1);

        /// <summary>
        /// 環の手前に続く配列
        /// </summary>
        private readonly string _手前 = Get_乱数配列(1500, 2);

        /// <summary>
        /// 環の後ろに続く配列
        /// </summary>
        private readonly string _後ろ = Get_乱数配列(1500, 3);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 大きい k が、環の途中から始まって 1 周し、両側に続きを持つ 1 本で通っていれば、偽の環とする
        /// </summary>
        [Fact]
        public void Get_偽の環_大きいkが両側に続きを持って通る環を返す()
        {
            Assert.Equal([(C_環のk長, C_環のID)], Get_結果(C_大きいk長, this._手前 + this._環[700..] + this._環[..800] + this._後ろ));
        }

        /// <summary>
        /// 小さい k だけが線状に通っている環、片側に続きが無い環、継ぎ目に未確認の印がある環、何周も続くだけの環は残す
        /// </summary>
        [Fact]
        public void Get_偽の環_裏付けの足りない環は返さない()
        {
            var l_通る配列 = this._手前 + this._環 + this._環[..100] + this._後ろ;
            Assert.Empty(Get_結果(C_環のk長 - 14, l_通る配列));
            Assert.Empty(Get_結果(C_大きいk長, l_通る配列[..^this._後ろ.Length]));
            Assert.Empty(Get_結果(C_大きいk長, this._手前 + Consts.未確認の繋ぎ目 + this._環 + this._後ろ));
            Assert.Empty(Get_結果(C_大きいk長, this._環 + this._環 + this._環));
            Assert.Empty(Get_結果(C_大きいk長, this._手前 + this._環[..1500] + this._後ろ));
        }

        /// <summary>
        /// 途中の k が線状に通していても、さらに大きい k が同じ環に閉じていれば残す
        /// </summary>
        [Fact]
        public void Get_偽の環_さらに大きいkも閉じた環は返さない()
        {
            Assert.Empty(CircleReconciler.Get_偽の環(
            [
                (C_環のk長, [(C_環のID, this._環)]),
                (C_大きいk長, [(C_線状のID, this._手前 + this._環 + this._後ろ)]),
                (C_大きいk長 + 42, [(C_環のID, this._環[300..] + this._環[..300])]),
            ]));
        }

        /// <summary>
        /// 偽の環を外した FASTA を指す結果に置き換え、ほかの配列は残す
        /// </summary>
        [Fact]
        public void Get_環をそろえた結果_環だけを外して書き出す()
        {
            var l_小さいk = this.Get_実行結果(C_環のk長, (C_線状のID, this._手前), (C_環のID, this._環));
            var l_大きいk = this.Get_実行結果(C_大きいk長, (C_線状のID, this._手前 + this._環 + this._後ろ));
            var l_結果 = CircleReconciler.Get_環をそろえた結果([l_小さいk, l_大きいk], this._一時ディレクトリ, () => null, 0, []);
            Assert.Equal([(C_線状のID, this._手前)], FastaReader.Get_全エントリ(l_結果[0].A_最終パス));
            Assert.Equal([this._手前], FastaReader.Get_全エントリ(l_結果[0].A_contigパス).Select(x => x.A_配列));
            Assert.Same(l_大きいk, l_結果[1]);
        }

        /// <summary>
        /// ほかの k に環の断片だけがあれば環を写して断片を外し、断片が足りない、環の外へ続く、長すぎるときは写さない
        /// </summary>
        [Fact]
        public void Get_写す環_断片だけで覆える環を写す()
        {
            var l_断片群 = new[] { this._環[..1200], this._環[1100..] + this._環[..40] };
            var (l_k長, l_環, l_外すID群) = Assert.Single(this.Get_写す環(l_断片群));
            Assert.Equal((C_大きいk長, (Consts.補完配列の接頭辞 + C_環のk長 + "_" + C_環のID, this._環)), (l_k長, l_環));
            Assert.Equal(["S1", "S2"], l_外すID群);
            Assert.Empty(this.Get_写す環(l_断片群[0]));
            Assert.Empty(this.Get_写す環(l_断片群[0], l_断片群[1] + this._後ろ));
            Assert.Empty(this.Get_写す環(this._環 + this._環));
            Assert.Empty(CircleReconciler.Get_写す環([(C_環のk長, [(C_環のID, this._環)]), (C_大きいk長, [(C_環のID, this._環[300..] + this._環[..300])])]));
        }

        /// <summary>
        /// 写した環は、断片の代わりに最後へ書き出す
        /// </summary>
        [Fact]
        public void Get_環をそろえた結果_断片を環に置き換える()
        {
            var l_小さいk = this.Get_実行結果(C_環のk長, (C_環のID, this._環));
            var l_大きいk = this.Get_実行結果(C_大きいk長, ("S1", this._環[900..]), (C_線状のID, this._手前), ("S2", this._環[..1000]));
            var l_結果 = CircleReconciler.Get_環をそろえた結果([l_小さいk, l_大きいk], this._一時ディレクトリ, () => null, 0, []);
            Assert.Same(l_小さいk, l_結果[0]);
            Assert.Equal([this._手前, this._環], FastaReader.Get_全エントリ(l_結果[1].A_最終パス).Select(x => x.A_配列));
        }

        /// <summary>
        /// 一時ディレクトリを消す
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._一時ディレクトリ, true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 環のある k と、線状の配列のある k の 2 つで、偽の環を返す
        /// </summary>
        /// <param name="p_k長">線状の配列の k</param>
        /// <param name="p_配列">線状の配列</param>
        /// <returns>偽の環</returns>
        private IEnumerable<(int A_k長, string A_ID)> Get_結果(int p_k長, string p_配列)
        {
            return CircleReconciler.Get_偽の環([(C_環のk長, [(C_環のID, this._環)]), (p_k長, [(C_線状のID, p_配列)])]);
        }

        /// <summary>
        /// 環のある k と、線状の配列だけの大きい k の 2 つで、写す環を返す
        /// </summary>
        /// <param name="p_配列群">大きい k の線状の配列</param>
        /// <returns>写す環</returns>
        private List<(int A_k長, (string A_ID, string A_配列) A_環, List<string> A_断片ID群)> Get_写す環(params string[] p_配列群)
        {
            return CircleReconciler.Get_写す環([(C_環のk長, [(C_環のID, this._環)]), (C_大きいk長, [.. p_配列群.Select((x, i) => ($"S{i + 1}", x)), (C_線状のID, this._手前)])]);
        }

        /// <summary>
        /// 配列を書き出し、その FASTA を指す実行結果を返す
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">配列</param>
        /// <returns>実行結果</returns>
        private アセンブリ実行結果 Get_実行結果(int p_k長, params (string A_ID, string A_配列)[] p_配列群)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, $"{p_k長}.fasta");
            using (var l_書き込み = new FastaWriter(l_パス))
            {
                foreach (var (l_ID, l_配列) in p_配列群)
                {
                    l_書き込み.V_書き込み(l_ID, l_配列);
                }
            }

            return new アセンブリ実行結果(p_k長, l_パス, l_パス, l_パス, 3UL, 20D);
        }

        /// <summary>
        /// 種を決めた乱数の塩基配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Create(p_長さ, l_乱数, static (x, y) =>
            {
                for (var l_xの位置 = 0; l_xの位置 < x.Length; l_xの位置++)
                {
                    x[l_xの位置] = Consts.塩基文字[y.Next(Consts.塩基文字.Length)];
                }
            });
        }

        #endregion
    }
}
