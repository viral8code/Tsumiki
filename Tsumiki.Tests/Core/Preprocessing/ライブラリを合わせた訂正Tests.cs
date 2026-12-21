using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 全部のライブラリで作った 1 つのスペクトルで、浅いライブラリも訂正できることの確認
    /// </summary>
    public class ライブラリを合わせた訂正Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_ec_pooled_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 深いペアの順リードのファイル名
        /// </summary>
        private const string C_ファイル名_深い1 = "deep.1.fq";

        /// <summary>
        /// 深いペアの逆リードのファイル名
        /// </summary>
        private const string C_ファイル名_深い2 = "deep.2.fq";

        /// <summary>
        /// 浅いシングルのファイル名
        /// </summary>
        private const string C_ファイル名_浅い = "shallow.fq";

        /// <summary>
        /// 訂正した深いペアの順リードのファイル名
        /// </summary>
        private const string C_ファイル名_訂正済み深い1 = "corrected.deep.1.fq";

        /// <summary>
        /// 訂正した深いペアの逆リードのファイル名
        /// </summary>
        private const string C_ファイル名_訂正済み深い2 = "corrected.deep.2.fq";

        /// <summary>
        /// 合わせて訂正した浅いシングルのファイル名
        /// </summary>
        private const string C_ファイル名_合わせて訂正 = "corrected.shallow.pooled.fq";

        /// <summary>
        /// 単独で訂正した浅いシングルのファイル名
        /// </summary>
        private const string C_ファイル名_単独で訂正 = "corrected.shallow.alone.fq";

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 20_000;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// 断片の長さ
        /// </summary>
        private const int C_断片長 = 300;

        /// <summary>
        /// 1 塩基あたりの置換の誤りの率
        /// </summary>
        private const double C_誤り率 = 0.005D;

        /// <summary>
        /// 誤り訂正の k
        /// </summary>
        private const int C_訂正のk長 = 31;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリ
        /// </summary>
        private readonly string _一時ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public ライブラリを合わせた訂正Tests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_一時ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._一時ディレクトリ))
            {
                Directory.Delete(this._一時ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 深さ 1x のシングルのライブラリは、単独のスペクトルではほとんど直らず、深さ 40x のペアと合わせたスペクトルなら 9 割より多く直る
        /// </summary>
        [Fact]
        public void V_訂正_ライブラリ群_浅いライブラリも深いライブラリと合わせたスペクトルで直る()
        {
            var l_乱数 = new Random(20261217);
            var l_ゲノム = new string([.. Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_深い1 = this.Get_パス(C_ファイル名_深い1);
            var l_深い2 = this.Get_パス(C_ファイル名_深い2);
            var l_浅い = this.Get_パス(C_ファイル名_浅い);
            _ = V_書く_ペア(l_乱数, l_ゲノム, 4_000, l_深い1, l_深い2);
            var l_浅いの正解 = V_書く_シングル(l_乱数, l_ゲノム, 200, l_浅い);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_訂正のk長,
                A_エラー訂正k長 = C_訂正のk長,
                A_kmerカットオフ = 2UL,
                A_スレッド数 = 4
            };
            var l_オフセット = ConfigurationManager.A_実行時引数.A_Phredオフセット;
            _ = ErrorCorrector.V_訂正_ライブラリ群([(l_深い1, l_深い2, l_オフセット, this.Get_パス(C_ファイル名_訂正済み深い1), this.Get_パス(C_ファイル名_訂正済み深い2)), (l_浅い, null, l_オフセット, this.Get_パス(C_ファイル名_合わせて訂正), null)], this._一時ディレクトリ);
            _ = ErrorCorrector.V_訂正_リードファイル(l_浅い, null, this._一時ディレクトリ, this.Get_パス(C_ファイル名_単独で訂正), null, l_オフセット);
            var (l_誤り数, l_合わせて直った数) = Get_直った誤りの数(this.Get_パス(C_ファイル名_合わせて訂正), l_浅いの正解, l_浅い);
            var (_, l_単独で直った数) = Get_直った誤りの数(this.Get_パス(C_ファイル名_単独で訂正), l_浅いの正解, l_浅い);
            Console.WriteLine($"誤り {l_誤り数}、合わせて直った {l_合わせて直った数}、単独で直った {l_単独で直った数}");
            Assert.True(l_誤り数 > 50, $"誤り {l_誤り数}");
            Assert.True(l_合わせて直った数 > 0.9D * l_誤り数, $"合わせて {l_合わせて直った数} / {l_誤り数}");
            Assert.True(l_単独で直った数 < 0.5D * l_誤り数, $"単独で {l_単独で直った数} / {l_誤り数}");
        }

        /// <summary>
        /// 深さ 2x のリードはカットオフが決まらない。カットオフを指定していなければリードを 1 塩基も変えず、指定していれば今までどおり訂正する
        /// </summary>
        /// <param name="p_Is明示指定">カットオフを指定するか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_訂正_カットオフが決まらない浅いデータはリードを変えない(bool p_Is明示指定)
        {
            var l_乱数 = new Random(20261222);
            var l_ゲノム = new string([.. Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_浅い = this.Get_パス(C_ファイル名_浅い);
            _ = V_書く_シングル(l_乱数, l_ゲノム, 400, l_浅い);
            var l_設定 = new Parameters
            {
                A_k長 = C_訂正のk長,
                A_エラー訂正k長 = C_訂正のk長,
                A_スレッド数 = 4
            };
            if (p_Is明示指定)
            {
                l_設定.A_kmerカットオフ = 2UL;
            }

            ConfigurationManager.A_実行時引数 = l_設定;
            var l_訂正済み = this.Get_パス(C_ファイル名_単独で訂正);
            Assert.Null(ErrorCorrector.V_訂正_リードファイル(l_浅い, null, this._一時ディレクトリ, l_訂正済み, null, l_設定.A_Phredオフセット));
            Assert.Null(ConfigurationManager.A_スペクトルモデル);
            Assert.Equal(!p_Is明示指定, File.ReadLines(l_浅い).SequenceEqual(File.ReadLines(l_訂正済み)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 一時ディレクトリの中のパス
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <returns>パス</returns>
        private string Get_パス(string p_名前)
        {
            return Path.Combine(this._一時ディレクトリ, p_名前);
        }

        /// <summary>
        /// ゲノムから一様に断片を取り、両端を誤り入りのペアとして書く
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_ペア数">ペアの数</param>
        /// <param name="p_順のパス">順リードの書き先</param>
        /// <param name="p_逆のパス">逆リードの書き先</param>
        /// <returns>入れた誤りの数</returns>
        private static int V_書く_ペア(Random p_乱数, string p_ゲノム, int p_ペア数, string p_順のパス, string p_逆のパス)
        {
            using var l_順 = new StreamWriter(p_順のパス);
            using var l_逆 = new StreamWriter(p_逆のパス);
            var l_誤り数 = 0;
            for (var l_ペア = 0; l_ペア < p_ペア数; l_ペア++)
            {
                var l_断片 = p_ゲノム.Substring(p_乱数.Next(p_ゲノム.Length - C_断片長 + 1), C_断片長);
                l_誤り数 += V_書く_リード(p_乱数, l_順, $"d{l_ペア}/1", l_断片[..C_リード長]);
                l_誤り数 += V_書く_リード(p_乱数, l_逆, $"d{l_ペア}/2", Util.V_逆相補(l_断片[^C_リード長..]));
            }

            return l_誤り数;
        }

        /// <summary>
        /// ゲノムから一様に誤り入りのシングルのリードを書き、リードごとの正しい配列を返す
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_本数">リードの数</param>
        /// <param name="p_パス">書き先</param>
        /// <returns>リードごとの正しい配列 (書いた順)</returns>
        private static List<string> V_書く_シングル(Random p_乱数, string p_ゲノム, int p_本数, string p_パス)
        {
            using var l_書き先 = new StreamWriter(p_パス);
            List<string> l_正解 = [];
            for (var l_本数の番号 = 0; l_本数の番号 < p_本数; l_本数の番号++)
            {
                var l_真の配列 = p_ゲノム.Substring(p_乱数.Next(p_ゲノム.Length - C_リード長 + 1), C_リード長);
                _ = V_書く_リード(p_乱数, l_書き先, $"s{l_本数の番号}", l_真の配列);
                l_正解.Add(l_真の配列);
            }

            return l_正解;
        }

        /// <summary>
        /// 正しい配列に置換の誤りを入れて 1 本書く
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_書き先">書き先</param>
        /// <param name="p_ID">リード ID</param>
        /// <param name="p_真の配列">正しい配列</param>
        /// <returns>入れた誤りの数</returns>
        private static int V_書く_リード(Random p_乱数, StreamWriter p_書き先, string p_ID, string p_真の配列)
        {
            var l_文字 = p_真の配列.ToCharArray();
            var l_誤り数 = 0;
            for (var l_位置 = 0; l_位置 < l_文字.Length; l_位置++)
            {
                if (p_乱数.NextDouble() < C_誤り率)
                {
                    l_文字[l_位置] = Consts.塩基文字[(Consts.塩基文字.IndexOf(l_文字[l_位置]) + 1 + p_乱数.Next(3)) % 4];
                    l_誤り数++;
                }
            }

            p_書き先.Write($"@{p_ID}\n{new string(l_文字)}\n+\n{new string('I', l_文字.Length)}\n");
            return l_誤り数;
        }

        /// <summary>
        /// 訂正したリードを正しい配列と比べ、入れた誤りの数と、正しい塩基に戻った数を返す
        /// </summary>
        /// <param name="p_訂正済みのパス">訂正したリード</param>
        /// <param name="p_正解">リードごとの正しい配列 (書いた順)</param>
        /// <param name="p_元のパス">訂正する前のリード</param>
        /// <returns>入れた誤りの数と、正しい塩基に戻った数</returns>
        private static (int A_誤り数, int A_直った数) Get_直った誤りの数(string p_訂正済みのパス, List<string> p_正解, string p_元のパス)
        {
            var l_訂正済み = File.ReadLines(p_訂正済みのパス).Where((_, i) => i % 4 == 1).ToList();
            var l_元 = File.ReadLines(p_元のパス).Where((_, i) => i % 4 == 1).ToList();
            Assert.Equal(p_正解.Count, l_訂正済み.Count);
            var l_誤り数 = 0;
            var l_直った数 = 0;
            for (var l_正解の番号 = 0; l_正解の番号 < p_正解.Count; l_正解の番号++)
            {
                for (var l_インデックス = 0; l_インデックス < p_正解[l_正解の番号].Length; l_インデックス++)
                {
                    if (l_元[l_正解の番号][l_インデックス] != p_正解[l_正解の番号][l_インデックス])
                    {
                        l_誤り数++;
                        l_直った数 += l_訂正済み[l_正解の番号][l_インデックス] == p_正解[l_正解の番号][l_インデックス] ? 1 : 0;
                    }
                }
            }

            return (l_誤り数, l_直った数);
        }

        #endregion
    }
}
