using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// scaffold のギャップ (N の連続) を、de Bruijn グラフ上で両端を繋ぐ経路を探して実配列に置き換える処理の検証
    /// </summary>
    public class GapFillerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki gapfiller tests
        /// </summary>
        private const string C_項目_tsumiki_gapfiller_tests = "tsumiki_gapfiller_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 scaffolds off fasta
        /// </summary>
        private const string C_ファイル名_scaffolds_off_fasta = "scaffolds_off.fasta";

        /// <summary>
        /// ファイル名 scaffolds ambiguous fasta
        /// </summary>
        private const string C_ファイル名_scaffolds_ambiguous_fasta = "scaffolds_ambiguous.fasta";

        /// <summary>
        /// ファイル名 scaffolds weak fasta
        /// </summary>
        private const string C_ファイル名_scaffolds_weak_fasta = "scaffolds_weak.fasta";

        /// <summary>
        /// ファイル名 scaffolds unreachable fasta
        /// </summary>
        private const string C_ファイル名_scaffolds_unreachable_fasta = "scaffolds_unreachable.fasta";

        /// <summary>
        /// 長すぎるギャップを入れた scaffold のファイル名
        /// </summary>
        private const string C_ファイル名_scaffolds_too_long_fasta = "scaffolds_too_long.fasta";

        /// <summary>
        /// ファイル名 scaffolds nogap fasta
        /// </summary>
        private const string C_ファイル名_scaffolds_nogap_fasta = "scaffolds_nogap.fasta";

        /// <summary>
        /// 項目 SCAFFOLD1
        /// </summary>
        private const string C_項目_SCAFFOLD1 = "SCAFFOLD1";

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// ギャップ開始
        /// </summary>
        private const int C_ギャップ開始 = 80;

        /// <summary>
        /// ギャップ長
        /// </summary>
        private const int C_ギャップ長 = 40;

        /// <summary>
        /// 実際の欠損
        /// </summary>
        private const int C_実際の欠損 = 40;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public GapFillerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_gapfiller_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }
        }

        /// <summary>
        /// 唯一の経路がグラフ上にあれば真の配列に復元される
        /// </summary>
        [Fact]
        public void V_唯一経路の場合は真の配列に復元される()
        {
            var l_正解配列 = V_生成_ランダム配列(200, p_シード: 20_260_903);
            using var l_索引 = this.V_構築_索引(C_k長, l_正解配列);
            var l_ギャップ入り配列 = l_正解配列[..C_ギャップ開始] + new string('N', C_ギャップ長) + l_正解配列[(C_ギャップ開始 + C_ギャップ長)..];
            var l_パス = this.V_書き込み_scaffold(Consts.Scaffoldファイル名, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_総ギャップ数);
            Assert.Equal(1, l_統計.A_埋めたギャップ数);
            Assert.Equal(C_ギャップ長, l_統計.A_埋めた塩基数);
            Assert.Equal(l_正解配列, V_読み込み_単一配列(l_パス));
        }

        /// <summary>
        /// ギャップ長推定が多少ずれていてもマージンで埋まる
        /// </summary>
        [Fact]
        public void V_ギャップ長推定が多少ずれていてもマージンで埋まる()
        {
            var l_正解配列 = V_生成_ランダム配列(200, p_シード: 7);
            using var l_索引 = this.V_構築_索引(C_k長, l_正解配列);
            var l_ギャップ入り配列 = l_正解配列[..C_ギャップ開始] + new string('N', 30) + l_正解配列[(C_ギャップ開始 + C_実際の欠損)..];
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_off_fasta, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_埋めたギャップ数);
            Assert.Equal(l_正解配列, V_読み込み_単一配列(l_パス));
        }

        /// <summary>
        /// ギャップを埋める経路が複数ある場合、どれが正しいか決められない
        /// </summary>
        [Fact]
        public void V_経路が複数ある場合はNのまま残す()
        {
            var l_前半 = V_生成_ランダム配列(80, p_シード: 11);
            var l_後半 = V_生成_ランダム配列(80, p_シード: 12);
            var l_中間A = V_生成_ランダム配列(40, p_シード: 13);
            var l_中間B = V_生成_ランダム配列(40, p_シード: 14);
            using var l_索引 = this.V_構築_索引(C_k長, l_前半 + l_中間A + l_後半, l_前半 + l_中間B + l_後半);
            var l_ギャップ入り配列 = l_前半 + new string('N', 40) + l_後半;
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_ambiguous_fasta, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_総ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(1, l_統計.A_一意に定まらなかった数);
            Assert.Contains('N', V_読み込み_単一配列(l_パス));
        }

        /// <summary>
        /// 経路が一意に見つかっても、経路上の k-mer カバレッジが薄い (1 本のリード相当) 場合は採用しない
        /// </summary>
        [Fact]
        public void V_経路は一意でもカバレッジが薄いときは採用しない()
        {
            var l_正解配列 = V_生成_ランダム配列(200, p_シード: 55);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_バイト列 = l_正解配列.Select(Util.Get_塩基ID).ToArray();
            for (var l_バイト列の位置 = 0; l_バイト列の位置 + C_k長 <= l_バイト列.Length; l_バイト列の位置++)
            {
                var l_登録回数 = l_バイト列の位置 is >= 80 - C_k長 + 1 and < 120 ? 1 : 3;
                for (var l_繰り返し = 0; l_繰り返し < l_登録回数; l_繰り返し++)
                {
                    l_索引.V_登録(l_バイト列.AsSpan(l_バイト列の位置, C_k長));
                }
            }

            _ = l_索引.V_カットオフ(p_カットオフ: 1UL);
            var l_ギャップ入り配列 = l_正解配列[..C_ギャップ開始] + new string('N', C_ギャップ長) + l_正解配列[(C_ギャップ開始 + C_ギャップ長)..];
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_weak_fasta, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_総ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(0, l_統計.A_到達できなかった数);
            Assert.Equal(1, l_統計.A_支持が薄い数);
            Assert.Contains('N', V_読み込み_単一配列(l_パス));
        }

        /// <summary>
        /// 埋める長さの上限を超えるギャップは探さず、繋ぐ経路が無かった数には入れない
        /// </summary>
        [Fact]
        public void V_長すぎるギャップは探さなかった数に入れる()
        {
            var l_左 = V_生成_ランダム配列(80, p_シード: 23);
            var l_右 = V_生成_ランダム配列(80, p_シード: 24);
            using var l_索引 = this.V_構築_索引(C_k長, l_左, l_右);
            var l_ギャップ入り配列 = l_左 + new string('N', Consts.ギャップ充填のギャップ長上限 + 1) + l_右;
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_too_long_fasta, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_総ギャップ数);
            Assert.Equal(0, l_統計.A_到達できなかった数);
            Assert.Equal(1, l_統計.A_探さなかった数);
        }

        /// <summary>
        /// 両端を繋ぐ経路がグラフ上に存在しない (本当に配列が無い) 場合は、当然埋められない
        /// </summary>
        [Fact]
        public void V_経路が存在しない場合はNのまま残す()
        {
            var l_左 = V_生成_ランダム配列(80, p_シード: 21);
            var l_右 = V_生成_ランダム配列(80, p_シード: 22);
            using var l_索引 = this.V_構築_索引(C_k長, l_左, l_右);
            var l_ギャップ入り配列 = l_左 + new string('N', 40) + l_右;
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_unreachable_fasta, l_ギャップ入り配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(1, l_統計.A_総ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(1, l_統計.A_到達できなかった数);
            Assert.Contains('N', V_読み込み_単一配列(l_パス));
        }

        /// <summary>
        /// ギャップが無ければ配列はそのまま保たれる
        /// </summary>
        [Fact]
        public void V_ギャップが無ければ配列はそのまま()
        {
            var l_正解配列 = V_生成_ランダム配列(150, p_シード: 31);
            using var l_索引 = this.V_構築_索引(C_k長, l_正解配列);
            var l_パス = this.V_書き込み_scaffold(C_ファイル名_scaffolds_nogap_fasta, l_正解配列);
            var l_統計 = GapFiller.V_充填_ギャップ(l_パス, l_索引, C_k長);
            Assert.Equal(0, l_統計.A_総ギャップ数);
            Assert.Equal(l_正解配列, V_読み込み_単一配列(l_パス));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string V_生成_ランダム配列(int p_長さ, int p_シード)
        {
            var l_乱数 = new Random(p_シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 与えた配列から信頼できる k-mer 集合を組み立てる
        /// </summary>
        /// <param name="p_kmer長">k 長</param>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex V_構築_索引(int p_kmer長, params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_kmer長,
                A_スレッド数 = 1
            };
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_バイト列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_kmer長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    for (var l_繰り返し = 0; l_繰り返し < 3; l_繰り返し++)
                    {
                        l_索引.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_kmer長));
                    }
                }
            }

            _ = l_索引.V_カットオフ(p_カットオフ: 2UL);
            return l_索引;
        }

        /// <summary>
        /// scaffold を FASTA として書き出す
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_配列">書き出す配列</param>
        /// <returns>書き出したパス</returns>
        private string V_書き込み_scaffold(string p_名前, string p_配列)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_名前);
            using (var l_ライター = new FastaWriter(l_パス))
            {
                l_ライター.V_書き込み(C_項目_SCAFFOLD1, p_配列);
            }

            return l_パス;
        }

        /// <summary>
        /// FASTA から 1 本だけの配列を読み込む
        /// </summary>
        /// <param name="p_パス">読み込むパス</param>
        /// <returns>読み込んだ配列</returns>
        private static string V_読み込み_単一配列(string p_パス)
        {
            using var l_リーダー = new FastaReader(p_パス);
            Assert.True(l_リーダー.Has続き());
            return l_リーダー.Get_次の配列().A_配列;
        }

        #endregion
    }
}
