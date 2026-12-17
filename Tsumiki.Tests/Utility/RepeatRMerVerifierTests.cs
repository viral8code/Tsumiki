using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 短い反復解決の拒否権 (-rv) が使う r-mer 検証器そのものの検証
    /// </summary>
    public class RepeatRMerVerifierTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki rmer tests
        /// </summary>
        private const string C_項目_tsumiki_rmer_tests = "tsumiki_rmer_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 reads fq
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// 項目 A
        /// </summary>
        private const string C_項目_A = "A";

        /// <summary>
        /// 項目 G
        /// </summary>
        private const string C_項目_G = "G";

        /// <summary>
        /// ファイル名 cross fq
        /// </summary>
        private const string C_ファイル名_cross_fq = "cross.fq";

        /// <summary>
        /// ファイル名 internal only fq
        /// </summary>
        private const string C_ファイル名_internal_only_fq = "internal_only.fq";

        /// <summary>
        /// ファイル名 one side fq
        /// </summary>
        private const string C_ファイル名_one_side_fq = "one_side.fq";

        /// <summary>
        /// ファイル名 both sides fq
        /// </summary>
        private const string C_ファイル名_both_sides_fq = "both_sides.fq";

        /// <summary>
        /// ファイル名 rc fq
        /// </summary>
        private const string C_ファイル名_rc_fq = "rc.fq";

        /// <summary>
        /// ファイル名 does not exist fq
        /// </summary>
        private const string C_ファイル名_does_not_exist_fq = "does_not_exist.fq";

        /// <summary>
        /// ファイル名 long cross fq
        /// </summary>
        private const string C_ファイル名_long_cross_fq = "long_cross.fq";

        /// <summary>
        /// ファイル名 long apart fq
        /// </summary>
        private const string C_ファイル名_long_apart_fq = "long_apart.fq";

        /// <summary>
        /// ファイル名 wide cross fq
        /// </summary>
        private const string C_ファイル名_wide_cross_fq = "wide_cross.fq";

        /// <summary>
        /// ファイル名 wide apart fq
        /// </summary>
        private const string C_ファイル名_wide_apart_fq = "wide_apart.fq";

        /// <summary>
        /// ファイル名 wide ambiguous fq
        /// </summary>
        private const string C_ファイル名_wide_ambiguous_fq = "wide_ambiguous.fq";

        /// <summary>
        /// ファイル名 limited fq
        /// </summary>
        private const string C_ファイル名_limited_fq = "limited.fq";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// この検証で使う r-mer 長
        /// </summary>
        private const int C_r長 = 18;

        /// <summary>
        /// アセンブリ側の k (=head/repeat/tail が共有する重なりの長さ+1)
        /// </summary>
        private const int C_アセンブリk長 = 8;

        /// <summary>
        /// 反復の手前にある配列
        /// </summary>
        private const string C_反復前配列 = "ACAGTTCGCGAGCCCTCCGTC";

        /// <summary>
        /// 手前と先に挟まれた反復配列
        /// </summary>
        private const string C_反復配列 = "CTCCGTCAGCTTGTTTGGAGCAGA";

        /// <summary>
        /// 反復の先にある配列
        /// </summary>
        private const string C_反復後配列 = "GAGCAGAGTCGTTCTGCGAGG";

        /// <summary>
        /// 反復配列と接合しない無関係な配列
        /// </summary>
        private const string C_無関係な後続配列 = "TTTTTTTTTTTTTTTTTTTTT";

        /// <summary>
        /// 2bitを超えるR
        /// </summary>
        private const int C_2bitを超えるR = 40;

        /// <summary>
        /// 長いR
        /// </summary>
        private const int C_長いR = 140;

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public RepeatRMerVerifierTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_rmer_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_アセンブリk長,
                A_スレッド数 = 1
            };
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードで観測されていない r-mer が続く範囲だけを拾う
        /// </summary>
        [Fact]
        public void V_収集_未観測の連続範囲_連続が下限に届いた範囲だけ拾う()
        {
            var l_リード = C_反復前配列 + C_反復配列[(C_アセンブリk長 - 1)..] + C_反復後配列[(C_アセンブリk長 - 1)..];
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_reads_fq);
            File.WriteAllText(l_パス, $"@r1\n{l_リード}\n+\n{new string('I', l_リード.Length)}\n");
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            List<(int A_開始, int A_終了)> l_観測済み = [];
            l_検証器.V_収集_未観測の連続範囲(l_リード, p_連続の下限: 3, l_観測済み);
            Assert.Empty(l_観測済み);
            var l_未観測 = new string('G', C_r長 + 4);
            List<(int A_開始, int A_終了)> l_届く = [];
            l_検証器.V_収集_未観測の連続範囲(l_未観測, p_連続の下限: 3, l_届く);
            var l_範囲 = Assert.Single(l_届く);
            Assert.Equal(0, l_範囲.A_開始);
            Assert.Equal(l_未観測.Length - C_r長, l_範囲.A_終了);
            List<(int A_開始, int A_終了)> l_届かない = [];
            l_検証器.V_収集_未観測の連続範囲(l_未観測, p_連続の下限: 99, l_届かない);
            Assert.Empty(l_届かない);
        }

        /// <summary>
        /// パック幅の境界でも全塩基を保持し、逆相補を同一視する
        /// </summary>
        /// <param name="p_長さ">検査する窓の長さ</param>
        [Theory]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(128)]
        public void V_厳密キー_全塩基を区別(int p_長さ)
        {
            var l_配列 = C_項目_A + new string('C', p_長さ - 2) + C_項目_G;
            var l_キー = RepeatRMerVerifier.Get_正準値(l_配列);
            Assert.Equal(l_キー, RepeatRMerVerifier.Get_正準値(Util.V_逆相補(l_配列)));
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_変更 = l_配列.ToCharArray();
                l_変更[l_位置] = 'T';
                Assert.NotEqual(l_キー, RepeatRMerVerifier.Get_正準値(l_変更));
            }
        }

        /// <summary>
        /// 129 以上は 2 語のパックに収まらないため、キーの担当が KmerKey へ移ること
        /// </summary>
        /// <param name="p_長さ">検査する窓の長さ</param>
        [Theory]
        [InlineData(129)]
        [InlineData(160)]
        public void V_厳密キー_2語に収まらない長さはKmerKeyが担う(int p_長さ)
        {
            var l_配列 = C_項目_A + new string('C', p_長さ - 2) + C_項目_G;
            _ = Assert.Throws<ArgumentOutOfRangeException>(() => RepeatRMerVerifier.Get_正準値(l_配列));
            var l_キー = new KmerKey(l_配列.AsSpan()).Get_正規形();
            Assert.Equal(l_キー, new KmerKey(Util.V_逆相補(l_配列).AsSpan()).Get_正規形());
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_変更 = l_配列.ToCharArray();
                l_変更[l_位置] = 'T';
                Assert.NotEqual(l_キー, new KmerKey(l_変更.AsSpan()).Get_正規形());
            }
        }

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
        /// 両方の接合点を実際に跨ぐリードがあれば、支持数は正になる
        /// </summary>
        [Fact]
        public void V_両方の接合点を実際に跨ぐリードがあれば支持数は正になる()
        {
            var l_経路 = C_反復前配列 + C_反復配列[(C_アセンブリk長 - 1)..] + C_反復後配列[(C_アセンブリk長 - 1)..];
            var l_パス = this.V_書き込み_fastq(C_ファイル名_cross_fq, V_生成_スライドリード(l_経路, 25));
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            var l_支持 = l_検証器.Get_接合点の支持数(C_反復前配列, C_反復配列, C_反復後配列);
            Assert.True(l_支持 >= Consts.r_mer接合点支持の閾値の既定値, $"expected support ({l_支持}) to reach the default threshold when reads truly cross the junctions");
            Assert.True(l_検証器.Has接合点支持(C_反復前配列, C_反復配列, C_反復後配列, Consts.r_mer接合点支持の閾値の既定値));
        }

        /// <summary>
        /// どちらの接合点も跨がないリードだけでは、支持が既定の閾値に届かないこと
        /// </summary>
        [Fact]
        public void V_どちらの接合点も跨がないリードだけでは支持が閾値に届かない()
        {
            List<string> l_リード群 = [C_反復前配列, C_反復配列, C_反復後配列];
            var l_パス = this.V_書き込み_fastq(C_ファイル名_internal_only_fq, l_リード群);
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            var l_支持 = l_検証器.Get_接合点の支持数(C_反復前配列, C_反復配列, C_反復後配列);
            Assert.True(l_支持 < Consts.r_mer接合点支持の閾値の既定値, $"expected support ({l_支持}) to stay below the threshold when no read actually crosses a junction");
            Assert.False(l_検証器.Has接合点支持(C_反復前配列, C_反復配列, C_反復後配列, Consts.r_mer接合点支持の閾値の既定値));
        }

        /// <summary>
        /// Head-Repeat 接合点は本物のリードに跨がれているが、Repeat-Tail 側は無関係な配列 (OtherTail) であり跨ぐリードが無い場合でも支持は得られる (Head-Repeat 側の支持だけでカウントされるため)
        /// </summary>
        [Fact]
        public void V_実際に跨いだ接合点だけが支持数に数えられる()
        {
            var l_経路 = C_反復前配列 + C_反復配列[(C_アセンブリk長 - 1)..];
            var l_パス = this.V_書き込み_fastq(C_ファイル名_one_side_fq, V_生成_スライドリード(l_経路, 25));
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            var l_withOnlyHeadSideCrossable = l_検証器.Get_接合点の支持数(C_反復前配列, C_反復配列, C_無関係な後続配列);
            Assert.True(l_withOnlyHeadSideCrossable > 0);
            Assert.False(l_検証器.Has接合点支持(C_反復前配列, C_反復配列, C_無関係な後続配列, 1));
            var l_bothWalk = C_反復前配列 + C_反復配列[(C_アセンブリk長 - 1)..] + C_反復後配列[(C_アセンブリk長 - 1)..];
            var l_bothPath = this.V_書き込み_fastq(C_ファイル名_both_sides_fq, V_生成_スライドリード(l_bothWalk, 25));
            var l_bothVerifier = RepeatRMerVerifier.V_構築([l_bothPath, string.Empty], C_r長);
            var l_withBothCrossable = l_bothVerifier.Get_接合点の支持数(C_反復前配列, C_反復配列, C_反復後配列);
            Assert.True(l_withBothCrossable > l_withOnlyHeadSideCrossable);
        }

        /// <summary>
        /// 逆相補のリードでも、接合点の支持が得られる
        /// </summary>
        [Fact]
        public void V_逆相補のリードでも接合点の支持が得られる()
        {
            var l_経路 = C_反復前配列 + C_反復配列[(C_アセンブリk長 - 1)..] + C_反復後配列[(C_アセンブリk長 - 1)..];
            var l_rc = Util.V_逆相補(l_経路);
            var l_パス = this.V_書き込み_fastq(C_ファイル名_rc_fq, V_生成_スライドリード(l_rc, 25));
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            Assert.True(l_検証器.Has接合点支持(C_反復前配列, C_反復配列, C_反復後配列, Consts.r_mer接合点支持の閾値の既定値));
        }

        /// <summary>
        /// 存在しないパスや空のパスは無視して構築できる
        /// </summary>
        [Fact]
        public void V_存在しないパスや空のパスは無視して構築できる()
        {
            var l_検証器 = RepeatRMerVerifier.V_構築([string.Empty, Path.Combine(this._作業ディレクトリ, C_ファイル名_does_not_exist_fq)], C_r長);
            Assert.False(l_検証器.Has接合点支持(C_反復前配列, C_反復配列, C_反復後配列, 1));
        }

        /// <summary>
        /// r 長が 0 以下なら構築を拒否する
        /// </summary>
        [Fact]
        public void V_r長が0以下なら構築を拒否する()
        {
            _ = Assert.Throws<ArgumentException>(() => RepeatRMerVerifier.V_構築([], 0));
            _ = Assert.Throws<ArgumentException>(() => RepeatRMerVerifier.V_構築([], -1));
        }

        /// <summary>
        /// 2 bit パックが ulong に収まらない長さ (33 以上) でも、ふるいへ切り替えて同じ判定ができること
        /// </summary>
        [Fact]
        public void V_rmer長が2bitパックに収まらなくても判定できる()
        {
            var l_先頭 = V_生成_乱数配列(120, p_乱数種: 20_260_922);
            var l_反復配列 = l_先頭[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(120, p_乱数種: 20_260_923);
            var l_末尾 = l_反復配列[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(120, p_乱数種: 20_260_924);
            var l_跨ぐ = l_先頭 + l_反復配列[(C_アセンブリk長 - 1)..] + l_末尾[(C_アセンブリk長 - 1)..];
            var l_跨ぐパス = this.V_書き込み_fastq(C_ファイル名_long_cross_fq, V_生成_スライドリード(l_跨ぐ, 100));
            var l_跨がないパス = this.V_書き込み_fastq(C_ファイル名_long_apart_fq, V_生成_スライドリード(l_先頭, 100).Concat(V_生成_スライドリード(l_末尾, 100)));
            var l_跨ぐ検証器 = RepeatRMerVerifier.V_構築([l_跨ぐパス, string.Empty], C_2bitを超えるR);
            var l_跨がない検証器 = RepeatRMerVerifier.V_構築([l_跨がないパス, string.Empty], C_2bitを超えるR);
            Assert.True(l_跨ぐ検証器.Has接合点支持(l_先頭, l_反復配列, l_末尾, Consts.r_mer接合点支持の閾値の既定値));
            Assert.Equal(0, l_跨がない検証器.Get_接合点の支持数(l_先頭, l_反復配列, l_末尾));
        }

        /// <summary>
        /// 2 語のパックに収まらない長さ (129 以上) でも、キー集合を切り替えて同じ判定ができること
        /// </summary>
        [Fact]
        public void V_rmer長が2語のパックに収まらなくても判定できる()
        {
            var l_先頭 = V_生成_乱数配列(300, p_乱数種: 20_260_925);
            var l_反復配列 = l_先頭[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(300, p_乱数種: 20_260_926);
            var l_末尾 = l_反復配列[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(300, p_乱数種: 20_260_927);
            var l_跨ぐ = l_先頭 + l_反復配列[(C_アセンブリk長 - 1)..] + l_末尾[(C_アセンブリk長 - 1)..];
            var l_跨ぐパス = this.V_書き込み_fastq(C_ファイル名_wide_cross_fq, V_生成_スライドリード(l_跨ぐ, 400));
            var l_跨がないパス = this.V_書き込み_fastq(C_ファイル名_wide_apart_fq, V_生成_スライドリード(l_先頭, 250).Concat(V_生成_スライドリード(l_末尾, 250)));
            var l_跨ぐ検証器 = RepeatRMerVerifier.V_構築([l_跨ぐパス, string.Empty], C_長いR);
            var l_跨がない検証器 = RepeatRMerVerifier.V_構築([l_跨がないパス, string.Empty], C_長いR);
            Assert.True(l_跨ぐ検証器.Has接合点支持(l_先頭, l_反復配列, l_末尾, Consts.r_mer接合点支持の閾値の既定値));
            Assert.Equal(0, l_跨がない検証器.Get_接合点の支持数(l_先頭, l_反復配列, l_末尾));
        }

        /// <summary>
        /// 129 以上の r-mer でも、曖昧塩基を跨ぐ窓は観測とみなさないこと
        /// </summary>
        [Fact]
        public void V_rmer長が129以上でも曖昧塩基を跨ぐ窓は観測されない()
        {
            var l_配列 = V_生成_乱数配列(400, p_乱数種: 20_260_928);
            var l_曖昧入り = l_配列[..200] + C_GUID書式 + l_配列[201..];
            var l_パス = this.V_書き込み_fastq(C_ファイル名_wide_ambiguous_fq, [l_曖昧入り]);
            var l_検証器 = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_長いR);
            List<(int A_開始, int A_終了)> l_範囲 = [];
            l_検証器.V_収集_未観測の連続範囲(l_配列, 1, l_範囲);
            Assert.Equal([(61, 200)], l_範囲);
        }

        /// <summary>
        /// 問い合わせ配列へ登録を絞っても、その配列に対する判定が絞らない場合と一致すること
        /// </summary>
        [Fact]
        public void V_問い合わせ配列へ絞っても判定が変わらない()
        {
            var l_先頭 = V_生成_乱数配列(120, p_乱数種: 20_260_929);
            var l_反復配列 = l_先頭[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(120, p_乱数種: 20_260_930);
            var l_末尾 = l_反復配列[^(C_アセンブリk長 - 1)..] + V_生成_乱数配列(120, p_乱数種: 20_260_931);
            var l_パス = this.V_書き込み_fastq(C_ファイル名_limited_fq, V_生成_スライドリード(l_先頭, 60).Concat(V_生成_スライドリード(l_末尾, 60)));
            var l_問い合わせ = l_先頭 + l_反復配列[(C_アセンブリk長 - 1)..] + l_末尾[(C_アセンブリk長 - 1)..];
            var l_絞らない = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長);
            var l_絞る = RepeatRMerVerifier.V_構築([l_パス, string.Empty], C_r長, p_問い合わせ配列: [l_問い合わせ]);
            List<(int A_開始, int A_終了)> l_範囲1 = [];
            List<(int A_開始, int A_終了)> l_範囲2 = [];
            l_絞らない.V_収集_未観測の連続範囲(l_問い合わせ, 1, l_範囲1);
            l_絞る.V_収集_未観測の連続範囲(l_問い合わせ, 1, l_範囲2);
            Assert.NotEmpty(l_範囲1);
            Assert.Equal(l_範囲1, l_範囲2);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードを FASTQ として書き出す
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_リード群">書き出すリード</param>
        /// <returns>書き出したパス</returns>
        private string V_書き込み_fastq(string p_名前, IEnumerable<string> p_リード群)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_名前);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_位置 = 0;
            foreach (var l_配列 in p_リード群)
            {
                l_書き込み.WriteLine($"@r{l_位置}");
                l_書き込み.WriteLine(l_配列);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(new string('I', l_配列.Length));
                l_位置++;
            }

            return l_パス;
        }

        /// <summary>
        /// 配列を 1 塩基ずつずらして覆うリードを作る
        /// </summary>
        /// <param name="p_配列">覆う配列</param>
        /// <param name="p_リード長">リード長</param>
        /// <returns>リード</returns>
        private static IEnumerable<string> V_生成_スライドリード(string p_配列, int p_リード長)
        {
            for (var l_配列の位置 = 0; l_配列の位置 + p_リード長 <= p_配列.Length; l_配列の位置++)
            {
                yield return p_配列.Substring(l_配列の位置, p_リード長);
            }
        }

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_乱数種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string V_生成_乱数配列(int p_長さ, int p_乱数種)
        {
            var l_乱数 = new Random(p_乱数種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        #endregion
    }
}
