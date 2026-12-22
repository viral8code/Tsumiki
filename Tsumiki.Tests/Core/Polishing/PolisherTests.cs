using Tsumiki.Commons;
using Tsumiki.Cores.Polishing;
using Tsumiki.Cores.Mapping;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Mapping;
using Tsumiki.Models.Polishing;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 最終配列へのリード再マッピングと多数決による置換訂正を固定する
    /// </summary>
    public class PolisherTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki polish
        /// </summary>
        private const string C_項目_tsumiki_polish = "tsumiki_polish_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 項目 contig1
        /// </summary>
        private const string C_項目_contig1 = "contig1";

        /// <summary>
        /// ファイル名 polished fasta
        /// </summary>
        private const string C_ファイル名_polished_fasta = "polished.fasta";

        /// <summary>
        /// ファイル名 assembly fasta
        /// </summary>
        private const string C_ファイル名_assembly_fasta = "assembly.fasta";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// ファイル名 範囲群のリード
        /// </summary>
        private const string C_ファイル名_reads_range_fq = "reads_range.fq";

        /// <summary>
        /// ファイル名 複数の配列のリード
        /// </summary>
        private const string C_ファイル名_reads_multi_fq = "reads_multi.fq";

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = Consts.塩基文字;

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
        public PolisherTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_polish + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_スレッド数 = 2
            };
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
        /// リードが支持する塩基へ置換を直すことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_リードが支持する塩基へ置換を直す()
        {
            var l_真の配列 = Get_乱数配列(2_000, 1);
            var l_誤り位置 = 1_000;
            var l_文字 = l_真の配列.ToCharArray();
            l_文字[l_誤り位置] = l_文字[l_誤り位置] == 'A' ? 'C' : 'A';
            var l_誤りを含む配列 = new string(l_文字);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ(l_真の配列, p_リード長: 150, p_刻み: 10);
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_配置 = new ReadMapper([l_誤りを含む配列]).Get_配置(l_真の配列.Substring(950, 150));
            Console.WriteLine(l_配置.A_整列位置群.First(x => x.A_参照位置 == l_誤り位置));
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Console.WriteLine(l_統計);
            Assert.NotNull(l_統計);
            Console.WriteLine(l_真の配列.Substring(l_誤り位置 - 3, 7));
            Console.WriteLine(FastaReader.Get_全エントリ(l_出力)[0].A_配列.Substring(l_誤り位置 - 3, 7));
            Assert.Equal(1L, l_統計!.Value.A_訂正した塩基数);
            var l_結果 = FastaReader.Get_全エントリ(l_出力);
            _ = Assert.Single(l_結果);
            Assert.Equal(l_真の配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 書き換える塩基が片方の向きのリードにしか無ければ、多数でも書き換えないことを確かめる
        /// </summary>
        /// <param name="p_Is両方の向き">リードを両方の向きで書き出すか</param>
        /// <param name="p_訂正数">書き換える塩基の数</param>
        [Theory]
        [InlineData(true, 1L)]
        [InlineData(false, 0L)]
        public void Get_磨いた結果_両方の向きのリードが支える塩基にだけ書き換える(bool p_Is両方の向き, long p_訂正数)
        {
            var l_真の配列 = Get_乱数配列(2_000, 1);
            var l_文字 = l_真の配列.ToCharArray();
            l_文字[1_000] = l_文字[1_000] == 'A' ? 'C' : 'A';
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, new string(l_文字));
            var l_FASTQ = this.V_書き出し_FASTQ(l_真の配列, p_リード長: 150, p_刻み: 10, p_Is両方の向き: p_Is両方の向き);
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.Equal(p_訂正数, l_統計!.Value.A_訂正した塩基数);
        }

        /// <summary>
        /// リードが届かない位置は動かさないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_リードが届かない位置は動かさない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 2);
            var l_誤り位置 = 1_600;
            var l_文字 = l_真の配列.ToCharArray();
            l_文字[l_誤り位置] = l_文字[l_誤り位置] == 'G' ? 'T' : 'G';
            var l_誤りを含む配列 = new string(l_文字);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ(l_真の配列, p_リード長: 150, p_刻み: 10, p_開始: 0, p_終了: 800);
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(0L, l_統計!.Value.A_訂正した塩基数);
            var l_結果 = FastaReader.Get_全エントリ(l_出力);
            Assert.Equal(l_誤りを含む配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 深く重なった位置の誤りは書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_深く重なった位置は書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 4);
            var l_誤りを含む配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ_範囲群(l_真の配列, p_リード長: 150, p_刻み: 10, (0, 2_000), (700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(15D, l_統計!.Value.A_深度の中央値);
            Assert.Equal(0L, l_統計!.Value.A_訂正した塩基数);
            var l_結果 = FastaReader.Get_全エントリ(l_出力);
            _ = Assert.Single(l_結果);
            Assert.Equal(l_誤りを含む配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 深く重なった位置以外の誤りは直し、深く重なった位置の誤りは残すことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_深く重なった位置以外は書き換える()
        {
            var l_真の配列 = Get_乱数配列(2_000, 5);
            var l_誤りを含む配列 = Get_誤りを入れた配列(l_真の配列, 300, 1_000);
            var l_期待 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ_範囲群(l_真の配列, p_リード長: 150, p_刻み: 10, (0, 2_000), (700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(1L, l_統計!.Value.A_訂正した塩基数);
            var l_結果 = FastaReader.Get_全エントリ(l_出力);
            _ = Assert.Single(l_結果);
            Assert.Equal(l_期待, l_結果[0].A_配列);
        }

        /// <summary>
        /// リードが届かない範囲は深度不足として数えることを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_リードが届かない範囲は深度不足として数える()
        {
            var l_真の配列 = Get_乱数配列(2_000, 3);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_真の配列);
            var l_FASTQ = this.V_書き出し_FASTQ(l_真の配列, p_リード長: 150, p_刻み: 10, p_開始: 0, p_終了: 1_000);
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(2_000L, l_統計!.Value.A_評価できた位置数);
            Assert.True(l_統計.Value.A_深度不足率 > 0.4D, $"深度不足率={l_統計.Value.A_深度不足率}");
        }

        /// <summary>
        /// 書き換える塩基のリードがほかの位置でも揃って食い違い、今の塩基のリードが配列どおりなら、別の写しのリードとみて書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_別の写しのリードでは書き換えない()
        {
            var l_配列 = Get_乱数配列(2_000, 6);
            var l_写し = Get_誤りを入れた配列(l_配列, 960, 1_000);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_配列, 10, 0, 700), (l_配列, 25, 700, 1_300), (l_配列, 10, 1_300, 2_000), (l_写し, 10, 700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(15D, l_統計!.Value.A_深度の中央値);
            Assert.Equal(0L, l_統計.Value.A_訂正した塩基数);
            Assert.Equal(l_配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 今の塩基のリードがほかの位置で揃って食い違い、書き換える塩基のリードが揃って食い違わなければ書き換えることを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_今の塩基のリードが別の写しなら書き換える()
        {
            var l_真の配列 = Get_乱数配列(2_000, 7);
            var l_誤りを含む配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_写し = Get_誤りを入れた配列(l_真の配列, 1_000, 1_040);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_真の配列, 10, 0, 2_000), (l_写し, 25, 700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(15D, l_統計!.Value.A_深度の中央値);
            Assert.Equal(1L, l_統計.Value.A_訂正した塩基数);
            Assert.Equal(l_真の配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 今の塩基のリードが 5 本未満なら、書き換える塩基のリードに揃った食い違いがあっても書き換えることを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_今の塩基のリードが少なければ書き換える()
        {
            var l_配列 = Get_乱数配列(2_000, 8);
            var l_写し = Get_誤りを入れた配列(l_配列, 960, 1_000);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_配列, 10, 0, 700), (l_配列, 50, 700, 1_300), (l_配列, 10, 1_300, 2_000), (l_写し, 10, 700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(15D, l_統計!.Value.A_深度の中央値);
            Assert.Equal(2L, l_統計.Value.A_訂正した塩基数);
            Assert.Equal(l_写し, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 候補の両脇の配列に N があっても、別の写しのリードを見分けて書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_窓にNがあっても別の写しを見分ける()
        {
            var l_元の配列 = Get_乱数配列(2_000, 6);
            var l_配列 = l_元の配列[..1_100] + 'N' + l_元の配列[1_101..];
            var l_写し = Get_誤りを入れた配列(l_元の配列, 960, 1_000);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_元の配列, 10, 0, 700), (l_元の配列, 25, 700, 1_300), (l_元の配列, 10, 1_300, 2_000), (l_写し, 10, 700, 1_300));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(0L, l_統計!.Value.A_訂正した塩基数);
            Assert.Equal(l_配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 止める条件を満たしても、連れた候補で今の塩基のリードに連れた違いがあれば書き換えることを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_今の塩基のリードが揃わなければ止めない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 9);
            var l_誤りを含む配列 = Get_誤りを入れた配列(l_真の配列, 1_000, 1_060);
            var l_写し = Get_誤りを入れた配列(l_誤りを含む配列, 1_100);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_誤りを含む配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_真の配列, 10, 0, 2_000), (l_誤りを含む配列, 10, 851, 1_051), (l_写し, 10, 1_001, 1_201));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(15D, l_統計!.Value.A_深度の中央値);
            Assert.Equal(2L, l_統計.Value.A_訂正した塩基数);
            Assert.Equal(l_真の配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// N の列に掛かって置かれる写しのリードの票では書き換えないことを確かめる (E. coli の SCAFFOLD143 の向き)。
        /// 真の配列 L + M (40 bp) + R を L + N 40 個 + R で磨く。990 番を読むのは、N の手前で終わる真のリード 1 本 (開始 850) と、
        /// L の 990 番を変えた写しから作り、N を跨いで R に 30 bp 以上届くリード 8 本 (開始 920〜990)。
        /// 全部の配置の票では写しの塩基が 8/9 だが、N に掛からない配置だけの票では深度 1 で候補にならないので、書き換えない
        /// </summary>
        [Fact]
        public void Get_磨いた結果_Nの列に掛かる写しのリードでは書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_040, 10);
            var l_配列 = l_真の配列[..1_000] + new string('N', 40) + l_真の配列[1_040..];
            var l_写し = Get_誤りを入れた配列(l_真の配列, 990);
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_真の配列, 10, 0, 1_000), (l_写し, 10, 920, 1_140), (l_真の配列, 10, 1_040, 2_040));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(0L, l_統計!.Value.A_訂正した塩基数);
            Assert.Equal(l_配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// N の列に掛かるリードが今の塩基を支えれば書き換えないことを確かめる (K. pneumoniae の rescued_k209_1:4761 の向き)。
        /// 磨く配列は、真の配列 L + M (40 bp) + R の L の 990 番を変え、M を N 40 個にしたもの。990 番を読むのは、N の手前で終わる真のリード 6 本 (開始 841〜849 の 2 bp おきと 850) と、
        /// 磨く配列と同じ 990 番を持ち、N を跨いで R に 30 bp 以上届くリード 8 本 (開始 920〜990)。
        /// N に掛からない配置だけの票では真の塩基が 6/6 だが、全部の配置の票では 6/14 で候補にならないので、書き換えない
        /// </summary>
        [Fact]
        public void Get_磨いた結果_Nの列に掛かるリードが今の塩基を支えれば書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_040, 11);
            var l_写し = Get_誤りを入れた配列(l_真の配列, 990);
            var l_配列 = l_写し[..1_000] + new string('N', 40) + l_写し[1_040..];
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_真の配列, 10, 0, 1_000), (l_真の配列, 2, 841, 1_000), (l_写し, 10, 920, 1_140), (l_真の配列, 10, 1_040, 2_040));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(0L, l_統計!.Value.A_訂正した塩基数);
            Assert.Equal(l_配列, FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 全部の配置の票でも N に掛からない配置だけの票でも真の塩基が勝てば、N に掛かるリードの一部が今の塩基を持っていても書き換えることを確かめる (K. pneumoniae の rescued_k209_1:4769 の向き)。
        /// 磨く配列は L の 990 番を変え、M を N 40 個にしたもの。990 番を読むのは、N の手前で終わる真のリード 6 本 (開始 841〜849 の 2 bp おきと 850) と、
        /// N を跨いで L と R のどちらにも 30 bp 以上かかるリード 8 本 (開始 920〜960 の 5 本は真の配列から、925・945・965 の 3 本は磨く配列と同じ 990 番を持つ写しから)。
        /// 全部の配置では真の塩基が 11/14、掛からない配置だけでは 6/6 なので書き換える
        /// </summary>
        [Fact]
        public void Get_磨いた結果_両方の票で真の塩基が勝てば書き換える()
        {
            var l_真の配列 = Get_乱数配列(2_040, 12);
            var l_写し = Get_誤りを入れた配列(l_真の配列, 990);
            var l_配列 = l_写し[..1_000] + new string('N', 40) + l_写し[1_040..];
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, l_配列);
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, (l_真の配列, 10, 0, 1_000), (l_真の配列, 2, 841, 1_000), (l_真の配列, 10, 920, 1_110), (l_写し, 20, 925, 1_120), (l_真の配列, 10, 1_040, 2_040));
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            Assert.Equal(1L, l_統計!.Value.A_訂正した塩基数);
            Assert.Equal(l_真の配列[..1_000] + new string('N', 40) + l_真の配列[1_040..], FastaReader.Get_全エントリ(l_出力)[0].A_配列);
        }

        /// <summary>
        /// 1,000 の票が割れても (真の塩基 8 本、今の塩基 8 本)、今の塩基のリードがほかの 2 か所 (960、1,040) で揃って食い違い、書き換える塩基のリードが揃って食い違わなければ書き換えることを確かめる。
        /// 960・1,040 も票が割れるが、書き換える塩基のリード (写し) に連れた違いがあるので書き換えない
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れても今の塩基のリードが別の写しなら書き換える()
        {
            var l_真の配列 = Get_乱数配列(2_000, 13);
            var l_配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_写し = Get_誤りを入れた配列(l_配列, 960, 1_040);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_真の配列, l_配列, out var l_結果, (l_真の配列, 20), (l_写し, 20));
            Assert.Equal(1L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_真の配列, l_結果);
        }

        /// <summary>
        /// 1,000 の票が割れ、今の塩基のリードの連れた違いが 1 か所 (960) だけなら書き換えないことを確かめる。
        /// 960 も票が割れ、今の塩基のリード (真の配列) の連れた違いが 1 か所 (1,000) だけなので書き換えない
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れて今の塩基のリードの連れた違いが1か所なら書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 14);
            var l_配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_写し = Get_誤りを入れた配列(l_配列, 960);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_真の配列, l_配列, out var l_結果, (l_真の配列, 20), (l_写し, 20));
            Assert.Equal(0L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_配列, l_結果);
        }

        /// <summary>
        /// 1,000 の票が割れ、書き換える塩基のリード (真の配列の 1,100 を変えた写し) にも連れた違いがあれば書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れて書き換える塩基のリードにも連れた違いがあれば書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 15);
            var l_配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_書き換える側の写し = Get_誤りを入れた配列(l_真の配列, 1_100);
            var l_今の側の写し = Get_誤りを入れた配列(l_配列, 960, 1_040);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_真の配列, l_配列, out var l_結果, (l_書き換える側の写し, 20), (l_今の側の写し, 20));
            Assert.Equal(0L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_配列, l_結果);
        }

        /// <summary>
        /// 1,000 の書き換える塩基の得票が 3 割に届かなければ (真の塩基 6 本、今の塩基 15 本)、今の塩基のリードが別の写しでも書き換えないことを確かめる。
        /// 960・1,040 は写しのリードが 7 割を超えて今の規則で書き換わりうるので見ない
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れても書き換える塩基が3割に届かなければ書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 16);
            var l_配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_写し = Get_誤りを入れた配列(l_配列, 960, 1_040);
            _ = this.Get_中を読み分けて磨いた結果(l_真の配列, l_配列, out var l_結果, (l_真の配列, 25), (l_写し, 10));
            Assert.Equal(l_配列[1_000], l_結果[1_000]);
        }

        /// <summary>
        /// 配列が正しく、1,000 だけ違う写し (8 本)、配列と同じリード (4 本)、960・1,040 で違う写し (6 本) が重なって票が割れたとき、
        /// 今の塩基のリードの半分を超える本数が 960・1,040 で揃って食い違っても、配列と揃うリードが混ざっていれば書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れて今の塩基のリードに配列と揃うリードが混ざれば書き換えない()
        {
            var l_配列 = Get_乱数配列(2_000, 17);
            var l_1か所違う写し = Get_誤りを入れた配列(l_配列, 1_000);
            var l_2か所違う写し = Get_誤りを入れた配列(l_配列, 960, 1_040);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_配列, l_配列, out var l_結果, (l_1か所違う写し, 20), (l_配列, 40), (l_2か所違う写し, 25));
            Assert.Equal(0L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_配列, l_結果);
        }

        /// <summary>
        /// 配列が正しく、1,000 だけ違う写し (8 本)、配列と同じリード (5 本)、960・1,040 で違う写し (8 本) が重なって票が割れたとき、
        /// 今の塩基のリードのうち 960・1,040 で食い違うのが 5 本以上あっても、7 割に届かなければ書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れて今の塩基のリードの食い違いが7割に届かなければ書き換えない()
        {
            var l_配列 = Get_乱数配列(2_000, 18);
            var l_1か所違う写し = Get_誤りを入れた配列(l_配列, 1_000);
            var l_2か所違う写し = Get_誤りを入れた配列(l_配列, 960, 1_040);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_配列, l_配列, out var l_結果, (l_1か所違う写し, 20), (l_配列, 30), (l_2か所違う写し, 20));
            Assert.Equal(0L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_配列, l_結果);
        }

        /// <summary>
        /// 1,000 の票が割れ (真の塩基 6 本、今の塩基 11 本)、今の塩基のリードがみな 880・1,120 でも揃って食い違っても、
        /// 1,000 と一緒に載るリードがそれぞれ 2 本で 5 本に届かなければ書き換えないことを確かめる
        /// </summary>
        [Fact]
        public void Get_磨いた結果_票が割れて今の塩基のリードの食い違いが5本に届かなければ書き換えない()
        {
            var l_真の配列 = Get_乱数配列(2_000, 19);
            var l_配列 = Get_誤りを入れた配列(l_真の配列, 1_000);
            var l_写し = Get_誤りを入れた配列(l_配列, 880, 1_120);
            var l_統計 = this.Get_中を読み分けて磨いた結果(l_真の配列, l_配列, out var l_結果, (l_真の配列, 25), (l_写し, 14));
            Assert.Equal(0L, l_統計.A_訂正した塩基数);
            Assert.Equal(l_配列, l_結果);
        }

        /// <summary>
        /// 配列の範囲に N か未確認の繋ぎ目の印があるかの判定を確かめる
        /// </summary>
        /// <param name="p_最初">範囲の最初の位置</param>
        /// <param name="p_最後">範囲の最後の位置</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(0, 3, false)]
        [InlineData(0, 4, true)]
        [InlineData(5, 5, true)]
        [InlineData(6, 9, true)]
        [InlineData(10, 11, false)]
        public void IsNを含む範囲_範囲にNか印があれば真(int p_最初, int p_最後, bool p_期待)
        {
            Assert.Equal(p_期待, Polisher.IsNを含む範囲("ACGTNNACGnAC".ToCharArray(), p_最初, p_最後));
        }

        /// <summary>
        /// 整列が N に掛かるかの判定を確かめる。配列は A 10 個 + N + A 9 個 (N は 10 番) で、整列は参照の p_最初 番から 7 塩基 (N の位置は飛ばす)。
        /// 整列の最初と最後の間に N があれば掛かる。整列が N の手前で止まれば、リードの残りが N に入っていても掛からない
        /// </summary>
        /// <param name="p_最初">整列の最初の参照位置</param>
        /// <param name="p_期待">期待する判定</param>
        [Theory]
        [InlineData(2, false)]
        [InlineData(3, false)]
        [InlineData(5, true)]
        [InlineData(11, false)]
        public void IsNに掛かる整列_整列の最初と最後の間にNがあれば真(int p_最初, bool p_期待)
        {
            var l_配列 = (new string('A', 10) + 'N' + new string('A', 9)).ToCharArray();
            var l_位置群 = Enumerable.Range(p_最初, 8).Where(static x => x != 10).Take(7).Select((x, i) => new 整列位置(i, x)).ToList();
            var l_配置 = new リード配置(0, false, 14, 1, l_位置群);
            Assert.Equal(p_期待, Polisher.IsNに掛かる整列(l_配置, l_配列));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => C_塩基[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 指定した位置の塩基を、ACGT の次の塩基へ変えた配列を作る
        /// </summary>
        /// <param name="p_真の配列">元になる配列</param>
        /// <param name="p_位置群">変える位置</param>
        /// <returns>誤りを入れた配列</returns>
        private static string Get_誤りを入れた配列(string p_真の配列, params int[] p_位置群)
        {
            var l_文字 = p_真の配列.ToCharArray();
            foreach (var l_位置 in p_位置群)
            {
                var l_塩基ID = Consts.塩基文字.IndexOf(l_文字[l_位置]);
                l_文字[l_位置] = Consts.塩基文字[(l_塩基ID + 1) % Consts.塩基文字.Length];
            }

            return new string(l_文字);
        }

        /// <summary>
        /// 配列を FASTA として書き出す
        /// </summary>
        /// <param name="p_ID">配列 ID</param>
        /// <param name="p_配列">書き出す配列</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTA(string p_ID, string p_配列)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, C_ファイル名_assembly_fasta);
            using var l_書き込み = new FastaWriter(l_パス);
            l_書き込み.V_書き込み(p_ID, p_配列);
            return l_パス;
        }

        /// <summary>
        /// 真の配列から等間隔にリードを切り出して FASTQ にする
        /// </summary>
        /// <param name="p_真の配列">元になる配列</param>
        /// <param name="p_リード長">切り出すリードの長さ</param>
        /// <param name="p_刻み">開始位置の刻み幅</param>
        /// <param name="p_開始">切り出しを始める位置</param>
        /// <param name="p_終了">切り出しを終える位置</param>
        /// <param name="p_Is両方の向き">1 本おきに逆相補にするか</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ(string p_真の配列, int p_リード長, int p_刻み, int p_開始 = 0, int? p_終了 = null, bool p_Is両方の向き = true)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, $"reads{p_開始}.fq");
            var l_終了 = p_終了 ?? p_真の配列.Length;
            var l_品質 = new string('I', p_リード長);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_番号 = 0;
            for (var l_位置 = p_開始; l_位置 + p_リード長 <= l_終了; l_位置 += p_刻み)
            {
                var l_配列 = p_真の配列.Substring(l_位置, p_リード長);
                if (p_Is両方の向き && l_番号 % 2 == 1)
                {
                    l_配列 = Util.V_逆相補(l_配列);
                }

                l_書き込み.WriteLine($"@read{l_番号++}");
                l_書き込み.WriteLine(l_配列);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(l_品質);
            }

            return l_パス;
        }

        /// <summary>
        /// 範囲ごとに等間隔にリードを切り出し、1 つの FASTQ にまとめて書き出す
        /// </summary>
        /// <param name="p_真の配列">元になる配列</param>
        /// <param name="p_リード長">切り出すリードの長さ</param>
        /// <param name="p_刻み">開始位置の刻み幅</param>
        /// <param name="p_範囲群">切り出しを行う範囲（開始は含み、終了は含まない）</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ_範囲群(string p_真の配列, int p_リード長, int p_刻み, params (int A_開始, int A_終了)[] p_範囲群)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, C_ファイル名_reads_range_fq);
            var l_品質 = new string('I', p_リード長);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_番号 = 0;
            foreach (var (l_開始, l_終了) in p_範囲群)
            {
                for (var l_位置 = l_開始; l_位置 + p_リード長 <= l_終了; l_位置 += p_刻み)
                {
                    var l_配列 = p_真の配列.Substring(l_位置, p_リード長);
                    if (l_番号 % 2 == 1)
                    {
                        l_配列 = Util.V_逆相補(l_配列);
                    }

                    l_書き込み.WriteLine($"@read{l_番号++}");
                    l_書き込み.WriteLine(l_配列);
                    l_書き込み.WriteLine(C_FASTQ品質区切り);
                    l_書き込み.WriteLine(l_品質);
                }
            }

            return l_パス;
        }

        /// <summary>
        /// 配列と範囲ごとに等間隔にリードを切り出し、1 つの FASTQ にまとめて書き出す
        /// </summary>
        /// <param name="p_リード長">切り出すリードの長さ</param>
        /// <param name="p_範囲群">切り出す配列と刻み幅と範囲（開始は含み、終了は含まない）</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_FASTQ_配列群(int p_リード長, params (string A_配列, int A_刻み, int A_開始, int A_終了)[] p_範囲群)
        {
            var l_パス = Path.Combine(this._一時ディレクトリ, C_ファイル名_reads_multi_fq);
            var l_品質 = new string('I', p_リード長);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_番号 = 0;
            foreach (var (l_配列, l_刻み, l_開始, l_終了) in p_範囲群)
            {
                for (var l_位置 = l_開始; l_位置 + p_リード長 <= l_終了; l_位置 += l_刻み)
                {
                    var l_リード = l_配列.Substring(l_位置, p_リード長);
                    if (l_番号 % 2 == 1)
                    {
                        l_リード = Util.V_逆相補(l_リード);
                    }

                    l_書き込み.WriteLine($"@read{l_番号++}");
                    l_書き込み.WriteLine(l_リード);
                    l_書き込み.WriteLine(C_FASTQ品質区切り);
                    l_書き込み.WriteLine(l_品質);
                }
            }

            return l_パス;
        }

        /// <summary>
        /// 真の配列の両端 (0〜700、1,300〜2,000) を刻み 10 の、700〜1,300 を p_中の範囲群 の 150 bp のリードで読み、p_配列 を磨く
        /// </summary>
        /// <param name="p_真の配列">両端のリードを作る配列</param>
        /// <param name="p_配列">磨く配列</param>
        /// <param name="p_結果">磨いた配列</param>
        /// <param name="p_中の範囲群">700〜1,300 のリードを作る配列と刻み</param>
        /// <returns>磨きの統計</returns>
        private ポリッシュ統計 Get_中を読み分けて磨いた結果(string p_真の配列, string p_配列, out string p_結果, params (string A_配列, int A_刻み)[] p_中の範囲群)
        {
            var l_FASTA = this.V_書き出し_FASTA(C_項目_contig1, p_配列);
            (string, int, int, int)[] l_範囲群 = [(p_真の配列, 10, 0, 700), .. p_中の範囲群.Select(static x => (x.A_配列, x.A_刻み, 700, 1_300)), (p_真の配列, 10, 1_300, 2_000)];
            var l_FASTQ = this.V_書き出し_FASTQ_配列群(150, l_範囲群);
            var l_出力 = Path.Combine(this._一時ディレクトリ, C_ファイル名_polished_fasta);
            var l_統計 = Polisher.Get_磨いた結果(l_FASTA, [(l_FASTQ, string.Empty)], l_出力);
            Assert.NotNull(l_統計);
            p_結果 = FastaReader.Get_全エントリ(l_出力)[0].A_配列;
            return l_統計.Value;
        }

        #endregion
    }
}
