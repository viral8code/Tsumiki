using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Evidence;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Scaffolding;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// GapFiller が埋められなかった scaffold のギャップを、その両端に実際にマップされた局所リードだけで再アセンブリして埋める処理の検証
    /// </summary>
    public class LocalAssemblerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki localasm tests
        /// </summary>
        private const string C_項目_tsumiki_localasm_tests = "tsumiki_localasm_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 adaptive fasta
        /// </summary>
        private const string C_ファイル名_adaptive_fasta = "adaptive.fasta";

        /// <summary>
        /// ファイル名 adaptive fq
        /// </summary>
        private const string C_ファイル名_adaptive_fq = "adaptive.fq";

        /// <summary>
        /// ファイル名 matepair dup fasta
        /// </summary>
        private const string C_ファイル名_matepair_dup_fasta = "matepair_dup.fasta";

        /// <summary>
        /// 項目 matepair dup
        /// </summary>
        private const string C_項目_matepair_dup = "matepair_dup";

        /// <summary>
        /// ファイル名 threadexp fasta
        /// </summary>
        private const string C_ファイル名_threadexp_fasta = "threadexp.fasta";

        /// <summary>
        /// ファイル名 threadexp fq
        /// </summary>
        private const string C_ファイル名_threadexp_fq = "threadexp.fq";

        /// <summary>
        /// ファイル名 threadexp noB fasta
        /// </summary>
        private const string C_ファイル名_threadexp_noB_fasta = "threadexp_noB.fasta";

        /// <summary>
        /// ファイル名 threadexp noB fq
        /// </summary>
        private const string C_ファイル名_threadexp_noB_fq = "threadexp_noB.fq";

        /// <summary>
        /// ファイル名 mate fasta
        /// </summary>
        private const string C_ファイル名_mate_fasta = "mate.fasta";

        /// <summary>
        /// 項目 mate
        /// </summary>
        private const string C_項目_mate = "mate";

        /// <summary>
        /// ファイル名 scaffold fasta
        /// </summary>
        private const string C_ファイル名_scaffold_fasta = "scaffold.fasta";

        /// <summary>
        /// ファイル名 reads fq
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// ファイル名 scaffold noreads fasta
        /// </summary>
        private const string C_ファイル名_scaffold_noreads_fasta = "scaffold_noreads.fasta";

        /// <summary>
        /// ファイル名 reads unrelated fq
        /// </summary>
        private const string C_ファイル名_reads_unrelated_fq = "reads_unrelated.fq";

        /// <summary>
        /// ファイル名 scaffold nopath fasta
        /// </summary>
        private const string C_ファイル名_scaffold_nopath_fasta = "scaffold_nopath.fasta";

        /// <summary>
        /// ファイル名 reads nopath fq
        /// </summary>
        private const string C_ファイル名_reads_nopath_fq = "reads_nopath.fq";

        /// <summary>
        /// ファイル名 scaffold ambiguous fasta
        /// </summary>
        private const string C_ファイル名_scaffold_ambiguous_fasta = "scaffold_ambiguous.fasta";

        /// <summary>
        /// ファイル名 reads ambiguous fq
        /// </summary>
        private const string C_ファイル名_reads_ambiguous_fq = "reads_ambiguous.fq";

        /// <summary>
        /// ファイル名 scaffold nogap fasta
        /// </summary>
        private const string C_ファイル名_scaffold_nogap_fasta = "scaffold_nogap.fasta";

        /// <summary>
        /// ファイル名 reads nogap fq
        /// </summary>
        private const string C_ファイル名_reads_nogap_fq = "reads_nogap.fq";

        /// <summary>
        /// 項目 SCAFFOLD1
        /// </summary>
        private const string C_項目_SCAFFOLD1 = "SCAFFOLD1";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// ファイル名 1 fq
        /// </summary>
        private const string C_ファイル名_1_fq = ".1.fq";

        /// <summary>
        /// ファイル名 2 fq
        /// </summary>
        private const string C_ファイル名_2_fq = ".2.fq";

        /// <summary>
        /// 基準k
        /// </summary>
        private const int C_基準k = 37;

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 21;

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
        public LocalAssemblerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_localasm_tests + Guid.NewGuid().ToString(C_GUID書式));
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
        /// 短い文脈で曖昧な反復を長いリード文脈で識別する
        /// </summary>
        [Fact]
        public void V_局所文脈_短い反復を識別()
        {
            var l_左 = V_生成_ランダム配列(300, p_シード: 91);
            var l_右 = V_生成_ランダム配列(300, p_シード: 92);
            var l_反復 = V_生成_ランダム配列(25, p_シード: 93);
            var l_間 = V_生成_ランダム配列(5, p_シード: 94);
            var l_充填 = l_反復 + l_間 + l_反復;
            var l_正解 = l_左 + l_充填 + l_右;
            var l_パス = this.V_書き出し_scaffold(C_ファイル名_adaptive_fasta, l_左 + new string('N', l_充填.Length) + l_右);
            var l_リード = this.V_書き出し_リード(C_ファイル名_adaptive_fq, [l_正解], p_リード長: 150);
            var l_固定結果 = LocalAssembler.Get_固定kの局所結果(new 局所ギャップ(0, 300, l_充填.Length, l_左, l_右), Get_証拠(FastqReader.Get_生リード列(l_リード, null)), 21, out var l_固定判定);
            Assert.Null(l_固定結果);
            Assert.Equal(ギャップ充填判定.一意でない, l_固定判定);
            var l_結果 = LocalAssembler.V_充填_ギャップ(l_パス, [(l_リード, string.Empty)], 21);
            Assert.Equal(1, l_結果.A_埋めたギャップ数);
            Assert.Equal(l_正解, Get_単一配列(l_パス));
        }

        /// <summary>
        /// 高 k ではリード間が切れる低深度橋を低 k で回復する
        /// </summary>
        [Fact]
        public void V_非連結なら低kで真の橋を回復する()
        {
            var l_左 = V_生成_ランダム配列(300, 501);
            var l_充填 = V_生成_ランダム配列(90, 502);
            var l_右 = V_生成_ランダム配列(300, 503);
            var l_正解 = l_左 + l_充填 + l_右;
            var l_局所リード = new List<string>();
            for (var l_左の位置 = l_左.Length - 35; l_左の位置 <= l_左.Length + l_充填.Length - 20; l_左の位置 += 5)
            {
                l_局所リード.Add(l_正解.Substring(l_左の位置, 50));
            }

            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_充填.Length, l_左, l_右);
            var l_証拠 = Get_証拠(l_局所リード);
            Assert.Null(LocalAssembler.Get_固定kの局所結果(l_ギャップ, l_証拠, C_基準k, out var l_固定判定));
            Assert.Equal(ギャップ充填判定.到達不能, l_固定判定);
            var l_結果 = LocalAssembler.Get_適応kの局所結果(l_ギャップ, l_証拠, C_基準k, out var l_判定);
            Assert.Equal(ギャップ充填判定.充填済み, l_判定);
            Assert.Equal(l_充填, l_結果);
        }

        /// <summary>
        /// 大きい k から探すと、小さい k では道が分かれる反復を越えて埋まる
        /// </summary>
        [Fact]
        public void Get_大きいkからの局所結果_反復を大きいkで越える()
        {
            var l_左 = V_生成_ランダム配列(300, 91);
            var l_反復 = V_生成_ランダム配列(25, 93);
            var l_右 = V_生成_ランダム配列(300, 92);
            var l_充填 = l_反復 + V_生成_ランダム配列(5, 94) + l_反復;
            var l_証拠 = Get_証拠([.. Get_ずらしたリード群(l_左 + l_充填 + l_右, 100)]);
            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_充填.Length, l_左, l_右);
            Assert.Null(LocalAssembler.Get_大きいkからの局所結果(l_ギャップ, l_証拠, [21], out var l_小さいkの判定));
            Assert.Equal(ギャップ充填判定.一意でない, l_小さいkの判定);
            Assert.Equal(l_充填, LocalAssembler.Get_大きいkからの局所結果(l_ギャップ, l_証拠, [51, 21], out var l_判定));
            Assert.Equal(ギャップ充填判定.充填済み, l_判定);
        }

        /// <summary>
        /// 大きい k ではリードが届かない所を、小さい k で埋める (どの k でも届かなければ到達不能)
        /// </summary>
        [Fact]
        public void Get_大きいkからの局所結果_浅い所は小さいkで埋める()
        {
            var l_左 = V_生成_ランダム配列(300, 501);
            var l_充填 = V_生成_ランダム配列(90, 502);
            var l_右 = V_生成_ランダム配列(300, 503);
            var l_正解 = l_左 + l_充填 + l_右;
            var l_証拠 = Get_証拠([.. Enumerable.Range(0, 22).Select(x => l_正解.Substring(l_左.Length - 35 + (x * 5), 50))]);
            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_充填.Length, l_左, l_右);
            Assert.Null(LocalAssembler.Get_大きいkからの局所結果(l_ギャップ, l_証拠, [75, 47], out var l_届かない判定));
            Assert.Equal(ギャップ充填判定.到達不能, l_届かない判定);
            Assert.Equal(l_充填, LocalAssembler.Get_大きいkからの局所結果(l_ギャップ, l_証拠, [75, 47, 21], out var l_判定));
            Assert.Equal(ギャップ充填判定.充填済み, l_判定);
        }

        /// <summary>
        /// base-k の結果も、fallback 候補と同じ「複数リードの支持」ゲートを通すべきことを確かめる
        /// </summary>
        [Fact]
        public void Get_適応kの局所結果_base_kでも複数リードの支持が無ければ採用しない()
        {
            var l_左 = V_生成_ランダム配列(300, 701);
            var l_橋 = V_生成_ランダム配列(40, 702);
            var l_右 = V_生成_ランダム配列(300, 703);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_単一リード = new List<string>
            {
                l_正解.Substring(l_左.Length - 30, 30 + l_橋.Length + 30)
            };
            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_橋.Length, l_左, l_右);
            var l_結果 = LocalAssembler.Get_適応kの局所結果(l_ギャップ, Get_証拠(l_単一リード), C_k長, out _);
            Assert.Null(l_結果);
        }

        /// <summary>
        /// 逆相補で与えても同じ結果になることを確かめる
        /// </summary>
        [Fact]
        public void Get_適応kの局所結果_逆相補でも同じ結果になる()
        {
            var l_左 = V_生成_ランダム配列(300, 901);
            var l_橋 = V_生成_ランダム配列(60, 902);
            var l_右 = V_生成_ランダム配列(300, 903);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_リード = new List<string>();
            for (var l_正解の位置 = 0; l_正解の位置 + 100 <= l_正解.Length; l_正解の位置 += 1)
            {
                l_リード.Add(l_正解.Substring(l_正解の位置, 100));
            }

            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_橋.Length, l_左, l_右);
            var l_順鎖結果 = LocalAssembler.Get_適応kの局所結果(l_ギャップ, Get_証拠(l_リード), C_k長, out var l_順鎖判定);
            var l_逆相補ギャップ = new 局所ギャップ(0, l_左.Length, l_橋.Length, Util.V_逆相補(l_右), Util.V_逆相補(l_左));
            var l_逆相補リード = l_リード.Select(Util.V_逆相補).ToList();
            var l_逆鎖結果 = LocalAssembler.Get_適応kの局所結果(l_逆相補ギャップ, Get_証拠(l_逆相補リード), C_k長, out var l_逆鎖判定);
            Assert.Equal(ギャップ充填判定.充填済み, l_順鎖判定);
            Assert.Equal(l_橋, l_順鎖結果);
            Assert.Equal(ギャップ充填判定.充填済み, l_逆鎖判定);
            Assert.Equal(Util.V_逆相補(l_橋), l_逆鎖結果);
        }

        /// <summary>
        /// 同じリードを重複させて渡しても、1 本のときと同じ判定になることを確かめる
        /// </summary>
        [Fact]
        public void Get_適応kの局所結果_同一リードの重複は追加の支持にならない()
        {
            var l_左 = V_生成_ランダム配列(300, 911);
            var l_橋 = V_生成_ランダム配列(40, 912);
            var l_右 = V_生成_ランダム配列(300, 913);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_単一リード = l_正解.Substring(l_左.Length - 30, 30 + l_橋.Length + 30);
            var l_重複リード群 = Enumerable.Repeat(l_単一リード, 50).ToList();
            var l_ギャップ = new 局所ギャップ(0, l_左.Length, l_橋.Length, l_左, l_右);
            var l_結果 = LocalAssembler.Get_適応kの局所結果(l_ギャップ, Get_証拠(l_重複リード群), C_k長, out _);
            Assert.Null(l_結果);
        }

        /// <summary>
        /// mate1・mate2 が両方とも橋渡し全体をまたいでいても、同一分子由来なので独立な証拠は 1 件にしかならない
        /// </summary>
        [Fact]
        public void V_mate1とmate2は同一分子として1件にしか数えない()
        {
            var l_左 = V_生成_ランダム配列(300, 921);
            var l_橋 = V_生成_ランダム配列(40, 922);
            var l_右 = V_生成_ランダム配列(300, 923);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_scaffold = this.V_書き出し_scaffold(C_ファイル名_matepair_dup_fasta, l_左 + new string('N', l_橋.Length) + l_右);
            var l_mate1 = new List<string>
            {
                l_正解.Substring(l_左.Length - 30, 30 + l_橋.Length + 30)
            };
            var l_mate2 = new List<string>
            {
                Util.V_逆相補(l_正解.Substring(l_左.Length - 25, 25 + l_橋.Length + 25))
            };
            var (l_read1, l_read2) = this.V_書き出し_リードペア(C_項目_matepair_dup, l_mate1, l_mate2);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffold, [(l_read1, l_read2)], C_k長);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Contains('N', Get_単一配列(l_scaffold));
        }

        /// <summary>
        /// アンカーに直接ヒットしない (橋の中間だけをカバーする) リードでも、 アンカーヒットリードとの重なりを介した近傍 thread 拡張で回収され、ギャップを埋められることを確かめる
        /// </summary>
        [Fact]
        public void V_近傍thread拡張でアンカーに届かないリードも拾って埋める()
        {
            var l_左 = V_生成_ランダム配列(300, p_シード: 1001);
            var l_橋 = V_生成_ランダム配列(200, p_シード: 1002);
            var l_右 = V_生成_ランダム配列(300, p_シード: 1003);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_ゾーンA = l_正解.Substring(260, 120);
            var l_ゾーンB = l_正解.Substring(330, 140);
            var l_ゾーンC = l_正解.Substring(420, 120);
            var l_scaffold = this.V_書き出し_scaffold(C_ファイル名_threadexp_fasta, l_左 + new string('N', l_橋.Length) + l_右);
            var l_リード = this.V_書き出し_リード(C_ファイル名_threadexp_fq, [l_ゾーンA, l_ゾーンB, l_ゾーンC], p_リード長: 80);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffold, [(l_リード, string.Empty)], C_k長);
            Assert.Equal(1, l_統計.A_埋めたギャップ数);
            Assert.Equal(l_正解, Get_単一配列(l_scaffold));
        }

        /// <summary>
        /// 対照実験: 橋の中間だけをカバーするゾーン B が無ければ、アンカーヒットだけでは k-mer に本当の欠落があり埋まらない
        /// </summary>
        [Fact]
        public void V_近傍thread拡張が無ければ中間の欠落で埋まらない()
        {
            var l_左 = V_生成_ランダム配列(300, p_シード: 1001);
            var l_橋 = V_生成_ランダム配列(200, p_シード: 1002);
            var l_右 = V_生成_ランダム配列(300, p_シード: 1003);
            var l_正解 = l_左 + l_橋 + l_右;
            var l_ゾーンA = l_正解.Substring(260, 120);
            var l_ゾーンC = l_正解.Substring(420, 120);
            var l_scaffold = this.V_書き出し_scaffold(C_ファイル名_threadexp_noB_fasta, l_左 + new string('N', l_橋.Length) + l_右);
            var l_リード = this.V_書き出し_リード(C_ファイル名_threadexp_noB_fq, [l_ゾーンA, l_ゾーンC], p_リード長: 80);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffold, [(l_リード, string.Empty)], C_k長);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Contains('N', Get_単一配列(l_scaffold));
        }

        /// <summary>
        /// 片側だけがアンカーに当たるペアでは mate も回収して橋へ使う
        /// </summary>
        [Fact]
        public void V_アンカーに当たったリードのmateも回収する()
        {
            var l_左 = V_生成_ランダム配列(300, 601);
            var l_充填 = V_生成_ランダム配列(100, 602);
            var l_右 = V_生成_ランダム配列(300, 603);
            var l_正解 = l_左 + l_充填 + l_右;
            var l_scaffold = this.V_書き出し_scaffold(C_ファイル名_mate_fasta, l_左 + new string('N', l_充填.Length) + l_右);
            var l_アンカー側 = new List<string>();
            var l_mate側 = new List<string>();
            for (var l_左の位置 = l_左.Length - 40; l_左の位置 <= l_左.Length + l_充填.Length - 10; l_左の位置 += 3)
            {
                l_アンカー側.Add(l_左.Substring(100 + l_アンカー側.Count, 50));
                l_mate側.Add(l_正解.Substring(l_左の位置, 50));
            }

            var (l_read1, l_read2) = this.V_書き出し_リードペア(C_項目_mate, l_アンカー側, l_mate側);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffold, [(l_read1, l_read2)], C_k長);
            Assert.Equal(1, l_統計.A_埋めたギャップ数);
            Assert.Equal(l_正解, Get_単一配列(l_scaffold));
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
        /// リードがギャップを実際に跨いでいるとき、真の配列を復元することを検証する
        /// </summary>
        [Fact]
        public void V_リードがギャップを実際に跨ぐときは真の配列を復元する()
        {
            var l_接頭配列 = V_生成_ランダム配列(300, p_シード: 1);
            var l_充填配列 = V_生成_ランダム配列(60, p_シード: 2);
            var l_接尾配列 = V_生成_ランダム配列(300, p_シード: 3);
            var l_正解 = l_接頭配列 + l_充填配列 + l_接尾配列;
            var l_scaffoldパス = this.V_書き出し_scaffold(C_ファイル名_scaffold_fasta, l_接頭配列 + new string('N', l_充填配列.Length) + l_接尾配列);
            var l_リードパス = this.V_書き出し_リード(C_ファイル名_reads_fq, [l_正解], p_リード長: 100);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, [(l_リードパス, string.Empty)], C_k長);
            Assert.Equal(1, l_統計.A_対象ギャップ数);
            Assert.Equal(1, l_統計.A_埋めたギャップ数);
            Assert.Equal(l_充填配列.Length, l_統計.A_埋めた塩基数);
            Assert.Equal(l_正解, Get_単一配列(l_scaffoldパス));
        }

        /// <summary>
        /// どちらのアンカー付近にも局所リードが集まらないとき、ギャップを N のまま残すことを検証する
        /// </summary>
        [Fact]
        public void V_どちらのアンカー付近にも局所リードが無いときはギャップをNのまま残す()
        {
            var l_接頭配列 = V_生成_ランダム配列(300, p_シード: 10);
            var l_充填配列 = V_生成_ランダム配列(60, p_シード: 11);
            var l_接尾配列 = V_生成_ランダム配列(300, p_シード: 12);
            var l_scaffoldパス = this.V_書き出し_scaffold(C_ファイル名_scaffold_noreads_fasta, l_接頭配列 + new string('N', l_充填配列.Length) + l_接尾配列);
            var l_無関係配列 = V_生成_ランダム配列(500, p_シード: 999);
            var l_リードパス = this.V_書き出し_リード(C_ファイル名_reads_unrelated_fq, [l_無関係配列], p_リード長: 100);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, [(l_リードパス, string.Empty)], C_k長);
            Assert.Equal(1, l_統計.A_対象ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(1, l_統計.A_局所リードが集まらなかった数);
            Assert.Contains('N', Get_単一配列(l_scaffoldパス));
        }

        /// <summary>
        /// アンカー付近のリードはあるが、両者を橋渡しする配列 (ギャップの中身) を読んだリードが無い場合、経路が繋がらないので埋められない
        /// </summary>
        [Fact]
        public void V_局所リードがギャップを橋渡ししないときは経路無しとしてNのまま残す()
        {
            var l_接頭配列 = V_生成_ランダム配列(300, p_シード: 20);
            var l_充填配列 = V_生成_ランダム配列(60, p_シード: 21);
            var l_接尾配列 = V_生成_ランダム配列(300, p_シード: 22);
            var l_scaffoldパス = this.V_書き出し_scaffold(C_ファイル名_scaffold_nopath_fasta, l_接頭配列 + new string('N', l_充填配列.Length) + l_接尾配列);
            var l_リードパス = this.V_書き出し_リード(C_ファイル名_reads_nopath_fq, [l_接頭配列, l_接尾配列], p_リード長: 100);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, [(l_リードパス, string.Empty)], C_k長);
            Assert.Equal(1, l_統計.A_対象ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(1, l_統計.A_到達できなかった数);
            Assert.Contains('N', Get_単一配列(l_scaffoldパス));
        }

        /// <summary>
        /// 橋渡しの配列が 2 通りとも読まれている場合、どちらが正しいか決められないので N のまま残す (誤った配列で埋めるより安全)
        /// </summary>
        [Fact]
        public void V_橋渡しの配列が2通り同程度に支持されるときは推測せずNのまま残す()
        {
            var l_接頭配列 = V_生成_ランダム配列(300, p_シード: 30);
            var l_接尾配列 = V_生成_ランダム配列(300, p_シード: 31);
            var l_主充填配列 = V_生成_ランダム配列(60, p_シード: 32);
            var l_代替充填配列 = V_生成_ランダム配列(60, p_シード: 33);
            var l_scaffoldパス = this.V_書き出し_scaffold(C_ファイル名_scaffold_ambiguous_fasta, l_接頭配列 + new string('N', l_主充填配列.Length) + l_接尾配列);
            var l_リードパス = this.V_書き出し_リード(C_ファイル名_reads_ambiguous_fq, [l_接頭配列 + l_主充填配列 + l_接尾配列, l_接頭配列 + l_代替充填配列 + l_接尾配列], p_リード長: 100);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, [(l_リードパス, string.Empty)], C_k長);
            Assert.Equal(1, l_統計.A_対象ギャップ数);
            Assert.Equal(0, l_統計.A_埋めたギャップ数);
            Assert.Equal(1, l_統計.A_一意に定まらなかった数);
            Assert.Contains('N', Get_単一配列(l_scaffoldパス));
        }

        /// <summary>
        /// scaffold にギャップが無いときは、対象ギャップ数をゼロとして報告することを検証する
        /// </summary>
        [Fact]
        public void V_scaffoldにギャップが無いときは対象ギャップ数をゼロとして報告する()
        {
            var l_正解 = V_生成_ランダム配列(300, p_シード: 40);
            var l_scaffoldパス = this.V_書き出し_scaffold(C_ファイル名_scaffold_nogap_fasta, l_正解);
            var l_リードパス = this.V_書き出し_リード(C_ファイル名_reads_nogap_fq, [l_正解], p_リード長: 100);
            var l_統計 = LocalAssembler.V_充填_ギャップ(l_scaffoldパス, [(l_リードパス, string.Empty)], C_k長);
            Assert.Equal(0, l_統計.A_対象ギャップ数);
            Assert.Equal(l_正解, Get_単一配列(l_scaffoldパス));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 塩基ずつずらして切り出したリードを作る
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_リード長">リードの長さ</param>
        /// <returns>リード</returns>
        private static IEnumerable<string> Get_ずらしたリード群(string p_配列, int p_リード長)
        {
            return Enumerable.Range(0, p_配列.Length - p_リード長 + 1).Select(x => p_配列.Substring(x, p_リード長));
        }

        /// <summary>
        /// pair 情報の無い単独読み取りとして、配列群を読取証拠のリストへ変換する
        /// </summary>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>読取証拠のリスト</returns>
        private static List<読取証拠> Get_証拠(IEnumerable<string> p_配列群)
        {
            return[..p_配列群.Select(x => new 読取証拠(x, string.Empty))];
        }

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
        /// scaffold を FASTA として書き出す
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_配列">書き出す配列</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_scaffold(string p_ファイル名, string p_配列)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using var l_書き込み = new FastaWriter(l_パス);
            l_書き込み.V_書き込み(C_項目_SCAFFOLD1, p_配列);
            return l_パス;
        }

        /// <summary>
        /// ゲノムを覆うリードを FASTQ として書き出す
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_ゲノム群">元になるゲノム</param>
        /// <param name="p_リード長">リード長</param>
        /// <returns>書き出したパス</returns>
        private string V_書き出し_リード(string p_ファイル名, IEnumerable<string> p_ゲノム群, int p_リード長)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using var l_書き込み = new StreamWriter(l_パス);
            var l_連番 = 0;
            foreach (var l_ゲノム in p_ゲノム群)
            {
                for (var l_ゲノムの位置 = 0; l_ゲノムの位置 + p_リード長 <= l_ゲノム.Length; l_ゲノムの位置++)
                {
                    l_書き込み.WriteLine($"@r{l_連番}");
                    l_書き込み.WriteLine(l_ゲノム.Substring(l_ゲノムの位置, p_リード長));
                    l_書き込み.WriteLine(C_FASTQ品質区切り);
                    l_書き込み.WriteLine(new string('I', p_リード長));
                    l_連番++;
                }
            }

            return l_パス;
        }

        /// <summary>
        /// 書き出し_リードペア
        /// </summary>
        /// <param name="p_接頭辞"></param>
        /// <param name="p_順リード"></param>
        /// <param name="p_逆リード"></param>
        /// <returns></returns>
        private (string A_順リード, string A_逆リード) V_書き出し_リードペア(string p_接頭辞, IReadOnlyList<string> p_順リード, IReadOnlyList<string> p_逆リード)
        {
            Assert.Equal(p_順リード.Count, p_逆リード.Count);
            var l_パス1 = Path.Combine(this._作業ディレクトリ, p_接頭辞 + C_ファイル名_1_fq);
            var l_パス2 = Path.Combine(this._作業ディレクトリ, p_接頭辞 + C_ファイル名_2_fq);
            using var l_書き込み1 = new StreamWriter(l_パス1);
            using var l_書き込み2 = new StreamWriter(l_パス2);
            for (var l_順リードの番号 = 0; l_順リードの番号 < p_順リード.Count; l_順リードの番号++)
            {
                l_書き込み1.WriteLine($"@pair{l_順リードの番号}/1\n{p_順リード[l_順リードの番号]}\n+\n{new string('I', p_順リード[l_順リードの番号].Length)}");
                l_書き込み2.WriteLine($"@pair{l_順リードの番号}/2\n{p_逆リード[l_順リードの番号]}\n+\n{new string('I', p_逆リード[l_順リードの番号].Length)}");
            }

            return (l_パス1, l_パス2);
        }

        /// <summary>
        /// FASTA から 1 本だけの配列を読み込む
        /// </summary>
        /// <param name="p_パス">読み込むパス</param>
        /// <returns>読み込んだ配列</returns>
        private static string Get_単一配列(string p_パス)
        {
            using var l_読み込み = new FastaReader(p_パス);
            Assert.True(l_読み込み.Has続き());
            return l_読み込み.Get_次の配列().A_配列;
        }

        #endregion
    }
}
