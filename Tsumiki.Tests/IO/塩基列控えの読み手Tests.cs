using System.Globalization;
using System.Text;
using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Cores.Scaffolding;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Tests.Utility;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.IO
{
    /// <summary>
    /// 控えから読む読み手が、控えを使わずに FASTQ を読んだときと同じ結果を返すことの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class 塩基列控えの読み手Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの接頭辞
        /// </summary>
        private const string C_作業ディレクトリの接頭辞 = "tsumiki_bases_reader_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 控えの置き場所の名前
        /// </summary>
        private const string C_項目_bases = "bases";

        /// <summary>
        /// FASTQ からの索引の置き場所の名前
        /// </summary>
        private const string C_項目_fastq = "fastq";

        /// <summary>
        /// 控えからの索引の置き場所の名前
        /// </summary>
        private const string C_項目_cache = "cache";

        /// <summary>
        /// 控えから門つきで数えた索引の置き場所の名前
        /// </summary>
        private const string C_項目_gate = "gate";

        /// <summary>
        /// FASTQ から門つきで数えた索引の置き場所の名前
        /// </summary>
        private const string C_項目_gate_fastq = "gate_fastq";

        /// <summary>
        /// 1 本のリードのファイル名
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// ペアの R1 のファイル名
        /// </summary>
        private const string C_ファイル名_pair_1_fq = "pair_1.fq";

        /// <summary>
        /// ペアの R2 のファイル名
        /// </summary>
        private const string C_ファイル名_pair_2_fq = "pair_2.fq";

        /// <summary>
        /// FASTQ から読んだときの scaffold のファイル名
        /// </summary>
        private const string C_ファイル名_fastq_fasta = "fastq.fasta";

        /// <summary>
        /// 控えから読んだときの scaffold のファイル名
        /// </summary>
        private const string C_ファイル名_cache_fasta = "cache.fasta";

        /// <summary>
        /// scaffold の名前
        /// </summary>
        private const string C_項目_scaffold1 = "scaffold1";

        /// <summary>
        /// FASTQ の品質の区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

        /// <summary>
        /// リード名の頭
        /// </summary>
        private const string C_リード名の頭 = "@p";

        /// <summary>
        /// 食い違わせたリード名の頭
        /// </summary>
        private const string C_食い違うリード名の頭 = "@x";

        /// <summary>
        /// R1 の印
        /// </summary>
        private const string C_R1の印 = "/1";

        /// <summary>
        /// R2 の印
        /// </summary>
        private const string C_R2の印 = "/2";

        /// <summary>
        /// 高い品質の文字
        /// </summary>
        private const char C_高い品質 = 'I';

        /// <summary>
        /// 低い品質の文字 (Phred 2)
        /// </summary>
        private const char C_低い品質 = '#';

        /// <summary>
        /// Phred のオフセット
        /// </summary>
        private const int C_Phredオフセット = 33;

        /// <summary>
        /// 数える k-mer の長さ
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 数えたあとに掛けるカットオフ
        /// </summary>
        private const ulong C_カットオフ = 2UL;

        #endregion

        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの接頭辞 + Guid.NewGuid().ToString(C_GUID書式));

        /// <summary>
        /// 元の実行時引数
        /// </summary>
        private readonly Parameters _元の設定 = ConfigurationManager.A_実行時引数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを用意する
        /// </summary>
        public 塩基列控えの読み手Tests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ID 付きでも、1 回目 (FASTQ を読みながら控えを作る) も 2 回目 (控え) も FastqReader と同じ ID と塩基列を返し、塩基だけの読み手が作った控えからも ID を返す
        /// </summary>
        /// <param name="p_Isオンメモリ">中間データをメモリに置くか</param>
        /// <param name="p_Is塩基だけで作る">控えを塩基だけの読み手で作るか</param>
        [Theory]
        [InlineData(false, false)]
        [InlineData(true, false)]
        [InlineData(false, true)]
        public void V_ID付きでも控えからFastqReaderと同じIDと塩基列を返す(bool p_Isオンメモリ, bool p_Is塩基だけで作る)
        {
            中間データ置き場.A_Is有効 = p_Isオンメモリ;
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_reads_fq);
            List<(string A_ID, string A_配列, string A_クオリティ)> l_リード群 = [
                ("@r0 1:N:0:1", "ACGT", "IIII"),
                ("@r1/1", "NNACGTNN", "IIII#III"),
                ("@ｒ２ 日本語", "acgtACGT", "IIIIIIII"),
                ("@r3", "ACGTRYKM", "IIIIIIII"),
                ("@r4", new string('G', 5000) + "C", new string('I', 5001)),
            ];
            this.V_書く_FASTQ(l_パス, l_リード群);
            List<(string A_ID, string A_配列)> l_期待 = [.. Get_FastqReaderの記録(l_パス)];
            List<(string A_ID, string A_配列)> l_一回目 = p_Is塩基だけで作る ? [.. 塩基列控え.Get_塩基列(l_パス).Select(static x => (string.Empty, x))] : [.. 塩基列控え.Get_ID付き塩基列(l_パス)];
            Assert.True(塩基列控え.Has控え(l_パス));
            List<(string A_ID, string A_配列)> l_二回目 = [.. 塩基列控え.Get_ID付き塩基列(l_パス)];
            Assert.Equal(l_期待, l_二回目);
            Assert.Equal(l_期待.Select(static x => x.A_配列), 塩基列控え.Get_塩基列(l_パス));
            if (!p_Is塩基だけで作る)
            {
                Assert.Equal(l_期待, l_一回目);
            }
        }

        /// <summary>
        /// 品質の文字がどれも下限以上のときだけ控えの塩基列を返し、控えが無ければ返さない
        /// </summary>
        [Fact]
        public void V_品質の下限を満たすときだけ控えの塩基列を返す()
        {
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_reads_fq);
            this.V_書く_FASTQ(l_パス, [("@r0", "ACGTA", "IIIII"), ("@r1", "ACGTA", "II#II")]);
            Assert.Null(塩基列控え.Get_品質の下限を満たす控えの塩基列(l_パス, C_低い品質));
            _ = 塩基列控え.Get_塩基列(l_パス).Count();
            Assert.Equal(["ACGTA", "ACGTA"], 塩基列控え.Get_品質の下限を満たす控えの塩基列(l_パス, C_低い品質)!);
            Assert.Null(塩基列控え.Get_品質の下限を満たす控えの塩基列(l_パス, C_低い品質 + 1));
        }

        /// <summary>
        /// k-mer の数えが、門なし同士・門つき同士で控えから読んでも FASTQ から読んでも同じ (品質の下限より下の塩基があれば FASTQ を読む)
        /// </summary>
        /// <param name="p_品質カットオフ">品質の下限 (Phred)</param>
        /// <param name="p_Is低い品質あり">Phred 2 の塩基を混ぜるか</param>
        /// <param name="p_Is控えを使う">控えから読むはずか</param>
        [Theory]
        [InlineData(1, false, true)]
        [InlineData(1, true, true)]
        [InlineData(3, true, false)]
        [InlineData(20, false, true)]
        public void V_数えは控えからでもFASTQからでも同じ(int p_品質カットオフ, bool p_Is低い品質あり, bool p_Is控えを使う)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 4, A_クオリティカットオフ = p_品質カットオフ };
            var l_ゲノム = Get_ランダム配列(2_000, 2_026_1216);
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_reads_fq);
            List<(string A_ID, string A_配列, string A_クオリティ)> l_リード群 = [];
            for (var l_インデックス = 0; l_インデックス < 300; l_インデックス++)
            {
                var l_クオリティ = new StringBuilder(new string(C_高い品質, 80));
                if (p_Is低い品質あり && l_インデックス % 7 == 0)
                {
                    l_クオリティ[10 + (l_インデックス % 50)] = C_低い品質;
                }

                l_リード群.Add((C_リード名の頭 + l_インデックス.ToString(CultureInfo.InvariantCulture), l_ゲノム.Substring(l_インデックス * 5 % (l_ゲノム.Length - 80), 80), l_クオリティ.ToString()));
            }

            this.V_書く_FASTQ(l_パス, l_リード群);
            using var l_FASTQから = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_fastq)).FullName, C_k長);
            KmerCounting.V_読込_リードファイル(l_パス, l_FASTQから, C_Phredオフセット);
            using var l_門つきFASTQから = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate_fastq)).FullName, C_k長);
            KmerCounting.V_読込_リードファイル群_門つき([(l_パス, C_Phredオフセット)], l_門つきFASTQから);
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            _ = 塩基列控え.Get_塩基列(l_パス).Count();
            Assert.Equal(p_Is控えを使う, 塩基列控え.Get_品質の下限を満たす控えの塩基列(l_パス, C_Phredオフセット + p_品質カットオフ) is not null);
            using var l_控えから = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_cache)).FullName, C_k長);
            KmerCounting.V_読込_リードファイル(l_パス, l_控えから, C_Phredオフセット);
            using var l_門つき控えから = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_gate)).FullName, C_k長);
            KmerCounting.V_読込_リードファイル群_門つき([(l_パス, C_Phredオフセット)], l_門つき控えから);
            Assert.True(l_門つき控えから.A_門で落とした数 > 0L);
            Assert.Equal(l_門つきFASTQから.A_門で落とした数, l_門つき控えから.A_門で落とした数);
            Assert.Equal(l_FASTQから.Get_出現回数ヒストグラム().ToList(), l_控えから.Get_出現回数ヒストグラム().ToList());
            Assert.Equal(l_門つきFASTQから.Get_出現回数ヒストグラム().ToList(), l_門つき控えから.Get_出現回数ヒストグラム().ToList());
            Assert.Equal(l_FASTQから.Get_出現回数ヒストグラム().OrderBy(static x => x.Key).ToList(), l_門つき控えから.Get_出現回数ヒストグラム().OrderBy(static x => x.Key).ToList());
            TrustedKmerIndex[] l_索引群 = [l_FASTQから, l_控えから, l_門つきFASTQから, l_門つき控えから];
            foreach (var l_索引 in l_索引群)
            {
                l_索引.V_適用_カットオフ(C_カットオフ);
            }

            Assert.Equal(l_FASTQから.A_出現回数ヒストグラム.ToList(), l_控えから.A_出現回数ヒストグラム.ToList());
            Assert.Equal(l_門つきFASTQから.A_出現回数ヒストグラム.ToList(), l_門つき控えから.A_出現回数ヒストグラム.ToList());
            foreach (var (_, l_配列, _) in l_リード群)
            {
                var l_塩基列 = Util.V_変換_塩基列(l_配列);
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + C_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    if (!l_塩基列.AsSpan(l_塩基列の位置, C_k長).Contains(Consts.無効な塩基))
                    {
                        Assert.Equal(l_FASTQから.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)), l_控えから.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)));
                        Assert.Equal(l_FASTQから.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)), l_門つき控えから.Get_カバレッジ(l_塩基列.AsSpan(l_塩基列の位置, C_k長)));
                    }
                }
            }
        }

        /// <summary>
        /// read-mapping のペアの並びが、控えから読んでも FASTQ から読んでも同じで、ID が食い違う組は 1 本ずつ、余りは 1 本ずつ (R1 の余りが先) になる
        /// </summary>
        /// <param name="p_食い違う位置">R2 の ID を食い違わせる位置、無ければ -1</param>
        /// <param name="p_R1の余り">R1 だけにある本数</param>
        /// <param name="p_R2の余り">R2 だけにある本数</param>
        [Theory]
        [InlineData(-1, 0, 0)]
        [InlineData(5, 0, 0)]
        [InlineData(-1, 3, 0)]
        [InlineData(-1, 0, 3)]
        [InlineData(0, 2, 0)]
        public void V_read_mappingのペアは控えからでもFASTQからでも同じ(int p_食い違う位置, int p_R1の余り, int p_R2の余り)
        {
            var (l_R1, l_R2, l_配列1, l_配列2) = this.V_書く_ペア(12, p_食い違う位置, p_R1の余り, p_R2の余り, 1);
            List<(string A_順リード, string A_逆リード)> l_期待 = [];
            var l_組数 = Math.Min(l_配列1.Count, l_配列2.Count);
            for (var l_組 = 0; l_組 < l_組数; l_組++)
            {
                if (l_組 == p_食い違う位置)
                {
                    l_期待.Add((l_配列1[l_組], string.Empty));
                    l_期待.Add((l_配列2[l_組], string.Empty));
                }
                else
                {
                    l_期待.Add((l_配列1[l_組], l_配列2[l_組]));
                }
            }

            l_期待.AddRange(l_配列1.Skip(l_組数).Select(static x => (x, string.Empty)));
            l_期待.AddRange(l_配列2.Skip(l_組数).Select(static x => (x, string.Empty)));
            List<(string A_順リード, string A_逆リード)> l_FASTQから = [.. ContigMaker.Get_ペアリード列(l_R1, l_R2)];
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            _ = 塩基列控え.Get_塩基列(l_R1).Count();
            _ = 塩基列控え.Get_塩基列(l_R2).Count();
            List<(string A_順リード, string A_逆リード)> l_控えから = [.. ContigMaker.Get_ペアリード列(l_R1, l_R2)];
            Assert.Equal(l_期待, l_FASTQから);
            Assert.Equal(l_期待, l_控えから);
        }

        /// <summary>
        /// 合成リードが、控えから読んでも FASTQ から読んでも同じ (2 束をまたぐ)。R1 か R2 に余りがあれば、どちらから読んでも本数の食い違いで止まる
        /// </summary>
        /// <param name="p_R1の余り">R1 だけにある本数</param>
        /// <param name="p_R2の余り">R2 だけにある本数</param>
        [Theory]
        [InlineData(0, 0)]
        [InlineData(3, 0)]
        [InlineData(0, 3)]
        public void V_合成リードは控えからでもFASTQからでも同じ(int p_R1の余り, int p_R2の余り)
        {
            var l_ゲノム = Get_ランダム配列(3_000, 2_026_1217);
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 2 };
            using var l_索引 = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, C_項目_fastq)).FullName, C_k長);
            var l_ゲノムの塩基列 = Util.V_変換_塩基列(l_ゲノム);
            for (var l_ゲノムの塩基列の位置 = 0; l_ゲノムの塩基列の位置 + C_k長 <= l_ゲノムの塩基列.Length; l_ゲノムの塩基列の位置++)
            {
                for (var l_回 = 0; l_回 < 3; l_回++)
                {
                    l_索引.V_登録(l_ゲノムの塩基列.AsSpan(l_ゲノムの塩基列の位置, C_k長));
                }
            }

            _ = l_索引.V_カットオフ(p_カットオフ: 2UL);
            var l_R1 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_1_fq);
            var l_R2 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_2_fq);
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群1 = [];
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群2 = [];
            for (var l_インデックス = 0; l_インデックス < 6_500; l_インデックス++)
            {
                var l_始め = l_インデックス * 7 % (l_ゲノム.Length - 300);
                var l_名前 = C_リード名の頭 + l_インデックス.ToString(CultureInfo.InvariantCulture);
                l_群1.Add((l_名前 + C_R1の印, l_ゲノム.Substring(l_始め, 100), new string(C_高い品質, 100)));
                l_群2.Add((l_名前 + C_R2の印, Util.V_逆相補(l_ゲノム.Substring(l_始め + 200, 100)), new string(C_高い品質, 100)));
            }

            this.V_書く_FASTQ(l_R1, l_群1.Take(l_群1.Count - p_R2の余り));
            this.V_書く_FASTQ(l_R2, l_群2.Take(l_群2.Count - p_R1の余り));
            if (p_R1の余り + p_R2の余り > 0)
            {
                Assert.IsType<InvalidDataException>(Assert.Throws<AggregateException>(() => SuperReadJoiner.Get_合成リード(l_R1, l_R2, l_索引, C_k長, out _)).Flatten().InnerException);
                塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
                _ = 塩基列控え.Get_塩基列(l_R1).Count();
                _ = 塩基列控え.Get_塩基列(l_R2).Count();
                Assert.IsType<InvalidDataException>(Assert.Throws<AggregateException>(() => SuperReadJoiner.Get_合成リード(l_R1, l_R2, l_索引, C_k長, out _)).Flatten().InnerException);
                return;
            }

            var l_FASTQから = SuperReadJoiner.Get_合成リード(l_R1, l_R2, l_索引, C_k長, out var l_FASTQからの統計);
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            _ = 塩基列控え.Get_塩基列(l_R1).Count();
            _ = 塩基列控え.Get_塩基列(l_R2).Count();
            var l_控えから = SuperReadJoiner.Get_合成リード(l_R1, l_R2, l_索引, C_k長, out var l_控えからの統計);
            Assert.True(l_FASTQから.Count > 0);
            Assert.Equal(l_FASTQからの統計, l_控えからの統計);
            Assert.Equal(l_FASTQから.Select(static x => x.A_配列), l_控えから.Select(static x => x.A_配列));
            Assert.Equal(l_FASTQから.Select(static x => string.Join(',', x.A_カバレッジ)), l_控えから.Select(static x => string.Join(',', x.A_カバレッジ)));
        }

        /// <summary>
        /// 局所組み立てが、控えから読んでも FASTQ から読んでも同じ (ID が揃う、全部食い違う、同じ ID のペアが 2 組ある)
        /// </summary>
        /// <param name="p_場合">0: ID が揃う、1: R2 の ID が全部食い違う、2: 先頭の 2 組が同じ ID</param>
        [Theory]
        [InlineData(0)]
        [InlineData(1)]
        [InlineData(2)]
        public void V_局所組み立ては控えからでもFASTQからでも同じ(int p_場合)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 2 };
            var l_左 = Get_ランダム配列(300, 601);
            var l_充填 = Get_ランダム配列(100, 602);
            var l_右 = Get_ランダム配列(300, 603);
            var l_正解 = l_左 + l_充填 + l_右;
            var l_ギャップ入り = l_左 + new string('N', l_充填.Length) + l_右;
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群1 = [];
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群2 = [];
            for (var l_左の位置 = l_左.Length - 40; l_左の位置 <= l_左.Length + l_充填.Length - 10; l_左の位置 += 3)
            {
                var l_番号 = p_場合 == 2 && l_群1.Count == 1 ? 0 : l_群1.Count;
                var l_名前 = C_リード名の頭 + l_番号.ToString(CultureInfo.InvariantCulture);
                l_群1.Add((l_名前 + C_R1の印, l_左.Substring(100 + l_群1.Count, 50), new string(C_高い品質, 50)));
                l_群2.Add(((p_場合 == 1 ? C_食い違うリード名の頭 + l_番号.ToString(CultureInfo.InvariantCulture) : l_名前) + C_R2の印, l_正解.Substring(l_左の位置, 50), new string(C_高い品質, 50)));
            }

            var l_R1 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_1_fq);
            var l_R2 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_2_fq);
            this.V_書く_FASTQ(l_R1, l_群1);
            this.V_書く_FASTQ(l_R2, l_群2);
            var l_FASTQからのscaffold = this.V_書く_scaffold(C_ファイル名_fastq_fasta, l_ギャップ入り);
            var l_控えからのscaffold = this.V_書く_scaffold(C_ファイル名_cache_fasta, l_ギャップ入り);
            var l_FASTQから = LocalAssembler.V_充填_ギャップ(l_FASTQからのscaffold, [(l_R1, l_R2)], C_k長);
            塩基列控え.A_置き場所 = Path.Combine(this._作業ディレクトリ, C_項目_bases);
            _ = 塩基列控え.Get_塩基列(l_R1).Count();
            _ = 塩基列控え.Get_塩基列(l_R2).Count();
            var l_控えから = LocalAssembler.V_充填_ギャップ(l_控えからのscaffold, [(l_R1, l_R2)], C_k長);
            Assert.Equal(l_FASTQから, l_控えから);
            Assert.Equal(Get_単一配列(l_FASTQからのscaffold), Get_単一配列(l_控えからのscaffold));
            if (p_場合 == 0)
            {
                Assert.Equal(1, l_控えから.A_埋めたギャップ数);
                Assert.Equal(l_正解, Get_単一配列(l_控えからのscaffold));
            }
        }

        /// <summary>
        /// 控えと設定を元に戻し、作業ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            塩基列控え.V_全消去();
            塩基列控え.A_置き場所 = null;
            中間データ置き場.A_Is有効 = false;
            中間データ置き場.V_消去();
            ConfigurationManager.A_実行時引数 = this._元の設定;
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 控えを通さずに FastqReader で読んだ ID と塩基列
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID, string A_配列)> Get_FastqReaderの記録(string p_パス)
        {
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                var (l_ID, l_配列, _) = l_読み込み.Get_次のレコード();
                yield return (l_ID, l_配列);
            }
        }

        /// <summary>
        /// 乱数の塩基配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns></returns>
        private static string Get_ランダム配列(int p_長さ, int p_シード)
        {
            var l_乱数 = new Random(p_シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// FASTA の先頭の配列
        /// </summary>
        /// <param name="p_パス">FASTA のパス</param>
        /// <returns></returns>
        private static string Get_単一配列(string p_パス)
        {
            using var l_読み込み = new FastaReader(p_パス);
            Assert.True(l_読み込み.Has続き());
            return l_読み込み.Get_次の配列().A_配列;
        }

        /// <summary>
        /// ID・塩基列・品質の組を FASTQ に書く
        /// </summary>
        /// <param name="p_パス">書くパス</param>
        /// <param name="p_リード群">ID・塩基列・品質の組</param>
        private void V_書く_FASTQ(string p_パス, IEnumerable<(string A_ID, string A_配列, string A_クオリティ)> p_リード群)
        {
            Assert.StartsWith(this._作業ディレクトリ, p_パス, StringComparison.Ordinal);
            using var l_書き込み = new StreamWriter(p_パス);
            foreach (var (l_ID, l_配列, l_クオリティ) in p_リード群)
            {
                l_書き込み.WriteLine(l_ID);
                l_書き込み.WriteLine(l_配列);
                l_書き込み.WriteLine(C_FASTQ品質区切り);
                l_書き込み.WriteLine(l_クオリティ);
            }
        }

        /// <summary>
        /// 乱数の塩基配列のペアを書く (R2 の ID を 1 か所食い違わせ、片方にだけ余りを足せる)
        /// </summary>
        /// <param name="p_組数">両方にある組の数</param>
        /// <param name="p_食い違う位置">R2 の ID を食い違わせる位置、無ければ -1</param>
        /// <param name="p_R1の余り">R1 だけにある本数</param>
        /// <param name="p_R2の余り">R2 だけにある本数</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns>R1 と R2 のパスと、それぞれの塩基列</returns>
        private (string A_R1, string A_R2, List<string> A_配列1, List<string> A_配列2) V_書く_ペア(int p_組数, int p_食い違う位置, int p_R1の余り, int p_R2の余り, int p_シード)
        {
            var l_乱数 = new Random(p_シード);
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群1 = [];
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群2 = [];
            for (var l_組 = 0; l_組 < p_組数 + Math.Max(p_R1の余り, p_R2の余り); l_組++)
            {
                var l_名前 = l_組.ToString(CultureInfo.InvariantCulture);
                var l_長さ1 = 30 + l_乱数.Next(20);
                var l_長さ2 = 30 + l_乱数.Next(20);
                if (l_組 < p_組数 + p_R1の余り)
                {
                    l_群1.Add((C_リード名の頭 + l_名前 + C_R1の印, Get_ランダム配列(l_長さ1, l_乱数.Next()), new string(C_高い品質, l_長さ1)));
                }

                if (l_組 < p_組数 + p_R2の余り)
                {
                    l_群2.Add(((l_組 == p_食い違う位置 ? C_食い違うリード名の頭 : C_リード名の頭) + l_名前 + C_R2の印, Get_ランダム配列(l_長さ2, l_乱数.Next()), new string(C_高い品質, l_長さ2)));
                }
            }

            var l_R1 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_1_fq);
            var l_R2 = Path.Combine(this._作業ディレクトリ, C_ファイル名_pair_2_fq);
            this.V_書く_FASTQ(l_R1, l_群1);
            this.V_書く_FASTQ(l_R2, l_群2);
            return (l_R1, l_R2, [.. l_群1.Select(static x => x.A_配列)], [.. l_群2.Select(static x => x.A_配列)]);
        }

        /// <summary>
        /// 1 本の scaffold を FASTA に書く
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_配列">配列</param>
        /// <returns>書いたパス</returns>
        private string V_書く_scaffold(string p_ファイル名, string p_配列)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using var l_書き込み = new FastaWriter(l_パス);
            l_書き込み.V_書き込み(C_項目_scaffold1, p_配列);
            return l_パス;
        }

        #endregion
    }
}
