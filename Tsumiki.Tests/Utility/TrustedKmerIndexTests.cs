using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 信頼できる k-mer 集合 (TrustedKmerIndex) の登録・カットオフ・問い合わせの検証
    /// </summary>
    public class TrustedKmerIndexTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki trusted kmer tests
        /// </summary>
        private const string C_項目_tsumiki_trusted_kmer_tests = "tsumiki_trusted_kmer_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 塩基配列 ACGTACGT
        /// </summary>
        private const string C_塩基配列_ACGTACGT = "ACGTACGT";

        /// <summary>
        /// 塩基配列 TTTTTTTT
        /// </summary>
        private const string C_塩基配列_TTTTTTTT = "TTTTTTTT";

        /// <summary>
        /// 塩基配列 GGGGCCCC
        /// </summary>
        private const string C_塩基配列_GGGGCCCC = "GGGGCCCC";

        /// <summary>
        /// 塩基配列 AAAAAAAA
        /// </summary>
        private const string C_塩基配列_AAAAAAAA = "AAAAAAAA";

        /// <summary>
        /// 塩基配列 TTTTGGGG
        /// </summary>
        private const string C_塩基配列_TTTTGGGG = "TTTTGGGG";

        /// <summary>
        /// 塩基配列 ACGGTCATTGAC
        /// </summary>
        private const string C_塩基配列_ACGGTCATTGAC = "ACGGTCATTGAC";

        /// <summary>
        /// 塩基配列 ACGGTCATTGACCTA
        /// </summary>
        private const string C_塩基配列_ACGGTCATTGACCTA = "ACGGTCATTGACCTA";

        /// <summary>
        /// 塩基配列 GCTAAAGACAATTACATAACATAC
        /// </summary>
        private const string C_塩基配列_GCTAAAGACAATTACATAACATAC = "GCTAAAGACAATTACATAACATAC";

        /// <summary>
        /// ファイル名 reads fq
        /// </summary>
        private const string C_ファイル名_reads_fq = "reads.fq";

        /// <summary>
        /// FASTQ のリード名
        /// </summary>
        private const string C_FASTQリード名 = "@r0";

        /// <summary>
        /// FASTQ 品質区切り
        /// </summary>
        private const string C_FASTQ品質区切り = "+";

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
        public TrustedKmerIndexTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_trusted_kmer_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 索引は渡された k で数え、広域の設定の k には左右されない
        /// </summary>
        [Fact]
        public void V_索引は広域のkではなく渡したkで数える()
        {
            const int l_k長 = 9;
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 31,
                A_スレッド数 = 1
            };
            var l_パス = Path.Combine(this._作業ディレクトリ, C_ファイル名_reads_fq);
            File.WriteAllLines(l_パス, [C_FASTQリード名, C_塩基配列_GCTAAAGACAATTACATAACATAC, C_FASTQ品質区切り, new string('I', C_塩基配列_GCTAAAGACAATTACATAACATAC.Length)]);
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, l_k長);
            KmerCounting.V_読込_リードファイル(l_パス, l_インデックス, 33);
            l_インデックス.V_適用_カットオフ(1UL);
            var l_kmer群 = l_インデックス.Get_信頼kmer一覧().ToList();
            Assert.Equal(l_k長, l_インデックス.A_k長);
            Assert.Equal(31, ConfigurationManager.A_実行時引数.A_k長);
            Assert.InRange(l_kmer群.Count, 1, C_塩基配列_GCTAAAGACAATTACATAACATAC.Length - l_k長 + 1);
            Assert.All(l_kmer群, x => Assert.Equal(l_k長, x.Length));
            Assert.True(l_インデックス.Haskmer(Util.V_変換_塩基列(C_塩基配列_GCTAAAGACAATTACATAACATAC[..l_k長])));
        }

        /// <summary>
        /// 大量の曖昧候補を展開せず、観測済み k-mer だけを残す
        /// </summary>
        [Fact]
        public void V_曖昧展開_上限超過を除外()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 8,
                A_スレッド数 = 1
            };
            using var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_候補 = Enumerable.Range(0, 8).Select(_ => new byte[] { 1, 2, 3, 4 }).ToArray();
            l_索引.V_登録_曖昧塩基あり(l_候補, 0);
            l_索引.V_登録(V_変換_塩基ID列(C_塩基配列_ACGTACGT));
            _ = l_索引.V_カットオフ(1UL);
            Assert.Single(l_索引.Get_信頼kmer一覧());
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
        /// 挿入した k-mer はどちらの向きで問い合わせても含まれ、未挿入の k-mer は含まれない
        /// </summary>
        [Fact]
        public void V_挿入したkmerはどちらの向きでも含まれ未挿入のkmerは含まれない()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 8,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_inserted = V_変換_塩基ID列(C_塩基配列_ACGTACGT);
            var l_revComp = V_変換_塩基ID列(Util.V_逆相補(C_塩基配列_ACGTACGT));
            var l_neverInserted = V_変換_塩基ID列(C_塩基配列_TTTTTTTT);
            for (var l_内側のインデックス = 0; l_内側のインデックス < 5; l_内側のインデックス++)
            {
                l_インデックス.V_登録(l_inserted.AsSpan());
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.True(l_インデックス.Haskmer(l_inserted));
            Assert.True(l_インデックス.Haskmer(l_revComp));
            Assert.False(l_インデックス.Haskmer(l_neverInserted));
        }

        /// <summary>
        /// カットオフ未満の k-mer は除外される
        /// </summary>
        [Fact]
        public void V_カットオフ未満のkmerは除外される()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 8,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_belowThreshold = V_変換_塩基ID列(C_塩基配列_GGGGCCCC);
            l_インデックス.V_登録(l_belowThreshold.AsSpan());
            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.False(l_インデックス.Haskmer(l_belowThreshold));
        }

        /// <summary>
        /// カバレッジは、順鎖と逆鎖のカウントを合算する
        /// </summary>
        [Fact]
        public void V_カバレッジは順鎖と逆鎖のカウントを合算する()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 8,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_forward = V_変換_塩基ID列(C_塩基配列_ACGTACGT);
            var l_revComp = V_変換_塩基ID列(Util.V_逆相補(C_塩基配列_ACGTACGT));
            for (var l_内側のインデックス = 0; l_内側のインデックス < 3; l_内側のインデックス++)
            {
                l_インデックス.V_登録(l_forward.AsSpan());
            }

            for (var l_内側のインデックス = 0; l_内側のインデックス < 2; l_内側のインデックス++)
            {
                l_インデックス.V_登録(l_revComp.AsSpan());
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.Equal(5UL, l_インデックス.Get_カバレッジ(l_forward));
            Assert.Equal(5UL, l_インデックス.Get_カバレッジ(l_revComp));
        }

        /// <summary>
        /// 存在しない k-mer のカバレッジは 0 を返す
        /// </summary>
        [Fact]
        public void V_存在しないkmerのカバレッジは0を返す()
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = 8,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            l_インデックス.V_登録(V_変換_塩基ID列(C_塩基配列_AAAAAAAA).AsSpan());
            l_インデックス.V_登録(V_変換_塩基ID列(C_塩基配列_AAAAAAAA).AsSpan());
            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.Equal(0UL, l_インデックス.Get_カバレッジ(V_変換_塩基ID列(C_塩基配列_TTTTGGGG)));
        }

        /// <summary>
        /// 長い k での正規化とカバレッジ合算が正しく行われること
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(33)]
        [InlineData(63)]
        [InlineData(64)]
        [InlineData(65)]
        public void V_kmer長が32を超えても含有判定とカバレッジが正しく動く(int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_配列 = string.Concat(Enumerable.Range(0, p_k長).Select(i => C_塩基配列_ACGGTCATTGAC[(i * 7) % 12]));
            var l_inserted = V_変換_塩基ID列(l_配列);
            var l_revComp = V_変換_塩基ID列(Util.V_逆相補(l_配列));
            var l_neverInserted = V_変換_塩基ID列(new string('T', p_k長));
            for (var l_内側のインデックス = 0; l_内側のインデックス < 3; l_内側のインデックス++)
            {
                l_インデックス.V_登録(l_inserted.AsSpan());
            }

            for (var l_内側のインデックス = 0; l_内側のインデックス < 2; l_内側のインデックス++)
            {
                l_インデックス.V_登録(l_revComp.AsSpan());
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            Assert.True(l_インデックス.Haskmer(l_inserted));
            Assert.True(l_インデックス.Haskmer(l_revComp));
            Assert.False(l_インデックス.Haskmer(l_neverInserted));
            Assert.Equal(5UL, l_インデックス.Get_カバレッジ(l_inserted));
            Assert.Equal(5UL, l_インデックス.Get_カバレッジ(l_revComp));
        }

        /// <summary>
        /// k=63 の直鎖配列で、EnumerateTrustedKmers が UInt128 経路でも正しく塩基列へ復元でき (UnpackMid) 、隣接判定 (CountOutEdges) が成立することを確認する
        /// </summary>
        [Fact]
        public void V_UInt128経路でも列挙と次数判定が正しく往復する()
        {
            const int l_k長 = 63;
            var l_配列 = string.Concat(Enumerable.Range(0, 70).Select(i => C_塩基配列_ACGGTCATTGACCTA[(i * 11) % 15]));
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_kmers = l_インデックス.Get_信頼kmer一覧().ToList();
            Assert.NotEmpty(l_kmers);
            Assert.All(l_kmers, l_kmer => Assert.Equal(l_k長, l_kmer.Length));
            Assert.All(l_kmers, l_kmer => Assert.True(l_インデックス.Haskmer(l_kmer)));
            var l_バイト列 = V_変換_塩基ID列(l_配列);
            Assert.Equal(1, l_インデックス.Get_出次数(l_バイト列.AsSpan(0, l_k長)));
            Assert.Equal(0, l_インデックス.Get_出次数(l_バイト列.AsSpan(l_バイト列.Length - l_k長, l_k長)));
            Assert.Equal(0, l_インデックス.Get_入次数(l_バイト列.AsSpan(0, l_k長)));
        }

        /// <summary>
        /// 直鎖配列の内部では出次数 1 で、末尾では 0 になる
        /// </summary>
        [Fact]
        public void V_直鎖配列の内部では出次数1で末尾では0になる()
        {
            const string l_配列 = C_塩基配列_GCTAAAGACAATTACATAACATAC;
            const int l_k長 = 8;
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_バイト列 = V_変換_塩基ID列(l_配列);
            Assert.Equal(1, l_インデックス.Get_出次数(l_バイト列.AsSpan(0, l_k長)));
            Assert.Equal(0, l_インデックス.Get_出次数(l_バイト列.AsSpan(l_バイト列.Length - l_k長, l_k長)));
        }

        /// <summary>
        /// 配列の先頭では入次数が 0 になる
        /// </summary>
        [Fact]
        public void V_配列の先頭では入次数が0になる()
        {
            const string l_配列 = C_塩基配列_GCTAAAGACAATTACATAACATAC;
            const int l_k長 = 8;
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_バイト列 = V_変換_塩基ID列(l_配列);
            Assert.Equal(0, l_インデックス.Get_入次数(l_バイト列.AsSpan(0, l_k長)));
        }

        /// <summary>
        /// 除去は、両方の向き (順鎖・逆鎖) を取り除く
        /// </summary>
        [Fact]
        public void V_除去は両方の向きを取り除く()
        {
            const string l_配列 = C_塩基配列_GCTAAAGACAATTACATAACATAC;
            const int l_k長 = 8;
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_kmer = V_変換_塩基ID列(l_配列[..l_k長]);
            var l_revComp = V_変換_塩基ID列(Util.V_逆相補(l_配列[..l_k長]));
            Assert.True(l_インデックス.Haskmer(l_kmer));
            l_インデックス.V_除去(l_kmer);
            Assert.False(l_インデックス.Haskmer(l_kmer));
            Assert.False(l_インデックス.Haskmer(l_revComp));
        }

        /// <summary>
        /// 信頼できる k-mer 一覧は、期待した件数を返す
        /// </summary>
        [Fact]
        public void V_信頼kmer一覧は期待した件数を返す()
        {
            const string l_配列 = C_塩基配列_GCTAAAGACAATTACATAACATAC;
            const int l_k長 = 8;
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_count = l_インデックス.Get_信頼kmer一覧().Count();
            Assert.Equal(17, l_count);
        }

        /// <summary>
        /// 直鎖配列の唯一の開始点を見つける
        /// </summary>
        [Fact]
        public void V_直鎖配列の唯一の開始点を見つける()
        {
            const string l_配列 = C_塩基配列_GCTAAAGACAATTACATAACATAC;
            const int l_k長 = 8;
            using var l_インデックス = this.V_構築_直鎖索引(l_配列, l_k長);
            var l_バイト列 = V_変換_塩基ID列(l_配列);
            var l_firstKmers = l_インデックス.Get_開始kmer一覧();
            var l_startKmer = l_バイト列.AsSpan(0, l_k長).ToArray();
            var l_startRevComp = V_変換_塩基ID列(Util.V_逆相補(l_配列[..l_k長]));
            Assert.Contains(l_firstKmers, l_開始kmer => l_開始kmer.SequenceEqual(l_startKmer) || l_開始kmer.SequenceEqual(l_startRevComp));
        }

        /// <summary>
        /// 詰めた値で前後を辿る開始点の列挙が、k-mer ごとの判定と同じ k-mer を同じ順と向きで返すことを確かめる
        /// </summary>
        /// <param name="p_k長">k-mer 長 (小経路と中経路の端を含む)</param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(41)]
        [InlineData(64)]
        public void Get_開始kmer一覧_kmerごとの判定と一致する(int p_k長)
        {
            var l_乱数 = new Random(901);
            var l_本体 = string.Concat(Enumerable.Range(0, 3_000).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            var l_変異 = l_本体[..1_500] + (l_本体[1_500] == 'A' ? 'C' : 'A') + l_本体[1_501..2_200];
            var l_反復 = l_本体[2_400..2_700] + l_本体[100..900];
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 2
            };
            using var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_配列 in new[]
            {
                l_本体,
                l_変異,
                l_反復
            }

            )
            {
                var l_バイト列 = V_変換_塩基ID列(l_配列);
                for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_k長 <= l_バイト列.Length; l_バイト列の位置++)
                {
                    l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_k長));
                    l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            List<byte[]> l_期待 = [];
            foreach (var l_kmer in l_インデックス.Get_信頼kmer一覧())
            {
                if (l_インデックス.Is開始kmer(l_kmer))
                {
                    l_期待.Add(l_kmer);
                }

                var l_逆相補 = V_変換_塩基ID列(Util.V_逆相補(string.Concat(l_kmer.Select(x => Consts.塩基文字[x - 1]))));
                if (l_インデックス.Is開始kmer(l_逆相補))
                {
                    l_期待.Add(l_逆相補);
                }
            }

            var l_結果 = l_インデックス.Get_開始kmer一覧();
            Assert.NotEmpty(l_期待);
            Assert.Equal(l_期待.Count, l_結果.Count);
            for (var l_期待の番号 = 0; l_期待の番号 < l_期待.Count; l_期待の番号++)
            {
                Assert.Equal(l_期待[l_期待の番号], l_結果[l_期待の番号]);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列を塩基 ID 列へ変換する
        /// </summary>
        /// <param name="p_kmer">元の k-mer</param>
        /// <returns>塩基 ID 列</returns>
        private static byte[] V_変換_塩基ID列(string p_kmer)
        {
            return[..p_kmer.Select(c => c switch
            {
                'A' => Consts.塩基ID.A,
                'C' => Consts.塩基ID.C,
                'G' => Consts.塩基ID.G,
                'T' => Consts.塩基ID.T,
                _ => throw new InvalidOperationException(),
            })];
        }

        /// <summary>
        /// 長さ len の直鎖配列 (分岐なし) の全 k-mer をカットオフ以上登録する
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_kmer長">k-mer 長</param>
        /// <returns>構築した索引</returns>
        private TrustedKmerIndex V_構築_直鎖索引(string p_配列, int p_kmer長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_kmer長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_バイト列 = V_変換_塩基ID列(p_配列);
            for (var l_バイト列の位置 = 0; l_バイト列の位置 + p_kmer長 <= l_バイト列.Length; l_バイト列の位置++)
            {
                for (var l_反復回数 = 0; l_反復回数 < 3; l_反復回数++)
                {
                    l_インデックス.V_登録(l_バイト列.AsSpan(l_バイト列の位置, p_kmer長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        #endregion
    }
}
