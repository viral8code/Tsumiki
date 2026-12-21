using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Evaluation;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 複数の k のアセンブリを統合する処理の検証
    /// </summary>
    public class AssemblyMergerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki merger tests
        /// </summary>
        private const string C_項目_tsumiki_merger_tests = "tsumiki_merger_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 backbone fasta
        /// </summary>
        private const string C_ファイル名_backbone_fasta = "backbone.fasta";

        /// <summary>
        /// ファイル名 other fasta
        /// </summary>
        private const string C_ファイル名_other_fasta = "other.fasta";

        /// <summary>
        /// ファイル名 merged fasta
        /// </summary>
        private const string C_ファイル名_merged_fasta = "merged.fasta";

        /// <summary>
        /// ファイル名 backbone rc fasta
        /// </summary>
        private const string C_ファイル名_backbone_rc_fasta = "backbone_rc.fasta";

        /// <summary>
        /// ファイル名 other rc fasta
        /// </summary>
        private const string C_ファイル名_other_rc_fasta = "other_rc.fasta";

        /// <summary>
        /// 輪の配列 A
        /// </summary>
        private const string C_輪の配列A = "GATCCTAGGCATTCAGGACTTAGCA";

        /// <summary>
        /// 輪の配列 B
        /// </summary>
        private const string C_輪の配列B = "TTGACCGTAAGCTGATCGGTACCAT";

        /// <summary>
        /// A から B への橋渡しの、重なりより前の配列
        /// </summary>
        private const string C_輪の橋AB = "CCAGT";

        /// <summary>
        /// B から A への橋渡しの、重なりより前の配列
        /// </summary>
        private const string C_輪の橋BA = "AAGGTC";

        /// <summary>
        /// 輪の橋渡しの重なりの長さ
        /// </summary>
        private const int C_輪の重なり長 = 4;

        /// <summary>
        /// 名前
        /// </summary>
        private const string C_項目_名前 = "MERGED3";

        /// <summary>
        /// 環の目印を付けた名前
        /// </summary>
        private const string C_項目_環の名前 = "MERGED3_circular";

        /// <summary>
        /// 説明つきの名前
        /// </summary>
        private const string C_項目_説明つきの名前 = "SCAFFOLD2 len=500";

        /// <summary>
        /// 説明の手前に環の目印を付けた名前
        /// </summary>
        private const string C_項目_説明つきの環の名前 = "SCAFFOLD2_circular len=500";

        /// <summary>
        /// ファイル名 merged rc fasta
        /// </summary>
        private const string C_ファイル名_merged_rc_fasta = "merged_rc.fasta";

        /// <summary>
        /// 項目 merged sequence should b ion or the other
        /// </summary>
        private const string C_項目_merged_sequence_should_b_ion_or_the_other = "merged sequence should be the truth in one orientation or the other";

        /// <summary>
        /// ファイル名 backbone none fasta
        /// </summary>
        private const string C_ファイル名_backbone_none_fasta = "backbone_none.fasta";

        /// <summary>
        /// ファイル名 other none fasta
        /// </summary>
        private const string C_ファイル名_other_none_fasta = "other_none.fasta";

        /// <summary>
        /// ファイル名 merged none fasta
        /// </summary>
        private const string C_ファイル名_merged_none_fasta = "merged_none.fasta";

        /// <summary>
        /// ファイル名 backbone amb fasta
        /// </summary>
        private const string C_ファイル名_backbone_amb_fasta = "backbone_amb.fasta";

        /// <summary>
        /// ファイル名 other amb fasta
        /// </summary>
        private const string C_ファイル名_other_amb_fasta = "other_amb.fasta";

        /// <summary>
        /// ファイル名 merged amb fasta
        /// </summary>
        private const string C_ファイル名_merged_amb_fasta = "merged_amb.fasta";

        /// <summary>
        /// ファイル名 backbone end fasta
        /// </summary>
        private const string C_ファイル名_backbone_end_fasta = "backbone_end.fasta";

        /// <summary>
        /// ファイル名 other end fasta
        /// </summary>
        private const string C_ファイル名_other_end_fasta = "other_end.fasta";

        /// <summary>
        /// ファイル名 merged end fasta
        /// </summary>
        private const string C_ファイル名_merged_end_fasta = "merged_end.fasta";

        /// <summary>
        /// ファイル名 backbone chain fasta
        /// </summary>
        private const string C_ファイル名_backbone_chain_fasta = "backbone_chain.fasta";

        /// <summary>
        /// ファイル名 other chain fasta
        /// </summary>
        private const string C_ファイル名_other_chain_fasta = "other_chain.fasta";

        /// <summary>
        /// ファイル名 merged chain fasta
        /// </summary>
        private const string C_ファイル名_merged_chain_fasta = "merged_chain.fasta";

        /// <summary>
        /// ファイル名 backbone iso fasta
        /// </summary>
        private const string C_ファイル名_backbone_iso_fasta = "backbone_iso.fasta";

        /// <summary>
        /// ファイル名 other iso fasta
        /// </summary>
        private const string C_ファイル名_other_iso_fasta = "other_iso.fasta";

        /// <summary>
        /// ファイル名 merged iso fasta
        /// </summary>
        private const string C_ファイル名_merged_iso_fasta = "merged_iso.fasta";

        /// <summary>
        /// ファイル名 backbone sup fasta
        /// </summary>
        private const string C_ファイル名_backbone_sup_fasta = "backbone_sup.fasta";

        /// <summary>
        /// ファイル名 other sup fasta
        /// </summary>
        private const string C_ファイル名_other_sup_fasta = "other_sup.fasta";

        /// <summary>
        /// ファイル名 merged sup fasta
        /// </summary>
        private const string C_ファイル名_merged_sup_fasta = "merged_sup.fasta";

        /// <summary>
        /// ファイル名 backbone two fasta
        /// </summary>
        private const string C_ファイル名_backbone_two_fasta = "backbone_two.fasta";

        /// <summary>
        /// ファイル名 other two a fasta
        /// </summary>
        private const string C_ファイル名_other_two_a_fasta = "other_two_a.fasta";

        /// <summary>
        /// ファイル名 other two b fasta
        /// </summary>
        private const string C_ファイル名_other_two_b_fasta = "other_two_b.fasta";

        /// <summary>
        /// ファイル名 merged two fasta
        /// </summary>
        private const string C_ファイル名_merged_two_fasta = "merged_two.fasta";

        /// <summary>
        /// ファイル名 backbone rep fasta
        /// </summary>
        private const string C_ファイル名_backbone_rep_fasta = "backbone_rep.fasta";

        /// <summary>
        /// ファイル名 other rep fasta
        /// </summary>
        private const string C_ファイル名_other_rep_fasta = "other_rep.fasta";

        /// <summary>
        /// ファイル名 merged rep fasta
        /// </summary>
        private const string C_ファイル名_merged_rep_fasta = "merged_rep.fasta";

        /// <summary>
        /// ファイル名 backbone ovl fasta
        /// </summary>
        private const string C_ファイル名_backbone_ovl_fasta = "backbone_ovl.fasta";

        /// <summary>
        /// ファイル名 other ovl fasta
        /// </summary>
        private const string C_ファイル名_other_ovl_fasta = "other_ovl.fasta";

        /// <summary>
        /// ファイル名 merged ovl fasta
        /// </summary>
        private const string C_ファイル名_merged_ovl_fasta = "merged_ovl.fasta";

        /// <summary>
        /// ファイル名 backbone hidden fasta
        /// </summary>
        private const string C_ファイル名_backbone_hidden_fasta = "backbone_hidden.fasta";

        /// <summary>
        /// ファイル名 other hidden fasta
        /// </summary>
        private const string C_ファイル名_other_hidden_fasta = "other_hidden.fasta";

        /// <summary>
        /// ファイル名 merged hidden fasta
        /// </summary>
        private const string C_ファイル名_merged_hidden_fasta = "merged_hidden.fasta";

        /// <summary>
        /// ファイル名 backbone len fasta
        /// </summary>
        private const string C_ファイル名_backbone_len_fasta = "backbone_len.fasta";

        /// <summary>
        /// ファイル名 other len fasta
        /// </summary>
        private const string C_ファイル名_other_len_fasta = "other_len.fasta";

        /// <summary>
        /// ファイル名 merged len fasta
        /// </summary>
        private const string C_ファイル名_merged_len_fasta = "merged_len.fasta";

        /// <summary>
        /// ファイル名 backbone cn fasta
        /// </summary>
        private const string C_ファイル名_backbone_cn_fasta = "backbone_cn.fasta";

        /// <summary>
        /// ファイル名 other cn a fasta
        /// </summary>
        private const string C_ファイル名_other_cn_a_fasta = "other_cn_a.fasta";

        /// <summary>
        /// ファイル名 other cn b fasta
        /// </summary>
        private const string C_ファイル名_other_cn_b_fasta = "other_cn_b.fasta";

        /// <summary>
        /// ファイル名 merged cn none fasta
        /// </summary>
        private const string C_ファイル名_merged_cn_none_fasta = "merged_cn_none.fasta";

        /// <summary>
        /// ファイル名 merged cn fasta
        /// </summary>
        private const string C_ファイル名_merged_cn_fasta = "merged_cn.fasta";

        /// <summary>
        /// ファイル名 backbone cnfull fasta
        /// </summary>
        private const string C_ファイル名_backbone_cnfull_fasta = "backbone_cnfull.fasta";

        /// <summary>
        /// ファイル名 other cnfull a fasta
        /// </summary>
        private const string C_ファイル名_other_cnfull_a_fasta = "other_cnfull_a.fasta";

        /// <summary>
        /// ファイル名 other cnfull b fasta
        /// </summary>
        private const string C_ファイル名_other_cnfull_b_fasta = "other_cnfull_b.fasta";

        /// <summary>
        /// ファイル名 merged cnfull fasta
        /// </summary>
        private const string C_ファイル名_merged_cnfull_fasta = "merged_cnfull.fasta";

        /// <summary>
        /// ファイル名 other lenmix a fasta
        /// </summary>
        private const string C_ファイル名_other_lenmix_a_fasta = "other_lenmix_a.fasta";

        /// <summary>
        /// ファイル名 other lenmix b fasta
        /// </summary>
        private const string C_ファイル名_other_lenmix_b_fasta = "other_lenmix_b.fasta";

        /// <summary>
        /// ファイル名 merged lenmix fasta
        /// </summary>
        private const string C_ファイル名_merged_lenmix_fasta = "merged_lenmix.fasta";

        /// <summary>
        /// ファイル名 backbone fold fasta
        /// </summary>
        private const string C_ファイル名_backbone_fold_fasta = "backbone_fold.fasta";

        /// <summary>
        /// ファイル名 other fold a fasta
        /// </summary>
        private const string C_ファイル名_other_fold_a_fasta = "other_fold_a.fasta";

        /// <summary>
        /// ファイル名 other fold b fasta
        /// </summary>
        private const string C_ファイル名_other_fold_b_fasta = "other_fold_b.fasta";

        /// <summary>
        /// ファイル名 merged fold fasta
        /// </summary>
        private const string C_ファイル名_merged_fold_fasta = "merged_fold.fasta";

        /// <summary>
        /// 読み誤りの片の先頭 (この後ろに G の連続を置く)
        /// </summary>
        private const string C_読み誤りの片の頭 = "GC";

        /// <summary>
        /// アンカー k 長
        /// </summary>
        private const int C_アンカーk長 = 31;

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
        public AssemblyMergerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_merger_tests + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 確定した橋渡しが始まりの配列へ戻って輪になったら、最後の重なりの分だけ先頭を削って環として返し、橋渡しの場所もずらす
        /// </summary>
        [Fact]
        public void Get_連結配列_輪になったら最後の重なりを削って環にする()
        {
            var l_骨格 = new List<string> { C_輪の配列A, C_輪の配列B };
            var l_橋AB = C_輪の橋AB + C_輪の配列B[..C_輪の重なり長];
            var l_橋BA = C_輪の橋BA + C_輪の配列A[..C_輪の重なり長];
            var l_確定 = new Dictionary<int, Tsumiki.Models.Scaffolding.橋渡し候補>
            {
                [0] = new(0, 2, l_橋AB, 21, C_輪の重なり長),
                [2] = new(2, 0, l_橋BA, 21, C_輪の重なり長),
            };
            List<(int A_開始, int A_終了, int A_始点)> l_場所 = [];
            var (l_配列, _, l_Is環) = AssemblyMerger.Get_連結配列(0, l_骨格, [(string.Empty, string.Empty), (string.Empty, string.Empty)], l_確定, new bool[2], l_場所);
            Assert.True(l_Is環);
            Assert.Equal(C_輪の配列A[C_輪の重なり長..] + l_橋AB + C_輪の配列B[C_輪の重なり長..] + l_橋BA, l_配列);
            Assert.Equal([(C_輪の配列A.Length - C_輪の重なり長, C_輪の配列A.Length - C_輪の重なり長 + l_橋AB.Length, 0), (l_配列.Length - l_橋BA.Length, l_配列.Length, 2)], l_場所);
        }

        /// <summary>
        /// 輪にならない鎖は、今までどおり先頭を削らず、環にしない
        /// </summary>
        [Fact]
        public void Get_連結配列_輪にならない鎖は環にしない()
        {
            var l_骨格 = new List<string> { C_輪の配列A, C_輪の配列B };
            var l_橋AB = C_輪の橋AB + C_輪の配列B[..C_輪の重なり長];
            var l_確定 = new Dictionary<int, Tsumiki.Models.Scaffolding.橋渡し候補>
            {
                [0] = new(0, 2, l_橋AB, 21, C_輪の重なり長),
            };
            List<(int A_開始, int A_終了, int A_始点)> l_場所 = [];
            var (l_配列, _, l_Is環) = AssemblyMerger.Get_連結配列(0, l_骨格, [(string.Empty, string.Empty), (string.Empty, string.Empty)], l_確定, new bool[2], l_場所);
            Assert.False(l_Is環);
            Assert.Equal(C_輪の配列A + l_橋AB + C_輪の配列B[C_輪の重なり長..], l_配列);
        }

        /// <summary>
        /// 環の目印は、説明があればその手前に付ける
        /// </summary>
        [Fact]
        public void Get_環の名前_説明の手前に目印を付ける()
        {
            Assert.Equal(C_項目_環の名前, AssemblyMerger.Get_環の名前(C_項目_名前));
            Assert.Equal(C_項目_説明つきの環の名前, AssemblyMerger.Get_環の名前(C_項目_説明つきの名前));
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
        /// 骨格が途切れている箇所を、別の k の配列が跨いでいる場合
        /// </summary>
        [Fact]
        public void V_別のkが骨格の切れ目を跨ぐと繋いで元の配列に戻る()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 601);
            var l_中間 = V_生成_乱数配列(400, p_シード: 602);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 603);
            var l_真の配列 = l_左 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_fasta, 63, l_左, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.True(l_繋いだか);
            var l_結果 = V_読み込み_配列群(l_出力);
            _ = Assert.Single(l_結果);
            Assert.Equal(l_真の配列, l_結果[0]);
        }

        /// <summary>
        /// 橋渡しした配列の場所を返し、その始点を見送ると繋がないこと
        /// </summary>
        [Fact]
        public void V_橋渡しの場所を返し見送った橋渡しは繋がない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 611);
            var l_中間 = V_生成_乱数配列(400, p_シード: 612);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 613);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_fasta, 63, l_左, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_fasta, 31, l_左 + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_fasta);
            List<(string A_配列名, int A_開始, int A_終了, int A_始点)> l_場所 = [];
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1, p_橋渡しの場所: l_場所));
            var l_橋渡し = Assert.Single(l_場所);
            var l_結果 = V_読み込み_配列群(l_出力)[0];
            Assert.Equal(l_左 + l_中間 + l_右, l_結果);
            Assert.InRange(l_橋渡し.A_開始, 0, l_左.Length);
            Assert.InRange(l_橋渡し.A_終了, l_左.Length + l_中間.Length, l_結果.Length);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1, p_見送る始点: new HashSet<int> { l_橋渡し.A_始点 }) && V_読み込み_配列群(l_出力).Count == 1);
        }

        /// <summary>
        /// 骨格側の片方が逆向きに出力されていても、向きを揃えて繋げること
        /// </summary>
        [Fact]
        public void V_骨格の片方が逆相補でも正しく繋がる()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 611);
            var l_中間 = V_生成_乱数配列(300, p_シード: 612);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 613);
            var l_真の配列 = l_左 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_rc_fasta, 63, l_左, Util.V_逆相補(l_右));
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_rc_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_rc_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.True(l_繋いだか);
            var l_結果 = V_読み込み_配列群(l_出力);
            _ = Assert.Single(l_結果);
            Assert.True(l_結果[0] == l_真の配列 || l_結果[0] == Util.V_逆相補(l_真の配列), C_項目_merged_sequence_should_b_ion_or_the_other);
        }

        /// <summary>
        /// 鎖の先頭の骨格配列が逆向きで、末尾が順向きでも、確定した橋渡しを辿って 1 本に書き出すこと
        /// </summary>
        [Fact]
        public void V_鎖の先頭が逆向きでも1本に書き出す()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 621);
            var l_中間 = V_生成_乱数配列(300, p_シード: 622);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 623);
            var l_真の配列 = l_左 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_rc_fasta, 63, Util.V_逆相補(l_左), l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_rc_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_rc_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = Assert.Single(V_読み込み_配列群(l_出力));
            Assert.True(l_結果 == l_真の配列 || l_結果 == Util.V_逆相補(l_真の配列), C_項目_merged_sequence_should_b_ion_or_the_other);
        }

        /// <summary>
        /// 骨格配列の端に、未確認の繋ぎ目で次の contig と重なる短い片が付いていても、片を外して繋ぐこと
        /// </summary>
        /// <param name="p_Is逆向き">片の付いた骨格配列を逆相補で置くか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_端の短い片を外して繋ぐ(bool p_Is逆向き)
        {
            var (l_左, l_中間, l_右) = (V_生成_乱数配列(5_000, p_シード: 631), V_生成_乱数配列(300, p_シード: 632), V_生成_乱数配列(5_000, p_シード: 633));
            var l_真の配列 = l_左 + l_中間 + l_右;
            var l_片の付いた配列 = l_真の配列.Substring(5_290, 151) + Consts.未確認の繋ぎ目 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_左, p_Is逆向き ? Util.V_逆相補_曖昧塩基あり(l_片の付いた配列) : l_片の付いた配列);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = Assert.Single(V_読み込み_配列群(l_出力));
            Assert.True(l_結果 == l_真の配列 || l_結果 == Util.V_逆相補(l_真の配列), C_項目_merged_sequence_should_b_ion_or_the_other);
        }

        /// <summary>
        /// 繋がなかった側の端の短い片は、外さずに元どおり書き出すこと
        /// </summary>
        /// <param name="p_Is逆向き">片の付いた骨格配列を逆相補で置くか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_繋がなかった端の片は戻す(bool p_Is逆向き)
        {
            var (l_左, l_中間, l_右) = (V_生成_乱数配列(5_000, p_シード: 641), V_生成_乱数配列(300, p_シード: 642), V_生成_乱数配列(5_000, p_シード: 643));
            var l_片 = V_生成_乱数配列(10, p_シード: 644) + l_左[..141];
            var l_片の付いた配列 = l_片 + Consts.未確認の繋ぎ目 + l_左;
            var l_期待 = l_片の付いた配列 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, p_Is逆向き ? Util.V_逆相補_曖昧塩基あり(l_片の付いた配列) : l_片の付いた配列, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_左 + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = Assert.Single(V_読み込み_配列群(l_出力));
            Assert.True(l_結果 == l_期待 || l_結果 == Util.V_逆相補_曖昧塩基あり(l_期待), C_項目_merged_sequence_should_b_ion_or_the_other);
        }

        /// <summary>
        /// 骨格配列の端の短い片が、未確認の繋ぎ目の向こうとほとんど重ならなければ、片を外さず今までどおり繋がないこと
        /// </summary>
        [Fact]
        public void V_隣と重ならない端の片は外さない()
        {
            var (l_左, l_中間, l_右, l_片) = (V_生成_乱数配列(5_000, p_シード: 651), V_生成_乱数配列(300, p_シード: 652), V_生成_乱数配列(5_000, p_シード: 653), V_生成_乱数配列(150, p_シード: 654));
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_左, l_片 + Consts.未確認の繋ぎ目 + l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_左 + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 骨格配列の端の片が、内側の端の近くに同じ塩基の長い連続 (読み誤り) を持てば、手前と半分重ならなくても外して繋ぐこと
        /// </summary>
        /// <param name="p_連続の長さ">片の内側の端の近くに置く G の連続の長さ</param>
        /// <param name="p_期待">繋ぐか</param>
        [Theory]
        [InlineData(17, true)]
        [InlineData(16, false)]
        public void V_内側の端に同じ塩基の長い連続がある片は外して繋ぐ(int p_連続の長さ, bool p_期待)
        {
            var l_左 = V_置換_塩基(V_生成_乱数配列(5_000, p_シード: 661), 5_000 - 57, Consts.塩基コード.A);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 662);
            var l_真の配列 = l_左 + l_右;
            var l_片 = C_読み誤りの片の頭 + new string(Consts.塩基コード.G, p_連続の長さ) + l_左[^57..] + l_右[..74];
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_左 + Consts.未確認の繋ぎ目 + l_片, l_左[^134..] + l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.Equal(p_期待, AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            if (p_期待)
            {
                Assert.Equal(l_真の配列, Assert.Single(V_読み込み_配列群(l_出力)));
            }
        }

        /// <summary>
        /// 長い配列に含まれ、長い配列だけでコピー数が足りている短い配列だけを、重複した短い配列として返すこと
        /// </summary>
        /// <param name="p_コピー数">どの k-mer にも答える期待コピー数</param>
        /// <param name="p_期待">重複した短い配列とみなす番号 (無ければ空)</param>
        [Theory]
        [InlineData(1, new[] { 1 })]
        [InlineData(2, new int[0])]
        public void V_長い配列と重複した短い配列だけを返す(int p_コピー数, int[] p_期待)
        {
            var l_長い = V_生成_乱数配列(600, p_シード: 671);
            var l_別の長い = V_生成_乱数配列(1_000, p_シード: 673);
            List<string> l_配列群 = [l_長い, l_長い[100..400], V_生成_乱数配列(300, p_シード: 672), l_別の長い, l_別の長い[..500]];
            var l_結果 = AssemblyMerger.Get_重複した短い配列(l_配列群, C_アンカーk長, (_, _) => p_コピー数);
            Assert.Equal(p_期待, l_結果.Order());
        }

        /// <summary>
        /// 端から 40 bp までの読み誤りは数えずに、長い配列と重複した短い配列とみなすこと
        /// </summary>
        /// <param name="p_先頭の誤り">短い配列の先頭に付ける G の数</param>
        /// <param name="p_末尾の誤り">短い配列の末尾に付ける C の数</param>
        /// <param name="p_期待">重複した短い配列とみなす番号 (無ければ空)</param>
        [Theory]
        [InlineData(21, 0, new[] { 1 })]
        [InlineData(0, 34, new[] { 1 })]
        [InlineData(40, 40, new[] { 1 })]
        [InlineData(41, 0, new int[0])]
        [InlineData(0, 41, new int[0])]
        public void V_端の読み誤りは数えずに重複とみなす(int p_先頭の誤り, int p_末尾の誤り, int[] p_期待)
        {
            var l_長い = V_置換_塩基(V_置換_塩基(V_生成_乱数配列(600, p_シード: 674), 99, Consts.塩基コード.A), 300, Consts.塩基コード.A);
            var l_短い = new string(Consts.塩基コード.G, p_先頭の誤り) + l_長い[100..300] + new string(Consts.塩基コード.C, p_末尾の誤り);
            var l_結果 = AssemblyMerger.Get_重複した短い配列([l_長い, l_短い], C_アンカーk長, (_, _) => 1);
            Assert.Equal(p_期待, l_結果.Order());
        }

        /// <summary>
        /// 端の長い配列に無い部分に同じ塩基が 7 以上続くときだけ、その端を数えずに重複とみなすこと
        /// </summary>
        /// <param name="p_先頭">短い配列の先頭に付ける配列</param>
        /// <param name="p_末尾">短い配列の末尾に付ける配列</param>
        /// <param name="p_期待">重複した短い配列とみなす番号 (無ければ空)</param>
        [Theory]
        [InlineData("TACGTACGTACGTACGTACGT", "", new int[0])]
        [InlineData("TACGTAGGGGGGGTACGTACT", "", new[] { 1 })]
        [InlineData("TACGTAGGGGGGTACGTACTT", "", new int[0])]
        [InlineData("", "GTACGTACGTACGTACGTACG", new int[0])]
        [InlineData("", "GTACGTCCCCCCCGTACGTAC", new[] { 1 })]
        public void V_端の違いが同じ塩基の長い連続でなければ重複とみなさない(string p_先頭, string p_末尾, int[] p_期待)
        {
            var l_長い = V_置換_塩基(V_置換_塩基(V_生成_乱数配列(600, p_シード: 674), 99, Consts.塩基コード.A), 300, Consts.塩基コード.A);
            var l_結果 = AssemblyMerger.Get_重複した短い配列([l_長い, p_先頭 + l_長い[100..300] + p_末尾], C_アンカーk長, (_, _) => 1);
            Assert.Equal(p_期待, l_結果.Order());
        }

        /// <summary>
        /// 跨いでいる配列が無ければ何もしないこと
        /// </summary>
        [Fact]
        public void V_跨ぐ配列が無ければ何もしない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 621);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 622);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_none_fasta, 63, l_左, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_none_fasta, 31, l_左, l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_none_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.False(l_繋いだか);
            Assert.False(File.Exists(l_出力));
        }

        /// <summary>
        /// 反復配列のせいで行き先が 2 つある場合は繋がないこと
        /// </summary>
        [Fact]
        public void V_行き先が2つ有り得るときは繋がない()
        {
            var l_共通の左 = V_生成_乱数配列(5_000, p_シード: 631);
            var l_右候補1 = V_生成_乱数配列(5_000, p_シード: 632);
            var l_右候補2 = V_生成_乱数配列(5_000, p_シード: 633);
            var l_中間 = V_生成_乱数配列(200, p_シード: 634);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_amb_fasta, 63, l_共通の左, l_右候補1, l_右候補2);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_amb_fasta, 31, l_共通の左 + l_中間 + l_右候補1, l_共通の左 + l_中間 + l_右候補2);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_amb_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.False(l_繋いだか);
        }

        /// <summary>
        /// 正しい相手を示す配列が骨格の端の配列と合わなくても、行き先の競合になって別の相手とは繋がないこと
        /// </summary>
        [Fact]
        public void V_端の配列が合わない橋渡しも競合になり繋がない()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 901);
            var l_B = V_生成_乱数配列(5_000, p_シード: 902);
            var l_C = V_生成_乱数配列(5_000, p_シード: 903);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, l_B, V_置換_先頭(l_C, 300, 20));
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A[^1_000..] + l_B, l_A + l_C);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 正しい相手を示す配列が骨格の端まで届かなくても、行き先の競合になって別の相手とは繋がないこと
        /// </summary>
        [Fact]
        public void V_端まで届かない橋渡しも競合になり繋がない()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 911);
            var l_B = V_生成_乱数配列(5_000, p_シード: 912);
            var l_C = V_生成_乱数配列(5_000, p_シード: 913);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, l_B, V_生成_乱数配列(300, p_シード: 914) + l_C);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A[^1_000..] + l_B, l_A[^100..] + l_C);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 骨格の端の配列と合わない橋渡しだけでは繋がないこと
        /// </summary>
        [Fact]
        public void V_端の配列が合わない橋渡しだけでは繋がない()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 921);
            var l_C = V_生成_乱数配列(5_000, p_シード: 923);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, V_置換_先頭(l_C, 300, 20));
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A + l_C);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 競合する橋渡しが無ければ、端の配列が乱れた骨格配列があっても今までどおり繋ぐこと
        /// </summary>
        [Fact]
        public void V_競合する橋渡しが無ければ繋ぐ()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 931);
            var l_B = V_生成_乱数配列(5_000, p_シード: 932);
            var l_C = V_生成_乱数配列(5_000, p_シード: 933);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, l_B, V_置換_先頭(l_C, 300, 20));
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A[^1_000..] + l_B);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_A + l_B || x == Util.V_逆相補(l_A + l_B));
        }

        /// <summary>
        /// 骨格の端までの配列と両側とも合わない配列は、行き先の競合にしないこと
        /// </summary>
        [Fact]
        public void V_両側とも端の配列が合わない橋渡しは競合にしない()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 941);
            var l_B = V_生成_乱数配列(5_000, p_シード: 942);
            var l_C = V_生成_乱数配列(5_000, p_シード: 943);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, l_B, V_置換_先頭(l_C, 300, 20));
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A[^1_000..] + l_B, l_A[..4_700] + V_生成_乱数配列(500, p_シード: 944) + l_C);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_A + l_B || x == Util.V_逆相補(l_A + l_B));
        }

        /// <summary>
        /// 骨格配列に端から入り、その続きと合わないまま途中から別の骨格配列へ出る配列は、行き先の競合になって繋がないこと
        /// </summary>
        [Fact]
        public void V_入って途中から出る配列は競合になり繋がない()
        {
            var (l_P, l_Q, l_S, l_T, l_R) = V_生成_反復の途中で切れた並び(951);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_P + l_R[..200], l_R[150..] + l_T, l_Q, l_S);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_P[^200..] + l_R + l_T[..200], l_P[4_000..] + l_R + l_Q[..1_000]);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 骨格配列に途中から入り、その手前と合わないまま端から別の骨格配列へ出る配列も、行き先の競合になって繋がないこと
        /// </summary>
        [Fact]
        public void V_途中から入って出る配列も競合になり繋がない()
        {
            var (l_P, l_Q, l_S, l_T, l_R) = V_生成_反復の途中で切れた並び(961);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_P + l_R[..200], l_R[150..] + l_T, l_Q, l_S);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_P[^200..] + l_R + l_T[..200], l_S[4_000..] + l_R + l_T[..1_000]);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
        }

        /// <summary>
        /// 通り抜ける配列が無ければ、反復の途中で切れた骨格配列を今までどおり繋ぐこと
        /// </summary>
        [Fact]
        public void V_通り抜ける配列が無ければ繋ぐ()
        {
            var (l_P, l_Q, l_S, l_T, l_R) = V_生成_反復の途中で切れた並び(971);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_P + l_R[..200], l_R[150..] + l_T, l_Q, l_S);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_P[^200..] + l_R + l_T[..200]);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_P + l_R + l_T || x == Util.V_逆相補(l_P + l_R + l_T));
        }

        /// <summary>
        /// 骨格配列に端点に使う最小長以上触れてから別の骨格配列へ出る配列は、行き先の競合にしないこと
        /// </summary>
        [Fact]
        public void V_長く触れてから出る配列は競合にしない()
        {
            var (l_P, l_Q, _, l_T, l_R) = V_生成_反復の途中で切れた並び(991);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_P + l_R[..200], l_R[150..] + l_T, l_Q);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_R[20..280], l_P[4_000..] + l_R + l_T[..1_000] + l_Q[..1_000]);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_P + l_R + l_T || x == Util.V_逆相補(l_P + l_R + l_T));
        }

        /// <summary>
        /// 短い骨格配列を端から端まで辿って次へ進む配列は、行き先の競合にしないこと
        /// </summary>
        [Fact]
        public void V_短い骨格配列を端まで辿る配列は競合にしない()
        {
            var l_A = V_生成_乱数配列(5_000, p_シード: 981);
            var l_B = V_生成_乱数配列(600, p_シード: 982);
            var l_C = V_生成_乱数配列(5_000, p_シード: 983);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_end_fasta, 63, l_A, l_B, l_C);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_end_fasta, 31, l_A + l_B + l_C);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_end_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            _ = Assert.Single(l_結果);
            Assert.True(l_結果[0] == l_A + l_B + l_C || l_結果[0] == Util.V_逆相補(l_A + l_B + l_C));
        }

        /// <summary>
        /// 3 本を 2 箇所で繋ぐ連鎖
        /// </summary>
        [Fact]
        public void V_連鎖する3本を1回の統合で全て繋ぐ()
        {
            var l_先頭配列 = V_生成_乱数配列(4_000, p_シード: 641);
            var l_g1 = V_生成_乱数配列(200, p_シード: 642);
            var l_中間配列 = V_生成_乱数配列(4_000, p_シード: 643);
            var l_g2 = V_生成_乱数配列(200, p_シード: 644);
            var l_末尾配列 = V_生成_乱数配列(4_000, p_シード: 645);
            var l_真の配列 = l_先頭配列 + l_g1 + l_中間配列 + l_g2 + l_末尾配列;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_chain_fasta, 63, l_先頭配列, l_中間配列, l_末尾配列);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_chain_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_chain_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.True(l_繋いだか);
            var l_結果 = V_読み込み_配列群(l_出力);
            _ = Assert.Single(l_結果);
            Assert.Equal(l_真の配列, l_結果[0]);
        }

        /// <summary>
        /// 繋がらなかった骨格配列も、統合結果から失われないこと
        /// </summary>
        [Fact]
        public void V_繋がらなかった骨格配列も出力に残る()
        {
            var l_左 = V_生成_乱数配列(4_000, p_シード: 651);
            var l_中間 = V_生成_乱数配列(200, p_シード: 652);
            var l_右 = V_生成_乱数配列(4_000, p_シード: 653);
            var l_孤立 = V_生成_乱数配列(3_000, p_シード: 654);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_iso_fasta, 63, l_左, l_右, l_孤立);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_iso_fasta, 31, l_左 + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_iso_fasta);
            var l_繋いだか = AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1);
            Assert.True(l_繋いだか);
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Equal(2, l_結果.Count);
            Assert.Contains(l_結果, x => x == l_左 + l_中間 + l_右);
            Assert.Contains(l_結果, x => x == l_孤立 || x == Util.V_逆相補(l_孤立));
        }

        /// <summary>
        /// 既定では、1 つの k だけが主張する隣接は採らないこと
        /// </summary>
        [Fact]
        public void V_支持するkが1つだけの接合は既定では採用しない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 671);
            var l_中間 = V_生成_乱数配列(300, p_シード: 672);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 673);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_sup_fasta, 63, l_左, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_sup_fasta, 31, l_左 + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_sup_fasta);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力));
        }

        /// <summary>
        /// 2 つの k が同じ隣接を主張していれば採ること
        /// </summary>
        [Fact]
        public void V_独立した2つのkが一致すれば採用する()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 681);
            var l_中間 = V_生成_乱数配列(300, p_シード: 682);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 683);
            var l_真の配列 = l_左 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_two_fasta, 63, l_左, l_右);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_two_a_fasta, 31, l_真の配列);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_two_b_fasta, 41, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_two_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, l_出力));
            Assert.Equal(l_真の配列, V_読み込み_配列群(l_出力)[0]);
        }

        /// <summary>
        /// 他の k の配列が骨格配列の端へ届く長さが 170 bp 未満なら繋がず、170 bp なら繋ぐこと
        /// </summary>
        /// <param name="p_届き">他の k の配列が、左の骨格配列の端より手前に持つ長さ</param>
        /// <param name="p_期待">繋ぐか</param>
        [Theory]
        [InlineData(169, false)]
        [InlineData(170, true)]
        public void V_端への届きが足りない支持だけでは繋がない(int p_届き, bool p_期待)
        {
            var (l_左, l_中間, l_右) = (V_生成_乱数配列(5_000, p_シード: 1_101), V_生成_乱数配列(300, p_シード: 1_102), V_生成_乱数配列(5_000, p_シード: 1_103));
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_sup_fasta, 63, l_左, l_右);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_sup_fasta, 31, l_左[^p_届き..] + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_sup_fasta);
            Assert.Equal(p_期待, AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            if (p_期待)
            {
                Assert.Equal(l_左 + l_中間 + l_右, Assert.Single(V_読み込み_配列群(l_出力)));
            }
        }

        /// <summary>
        /// 支持した配列のうち 1 本が両側の骨格配列の端へ十分に届けば、ほかの k の配列の届きが短くても繋ぐこと
        /// </summary>
        /// <param name="p_長い方の届き">k=41 の配列が、左の骨格配列の端より手前に持つ長さ</param>
        /// <param name="p_期待">繋ぐか</param>
        [Theory]
        [InlineData(1_000, true)]
        [InlineData(120, false)]
        public void V_支持のうち1本が端へ十分届けば繋ぐ(int p_長い方の届き, bool p_期待)
        {
            var (l_左, l_中間, l_右) = (V_生成_乱数配列(5_000, p_シード: 1_111), V_生成_乱数配列(300, p_シード: 1_112), V_生成_乱数配列(5_000, p_シード: 1_113));
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_two_fasta, 63, l_左, l_右);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_two_a_fasta, 31, l_左[^100..] + l_中間 + l_右);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_two_b_fasta, 41, l_左[^p_長い方の届き..] + l_中間 + l_右);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_two_fasta);
            Assert.Equal(p_期待, AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, l_出力));
            if (p_期待)
            {
                Assert.Equal(l_左 + l_中間 + l_右, Assert.Single(V_読み込み_配列群(l_出力)));
            }
        }

        /// <summary>
        /// 骨格の末端が他の骨格にも現れる反復で終わり、一意なアンカーが末端より内側に下がっても、その区間を二重に挟まずに繋ぐこと
        /// </summary>
        [Fact]
        public void V_末端の反復でアンカーが内側に下がっても区間を重複させない()
        {
            var l_左の固有 = V_生成_乱数配列(4_000, p_シード: 691);
            var l_反復 = V_生成_乱数配列(300, p_シード: 692);
            var l_中間 = V_生成_乱数配列(250, p_シード: 693);
            var l_右 = V_生成_乱数配列(4_000, p_シード: 694);
            var l_別の場所 = V_生成_乱数配列(3_000, p_シード: 695);
            var l_真の配列 = l_左の固有 + l_反復 + l_中間 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_rep_fasta, 63, l_左の固有 + l_反復, l_右, l_反復 + l_別の場所);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_rep_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_rep_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_真の配列 || x == Util.V_逆相補(l_真の配列));
        }

        /// <summary>
        /// 2 本の骨格が末端と先頭で重なっているときは、重なりを 1 回だけにして繋ぐこと
        /// </summary>
        [Fact]
        public void V_重なって隣接する骨格は重なりを1回だけにして繋ぐ()
        {
            var l_左の固有 = V_生成_乱数配列(4_000, p_シード: 701);
            var l_重なり = V_生成_乱数配列(120, p_シード: 702);
            var l_右の固有 = V_生成_乱数配列(4_000, p_シード: 703);
            var l_真の配列 = l_左の固有 + l_重なり + l_右の固有;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_ovl_fasta, 63, l_左の固有 + l_重なり, l_重なり + l_右の固有);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_ovl_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_ovl_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            _ = Assert.Single(l_結果);
            Assert.True(l_結果[0] == l_真の配列 || l_結果[0] == Util.V_逆相補(l_真の配列));
        }

        /// <summary>
        /// 長い骨格配列の末端と同じ配列を持つ短い骨格配列があっても、その長い配列を跨いで重複させないこと
        /// </summary>
        [Fact]
        public void V_短い骨格配列が末端を隠しても長い配列を跨いで重複させない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 711);
            var l_隙間1 = V_生成_乱数配列(200, p_シード: 712);
            var l_中央 = V_生成_乱数配列(5_000, p_シード: 713);
            var l_隙間2 = V_生成_乱数配列(200, p_シード: 714);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 715);
            var l_真の配列 = l_左 + l_隙間1 + l_中央 + l_隙間2 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_hidden_fasta, 63, l_左, l_中央, l_右, l_中央[..150], l_中央[^150..]);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_hidden_fasta, 31, l_真の配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_hidden_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            Assert.Contains(l_結果, x => x == l_真の配列 || x == Util.V_逆相補(l_真の配列));
            Assert.Equal(l_真の配列.Length + 300, l_結果.Sum(x => x.Length));
        }

        /// <summary>
        /// 統合は成功し、隙間を埋めて繋いだ配列と、繋ぐ相手の無い孤立した配列をそのまま出し、総延長は骨格に埋めた隙間を足した長さになること
        /// </summary>
        [Fact]
        public void Get_統合結果の総延長は骨格を下回らない()
        {
            var l_先頭配列 = V_生成_乱数配列(4_000, p_シード: 661);
            var l_g = V_生成_乱数配列(150, p_シード: 662);
            var l_中間配列 = V_生成_乱数配列(4_000, p_シード: 663);
            var l_孤立 = V_生成_乱数配列(2_000, p_シード: 664);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_len_fasta, 63, l_先頭配列, l_中間配列, l_孤立);
            var l_他 = this.V_書き込み_アセンブリ(C_ファイル名_other_len_fasta, 31, l_先頭配列 + l_g + l_中間配列);
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_len_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他], C_アンカーk長, l_出力, p_必要な独立支持数: 1));
            var l_結果 = V_読み込み_配列群(l_出力);
            var l_繋いだ配列 = l_先頭配列 + l_g + l_中間配列;
            Assert.Equal(2, l_結果.Count);
            Assert.Contains(l_結果, x => x == l_繋いだ配列 || x == Util.V_逆相補(l_繋いだ配列));
            Assert.Contains(l_結果, x => x == l_孤立 || x == Util.V_逆相補(l_孤立));
            Assert.Equal(l_先頭配列.Length + l_g.Length + l_中間配列.Length + l_孤立.Length, l_結果.Sum(x => x.Length));
        }

        /// <summary>
        /// 2 コピーの反復のうち 1 コピーだけが骨格に置かれていれば、もう 1 か所の繋ぎ目に反復を置いて繋ぐこと
        /// </summary>
        [Fact]
        public void V_コピー数に余裕のある反復を挟む繋ぎ目は繋ぐ()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 721);
            var l_反復 = V_生成_乱数配列(250, p_シード: 722);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 723);
            var l_別の場所 = V_生成_乱数配列(3_000, p_シード: 724) + l_反復 + V_生成_乱数配列(3_000, p_シード: 725);
            var l_真の配列 = l_左 + l_反復 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_cn_fasta, 63, l_左, l_右, l_別の場所);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_cn_a_fasta, 31, l_真の配列);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_cn_b_fasta, 41, l_真の配列);
            var l_期待コピー数 = Get_期待コピー数(l_反復, 2);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_cn_none_fasta)));
            var l_出力 = Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_cn_fasta);
            Assert.True(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, l_出力, l_期待コピー数));
            Assert.Contains(V_読み込み_配列群(l_出力), x => x == l_真の配列 || x == Util.V_逆相補(l_真の配列));
        }

        /// <summary>
        /// 反復のコピーが骨格に既に期待コピー数だけ置かれていれば、それ以上は置かないこと
        /// </summary>
        [Fact]
        public void V_コピー数を使い切った反復を挟む繋ぎ目は繋がない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 731);
            var l_反復 = V_生成_乱数配列(250, p_シード: 732);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 733);
            var l_別の場所1 = V_生成_乱数配列(3_000, p_シード: 734) + l_反復 + V_生成_乱数配列(3_000, p_シード: 735);
            var l_別の場所2 = V_生成_乱数配列(3_000, p_シード: 736) + l_反復 + V_生成_乱数配列(3_000, p_シード: 737);
            var l_真の配列 = l_左 + l_反復 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_cnfull_fasta, 63, l_左, l_右, l_別の場所1, l_別の場所2);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_cnfull_a_fasta, 31, l_真の配列);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_cnfull_b_fasta, 41, l_真の配列);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_cnfull_fasta), Get_期待コピー数(l_反復, 2)));
        }

        /// <summary>
        /// 反復を挟む繋ぎ目で、k によって繋ぎ長が食い違うときは繋がないこと
        /// </summary>
        [Fact]
        public void V_kの間で繋ぎ長が揃わない反復の繋ぎ目は繋がない()
        {
            var l_左 = V_生成_乱数配列(5_000, p_シード: 741);
            var l_反復 = V_生成_乱数配列(250, p_シード: 742);
            var l_挿入 = V_生成_乱数配列(60, p_シード: 743);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 744);
            var l_別の場所 = V_生成_乱数配列(3_000, p_シード: 745) + l_反復 + V_生成_乱数配列(3_000, p_シード: 746);
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_len_fasta, 63, l_左, l_右, l_別の場所);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_lenmix_a_fasta, 31, l_左 + l_反復 + l_右);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_lenmix_b_fasta, 41, l_左 + l_反復 + l_挿入 + l_右);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_lenmix_fasta), Get_期待コピー数(l_反復, 2)));
        }

        /// <summary>
        /// 骨格配列の末端がゲノム中では複数コピーあるのに骨格に 1 つしか無い (畳まれた反復) なら、そこからは繋がないこと
        /// </summary>
        [Fact]
        public void V_畳まれた反復で終わる骨格配列からは反復を挟んで繋がない()
        {
            var l_左の固有 = V_生成_乱数配列(4_000, p_シード: 751);
            var l_畳まれた反復 = V_生成_乱数配列(800, p_シード: 752);
            var l_反復 = V_生成_乱数配列(250, p_シード: 753);
            var l_右 = V_生成_乱数配列(5_000, p_シード: 754);
            var l_別の場所 = V_生成_乱数配列(3_000, p_シード: 755) + l_反復 + V_生成_乱数配列(3_000, p_シード: 756);
            var l_真の配列 = l_左の固有 + l_畳まれた反復 + l_反復 + l_右;
            var l_骨格 = this.V_書き込み_アセンブリ(C_ファイル名_backbone_fold_fasta, 63, l_左の固有 + l_畳まれた反復, l_右, l_別の場所);
            var l_他1 = this.V_書き込み_アセンブリ(C_ファイル名_other_fold_a_fasta, 31, l_真の配列);
            var l_他2 = this.V_書き込み_アセンブリ(C_ファイル名_other_fold_b_fasta, 41, l_真の配列);
            var l_反復のkmer = Get_kmer集合(l_反復);
            var l_畳まれたkmer = Get_kmer集合(l_畳まれた反復);
            Assert.False(AssemblyMerger.Is成功_統合(l_骨格, [l_骨格, l_他1, l_他2], C_アンカーk長, Path.Combine(this._作業ディレクトリ, C_ファイル名_merged_fold_fasta), (l_配列, l_位置) => Get_期待コピー数(l_配列, l_位置, l_反復のkmer, l_畳まれたkmer)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 反復に含まれる k-mer の期待コピー数
        /// </summary>
        /// <param name="p_配列"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_反復のkmer"></param>
        /// <param name="p_畳まれたkmer"></param>
        /// <returns></returns>
        private static int Get_期待コピー数(string p_配列, int p_位置, HashSet<string> p_反復のkmer, HashSet<string> p_畳まれたkmer)
        {
            var l_kmer = p_配列.Substring(p_位置, C_アンカーk長);
            return p_反復のkmer.Contains(l_kmer) || p_畳まれたkmer.Contains(l_kmer) ? 2 : 1;
        }

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_シード">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string V_生成_乱数配列(int p_長さ, int p_シード)
        {
            var l_乱数 = new Random(p_シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 真の並びが P R Q と S R T (R は 300 bp の反復) になる乱数配列を作る
        /// </summary>
        /// <param name="p_シード">P のシード (Q・S・T・R は続きの番号)</param>
        /// <returns></returns>
        private static (string A_P, string A_Q, string A_S, string A_T, string A_R) V_生成_反復の途中で切れた並び(int p_シード)
        {
            return (V_生成_乱数配列(5_000, p_シード: p_シード), V_生成_乱数配列(5_000, p_シード: p_シード + 1), V_生成_乱数配列(5_000, p_シード: p_シード + 2), V_生成_乱数配列(5_000, p_シード: p_シード + 3), V_生成_乱数配列(300, p_シード: p_シード + 4));
        }

        /// <summary>
        /// 配列の先頭を、決まった間隔で別の塩基に置き換える
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_長さ">置き換える範囲の長さ</param>
        /// <param name="p_間隔">置き換える塩基の間隔</param>
        /// <returns>置き換えた配列</returns>
        private static string V_置換_先頭(string p_配列, int p_長さ, int p_間隔)
        {
            var l_文字 = p_配列.ToCharArray();
            for (var l_位置 = p_間隔 >> 1; l_位置 < p_長さ; l_位置 += p_間隔)
            {
                l_文字[l_位置] = l_文字[l_位置] == 'A' ? 'C' : 'A';
            }

            return new string(l_文字);
        }

        /// <summary>
        /// 配列の 1 か所の塩基を置き換える
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_位置">置き換える位置</param>
        /// <param name="p_塩基">置き換え後の塩基</param>
        /// <returns>置き換えた配列</returns>
        private static string V_置換_塩基(string p_配列, int p_位置, char p_塩基)
        {
            var l_文字 = p_配列.ToCharArray();
            l_文字[p_位置] = p_塩基;
            return new string(l_文字);
        }

        /// <summary>
        /// 配列を FASTA として書き出し、アセンブリの実行結果として返す
        /// </summary>
        /// <param name="p_ファイル名">ファイル名</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">書き出す配列</param>
        /// <returns>アセンブリの実行結果</returns>
        private アセンブリ実行結果 V_書き込み_アセンブリ(string p_ファイル名, int p_k長, params string[] p_配列群)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_ファイル名);
            using (var l_ライター = new FastaWriter(l_パス))
            {
                var l_通し番号 = 1;
                foreach (var l_配列 in p_配列群)
                {
                    l_ライター.V_書き込み($"NODE{l_通し番号++}", l_配列);
                }
            }

            return new アセンブリ実行結果(p_k長, l_パス, l_パス, null, 2UL, 20.0D);
        }

        /// <summary>
        /// 配列の k-mer を両方の向きで集める
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <returns>k-mer の集合</returns>
        private static HashSet<string> Get_kmer集合(string p_配列)
        {
            HashSet<string> l_集合 = [];
            foreach (var l_向き in new[]
            {
                p_配列,
                Util.V_逆相補(p_配列)
            }

            )
            {
                for (var l_向きの位置 = 0; l_向きの位置 + C_アンカーk長 <= l_向き.Length; l_向きの位置++)
                {
                    _ = l_集合.Add(l_向き.Substring(l_向きの位置, C_アンカーk長));
                }
            }

            return l_集合;
        }

        /// <summary>
        /// 反復の k-mer だけを指定のコピー数、それ以外を 1 コピーと答える期待コピー数
        /// </summary>
        /// <param name="p_反復">複数コピーの配列</param>
        /// <param name="p_コピー数">反復のコピー数</param>
        /// <returns>期待コピー数を返す関数</returns>
        private static Func<string, int, int> Get_期待コピー数(string p_反復, int p_コピー数)
        {
            var l_反復のkmer = Get_kmer集合(p_反復);
            return (p_配列, p_位置) => l_反復のkmer.Contains(p_配列.Substring(p_位置, C_アンカーk長)) ? p_コピー数 : 1;
        }

        /// <summary>
        /// FASTA から配列をすべて読み込む
        /// </summary>
        /// <param name="p_パス">読み込むパス</param>
        /// <returns>読み込んだ配列</returns>
        private static List<string> V_読み込み_配列群(string p_パス)
        {
            List<string> l_結果 = [];
            using var l_リーダー = new FastaReader(p_パス);
            while (l_リーダー.Has続き())
            {
                l_結果.Add(l_リーダー.Get_次の配列().A_配列);
            }

            return l_結果;
        }

        #endregion
    }
}
