using System.Globalization;
using System.Runtime.CompilerServices;
using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Core;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// ペアエンドの 2 本を、間の未読区間ごと 1 本の合成リード (SuperRead) へ統合する処理の検証
    /// </summary>
    public class SuperReadJoinerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki superread tests
        /// </summary>
        private const string C_項目_tsumiki_superread_tests = "tsumiki_superread_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ペアの 1 本目の FASTQ のファイル名
        /// </summary>
        private const string C_項目_pairs_1_fq = "pairs_1.fq";

        /// <summary>
        /// ペアの 2 本目の FASTQ のファイル名
        /// </summary>
        private const string C_項目_pairs_2_fq = "pairs_2.fq";

        /// <summary>
        /// リードの名前の頭
        /// </summary>
        private const string C_項目_リード名の頭 = "@P";

        /// <summary>
        /// リードのクオリティの文字
        /// </summary>
        private const char C_クオリティの文字 = 'I';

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
        public SuperReadJoinerTests()
        {
            this._作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_superread_tests + Guid.NewGuid().ToString(C_GUID書式));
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
        /// ペア間の経路が一意に定まるとき、真のフラグメントを復元することを検証する
        /// </summary>
        [Fact]
        public void Get_合成配列_ペア間の経路が一意なら真のフラグメントを復元する()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(200, p_シード: 20_260_907);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_先行リード = l_正解[..80];
            var l_後続リード = Util.V_逆相補(l_正解[120..200]);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長);
            Assert.Equal(l_正解, l_結果);
        }

        /// <summary>
        /// 橋渡しする経路が複数ある場合、どれが正しいか決められない
        /// </summary>
        [Fact]
        public void Get_合成配列_橋渡しの経路が複数あるときは推測せずnullを返す()
        {
            const int l_k長 = 21;
            var l_接頭配列 = V_生成_ランダム配列(80, p_シード: 11);
            var l_接尾配列 = V_生成_ランダム配列(80, p_シード: 12);
            var l_主中間配列 = V_生成_ランダム配列(40, p_シード: 13);
            var l_代替中間配列 = V_生成_ランダム配列(40, p_シード: 14);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_接頭配列 + l_主中間配列 + l_接尾配列, l_接頭配列 + l_代替中間配列 + l_接尾配列);
            var l_先行リード = l_接頭配列;
            var l_後続リード = Util.V_逆相補(l_接尾配列);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長);
            Assert.Null(l_結果);
        }

        /// <summary>
        /// ペアを繋ぐ経路が無ければ null を返すことを検証する
        /// </summary>
        [Fact]
        public void Get_合成配列_ペアを繋ぐ経路が無ければnullを返す()
        {
            const int l_k長 = 21;
            var l_左側 = V_生成_ランダム配列(80, p_シード: 21);
            var l_右側 = V_生成_ランダム配列(80, p_シード: 22);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_左側, l_右側);
            var l_先行リード = l_左側;
            var l_後続リード = Util.V_逆相補(l_右側);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長);
            Assert.Null(l_結果);
        }

        /// <summary>
        /// リードが k より短いときは null を返すことを検証する
        /// </summary>
        [Fact]
        public void Get_合成配列_リードがk未満のときはnullを返す()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(100, p_シード: 30);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_正解[..10], Util.V_逆相補(l_正解[50..]), l_インデックス, l_k長);
            Assert.Null(l_結果);
        }

        /// <summary>
        /// read1 と RC (read2) がそのまま隣接する (橋渡しの長さが 0 の) ケースも、特別扱いなく正しく 1 本に統合できること
        /// </summary>
        [Fact]
        public void Get_合成配列_ペアが隙間なく接するときも正しく統合する()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(160, p_シード: 40);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_先行リード = l_正解[..80];
            var l_後続リード = Util.V_逆相補(l_正解[80..]);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長);
            Assert.Equal(l_正解, l_結果);
        }

        /// <summary>
        /// 断片がリード長の 2 倍を下回るライブラリでは read1 と RC (read2) が重なる
        /// </summary>
        [Fact]
        public void Get_合成配列_ペアが重なるときは重なりから真のフラグメントを復元する()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(225, p_シード: 20_260_909);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[75..225]);
            var l_結果 = SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長);
            Assert.Equal(l_正解, l_結果);
        }

        /// <summary>
        /// 重なりに許容範囲内の不一致が残っていると、繋いだ配列の継ぎ目にはどのリードにも無い k-mer が生まれる
        /// </summary>
        [Fact]
        public void Get_合成配列_継ぎ目に未観測のkmerができる重なりは棄却する()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(225, p_シード: 20_260_910);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_文字 = l_正解[..150].ToCharArray();
            l_文字[145] = l_文字[145] == 'A' ? 'C' : 'A';
            var l_先行リード = new string(l_文字);
            var l_後続リード = Util.V_逆相補(l_正解[75..225]);
            Assert.Null(SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長));
        }

        /// <summary>
        /// 断片が read1 に収まっている (アダプタ読み抜け) 場合は、繋いでも長さが伸びないので重なりでは統合しない
        /// </summary>
        [Fact]
        public void Get_合成配列_断片がリードより短いときは重なりで統合しない()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(120, p_シード: 20_260_911);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_先行リード = l_正解;
            var l_後続リード = Util.V_逆相補(l_正解);
            Assert.Null(SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長));
        }

        /// <summary>
        /// 重なりが最小長に満たないときは、偶然の一致と区別できないので繋がない
        /// </summary>
        [Fact]
        public void Get_合成配列_重なりが最小長未満のときは統合しない()
        {
            const int l_k長 = 121;
            var l_正解 = V_生成_ランダム配列(280, p_シード: 20_260_912);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[140..280]);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            Assert.Null(SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長));
        }

        /// <summary>
        /// 反復配列の中では、周期のぶんだけずれた位置も同じくらい良く合う
        /// </summary>
        [Fact]
        public void Get_合成配列_複数のオフセットで同程度に合う重なりは統合しない()
        {
            const int l_k長 = 21;
            var l_単位 = V_生成_ランダム配列(30, p_シード: 20_260_918);
            var l_左 = V_生成_ランダム配列(40, p_シード: 20_260_919);
            var l_右 = V_生成_ランダム配列(30, p_シード: 20_260_920);
            var l_正解 = l_左 + string.Concat(Enumerable.Repeat(l_単位, 5)) + l_右;
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[70..220]);
            var (_, l_重なりで結合したか, l_曖昧で捨てた数) = SuperReadJoiner.Get_合成配列_内訳つき(l_先行リード, l_後続リード, l_インデックス, l_k長, null);
            Assert.False(l_重なりで結合したか);
            Assert.Equal(1, l_曖昧で捨てた数);
        }

        /// <summary>
        /// 最小重なり長ちょうどに近い短い重なりでも統合する
        /// </summary>
        [Fact]
        public void Get_合成配列_短い重なりでも統合する()
        {
            const int l_k長 = 121;
            var l_正解 = V_生成_ランダム配列(260, p_シード: 20_260_921);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[110..260]);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            Assert.Equal(l_正解, SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長));
        }

        /// <summary>
        /// read1 と RC (read2) が k 塩基以上重なっているペアは、反復を回り込んで目標へ届く経路があっても橋渡ししない
        /// </summary>
        [Fact]
        public void Get_合成配列_重なっているペアは反復を回り込む経路で橋渡ししない()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(260, p_シード: 20_260_930);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[110..260]);
            var l_回り込み = l_先行リード[^l_k長..] + V_生成_ランダム配列(30, p_シード: 20_260_931) + l_正解[110..(110 + l_k長)];
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解, l_回り込み);
            Assert.Equal(l_正解, SuperReadJoiner.Get_合成配列(l_先行リード, l_後続リード, l_インデックス, l_k長));
        }

        /// <summary>
        /// 断片長の窓から外れた位置で合う重なりは採らない
        /// </summary>
        [Fact]
        public void Get_合成配列_断片長の窓の外では統合しない()
        {
            const int l_k長 = 21;
            var l_正解 = V_生成_ランダム配列(260, p_シード: 20_260_940);
            var l_先行リード = l_正解[..150];
            var l_後続リード = Util.V_逆相補(l_正解[110..260]);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_正解);
            Assert.Equal(l_正解, SuperReadJoiner.Get_合成配列_内訳つき(l_先行リード, l_後続リード, l_インデックス, l_k長, null, 240, 280).A_配列);
            Assert.NotEqual(l_正解, SuperReadJoiner.Get_合成配列_内訳つき(l_先行リード, l_後続リード, l_インデックス, l_k長, null, 100, 200).A_配列);
        }

        /// <summary>
        /// 合成リード列: 乱数の G (3,000 bp) から切り出したペア 6,000 組 (束 2 つ分) で、束ごとに印を付けながら流した列が、一覧を作ってから同じ印を付けた結果と、並び・配列・カバレッジ・印の範囲・統合の内訳まで同じになる
        /// </summary>
        [Fact]
        public void Get_合成リード列_印を付けながら流しても一覧に印を付けた結果と同じ()
        {
            const int l_k長 = 21;
            const int l_ペア数 = 6_000;
            var l_G = V_生成_ランダム配列(3_000, p_シード: 2_026_1212);
            using var l_インデックス = this.V_構築_インデックス(l_k長, l_G);
            var l_順パス = Path.Combine(this._作業ディレクトリ, C_項目_pairs_1_fq);
            var l_逆パス = Path.Combine(this._作業ディレクトリ, C_項目_pairs_2_fq);
            using (var l_順 = new FastqWriter(l_順パス))
            {
                using var l_逆 = new FastqWriter(l_逆パス);
                for (var l_ペア = 0; l_ペア < l_ペア数; l_ペア++)
                {
                    var l_始め = l_ペア * 7 % (l_G.Length - 300);
                    var l_クオリティ = new string(C_クオリティの文字, 100);
                    var l_名前 = C_項目_リード名の頭 + l_ペア.ToString(CultureInfo.InvariantCulture);
                    l_順.V_書き込み(l_名前, l_G.Substring(l_始め, 100), l_クオリティ);
                    l_逆.V_書き込み(l_名前, Util.V_逆相補(l_G.Substring(l_始め + 200, 100)), l_クオリティ);
                }
            }

            static IReadOnlyList<(int A_開始, int A_終了)>? l_印(string p_配列) => p_配列[10] == 'A' ? [(3, 40)] : null;

            var l_一覧 = SuperReadJoiner.Get_合成リード(l_順パス, l_逆パス, l_インデックス, l_k長, out var l_一覧の統計);
            List<引き継ぎ配列> l_期待 = [.. l_一覧.Select(x => l_印(x.A_配列) is { } l_範囲 ? x with { A_未観測の連続範囲 = l_範囲 } : x)];
            var l_統計 = new StrongBox<SuperRead統計>();

            List<引き継ぎ配列> l_流した = [.. SuperReadJoiner.Get_合成リード列(l_順パス, l_逆パス, l_インデックス, l_k長, l_統計, p_未観測の範囲: l_印)];

            Assert.True(l_期待.Count > 0);
            Assert.Contains(l_期待, x => x.A_未観測の連続範囲 is not null);
            Assert.Contains(l_期待, x => x.A_未観測の連続範囲 is null);
            Assert.Equal(l_一覧の統計, l_統計.Value);
            Assert.Equal(l_期待.Count, l_流した.Count);
            for (var l_期待の番号 = 0; l_期待の番号 < l_期待.Count; l_期待の番号++)
            {
                Assert.Equal(l_期待[l_期待の番号].A_配列, l_流した[l_期待の番号].A_配列);
                Assert.Equal(l_期待[l_期待の番号].A_カバレッジ, l_流した[l_期待の番号].A_カバレッジ);
                Assert.Equal(l_期待[l_期待の番号].A_k長, l_流した[l_期待の番号].A_k長);
                Assert.Equal(l_期待[l_期待の番号].A_未観測の連続範囲, l_流した[l_期待の番号].A_未観測の連続範囲);
            }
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
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">元になる配列</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex V_構築_インデックス(int p_k長, params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            foreach (var l_配列 in p_配列群)
            {
                var l_塩基列 = l_配列.Select(Util.Get_塩基ID).ToArray();
                for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
                {
                    for (var l_回 = 0; l_回 < 3; l_回++)
                    {
                        l_インデックス.V_登録(l_塩基列.AsSpan(l_塩基列の位置, p_k長));
                    }
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        #endregion
    }
}
