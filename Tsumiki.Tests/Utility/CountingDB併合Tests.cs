using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 予算を小さくして何度も吐き出させても、併合した結果が素朴に数えた結果と一致することの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class CountingDB併合Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki countingdb merge
        /// </summary>
        private const string C_項目_tsumiki_countingdb_merge = "tsumiki_countingdb_merge_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// 項目 1M
        /// </summary>
        private const string C_項目_1M = "1M";

        #endregion

        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_countingdb_merge + Guid.NewGuid().ToString(C_GUID書式));

        /// <summary>
        /// 元の設定
        /// </summary>
        private readonly Parameters _元の設定 = ConfigurationManager.A_実行時引数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// CountingDB 併合 Tests
        /// </summary>
        public CountingDB併合Tests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// Dispose
        /// </summary>
        public void Dispose()
        {
            ConfigurationManager.A_実行時引数 = this._元の設定;
            中間データ置き場.A_Is有効 = false;
            中間データ置き場.V_消去();
            Directory.Delete(this._作業ディレクトリ, true);
        }

        /// <summary>
        /// 何度吐き出しても素朴な数え上げと一致する
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(45)]
        [InlineData(99)]
        public void V_何度吐き出しても素朴な数え上げと一致する(int p_k長)
        {
            var (l_途中のファイル数, l_結果) = this.Get_併合の確かめ(p_k長, 60_000, 20_000, p_Is度数分布だけ: false);

            Assert.True(l_途中のファイル数 > 0, "途中のファイルが無く、吐き出しとのまとめにならない");
            Assert.NotNull(l_結果.A_パス);
        }

        /// <summary>
        /// 途中のファイルが無ければ、まとめた件はメモリに置き、作業ディレクトリにファイルを書かない
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(99)]
        public void V_途中のファイルが無ければメモリに置く(int p_k長)
        {
            var (l_途中のファイル数, l_結果) = this.Get_併合の確かめ(p_k長, 3_000, 1_000, p_Is度数分布だけ: false);

            Assert.Equal(0, l_途中のファイル数);
            Assert.Null(l_結果.A_パス);
        }

        /// <summary>
        /// 度数分布だけのまとめは、まとめた件を残さずに同じ度数分布を返す (途中のファイルがあってもなくても、32 本を超えても)
        /// </summary>
        /// <param name="p_登録数"></param>
        /// <param name="p_種類数"></param>
        [Theory]
        [InlineData(3_000, 1_000)]
        [InlineData(60_000, 20_000)]
        [InlineData(1_400_000, 700_000)]
        public void V_度数分布だけのまとめは件を残さない(int p_登録数, int p_種類数)
        {
            _ = this.Get_併合の確かめ(45, p_登録数, p_種類数, p_Is度数分布だけ: true);
        }

        /// <summary>
        /// k が 128 を超えて塩基列で数えても (パック済みバイト列の道)、途中のファイルの有無によらず素朴な数え上げと一致する
        /// </summary>
        /// <param name="p_登録数"></param>
        /// <param name="p_種類数"></param>
        [Theory]
        [InlineData(2_000, 500)]
        [InlineData(40_000, 15_000)]
        public void V_k長が128を超えても素朴な数え上げと一致する(int p_登録数, int p_種類数)
        {
            this.V_長いkの確かめ(150, p_登録数, p_種類数);
        }

        /// <summary>
        /// メモリに置けるのは、件の数に 1 件の最大の長さ (パック長 + 10) を掛けた大きさが 1 GiB 以下のとき (手で計算した境目)
        /// </summary>
        [Fact]
        public void V_メモリに置ける大きさの境目()
        {
            Assert.True(CountingDB.Isメモリに置ける(67_108_864L, 6));
            Assert.False(CountingDB.Isメモリに置ける(67_108_865L, 6));
            Assert.True(CountingDB.Isメモリに置ける(0L, 48));
        }

        /// <summary>
        /// 途中のファイルが一度にまとめる本数 (32) を超えて 2 段でまとめても、素朴な数え上げと 1 件ずつ一致する (ディスクでも、中間データ置き場 (-inmem) でも)
        /// </summary>
        /// <param name="p_k長"></param>
        /// <param name="p_Isオンメモリ">中間データ置き場を使うか</param>
        [Theory]
        [InlineData(21, false)]
        [InlineData(99, false)]
        [InlineData(21, true)]
        [InlineData(99, true)]
        public void V_32本を超えて吐き出しても素朴な数え上げと一致する(int p_k長, bool p_Isオンメモリ)
        {
            中間データ置き場.A_Is有効 = p_Isオンメモリ;

            var (l_途中のファイル数, _) = this.Get_併合の確かめ(p_k長, 1_400_000, 700_000, p_Is度数分布だけ: false);

            Assert.True(l_途中のファイル数 > 32, $"途中のファイルが {l_途中のファイル数} 本で、2 段のまとめにならない");
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 予算 1M で、p_種類数 種類の値を p_登録数 回数えてまとめ、まとめた件が素朴に数えた結果とキーの昇順で 1 件ずつ一致し、まとめながら数えた度数分布も一致することを確かめる。
        /// 作業ディレクトリには、まとめた件のファイル (メモリに置いたときは無し) だけが残る
        /// </summary>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_登録数">数える回数</param>
        /// <param name="p_種類数">値の種類の数</param>
        /// <param name="p_Is度数分布だけ">度数分布だけのまとめにするか (件を残さないことも確かめる)</param>
        /// <returns>まとめる前の途中のファイルの数と、まとめた件の置き場所</returns>
        private (int A_途中のファイル数, 統合済みの件 A_結果) Get_併合の確かめ(int p_k長, int p_登録数, int p_種類数, bool p_Is度数分布だけ)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1,
                A_メモリ予算 = C_項目_1M
            };
            var l_乱数 = new Random(p_k長);
            var l_期待 = new Dictionary<(UInt128, UInt128), ulong>();
            var l_ビット数 = 2 * p_k長;
            using var l_数え = new CountingDB(this._作業ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            for (var l_登録 = 0; l_登録 < p_登録数; l_登録++)
            {
                var l_種 = (ulong)l_乱数.Next(p_種類数);
                var l_下位 = (UInt128)(l_種 * 0x9E37_79B9_7F4A_7C15UL) | ((UInt128)l_種 << 64);
                var l_上位 = l_ビット数 > 128 ? (UInt128)l_種 : 0;
                if (l_ビット数 < 128)
                {
                    l_下位 &= ((UInt128)1 << l_ビット数) - 1;
                }

                if (l_ビット数 > 128)
                {
                    l_上位 &= ((UInt128)1 << (l_ビット数 - 128)) - 1;
                }

                l_数え.V_登録_値((l_上位, l_下位));
                l_期待[(l_上位, l_下位)] = l_期待.GetValueOrDefault((l_上位, l_下位)) + 1UL;
            }

            var l_途中のファイル数 = this.Get_残ったファイル数();
            var l_度数分布 = new Dictionary<ulong, long>();
            if (p_Is度数分布だけ)
            {
                l_数え.V_走査_統合(x => l_度数分布[x] = l_度数分布.GetValueOrDefault(x) + 1L);
                Assert.Equal(Get_素朴な度数分布(l_期待.Values), l_度数分布);
                Assert.Equal(0, this.Get_残ったファイル数());
                return (l_途中のファイル数, 統合済みの件.C_空);
            }

            var l_結果 = l_数え.Get_統合結果(x => l_度数分布[x] = l_度数分布.GetValueOrDefault(x) + 1L);
            var l_パック長 = (p_k長 + 3) / 4;
            var l_期待の並び = l_期待.OrderBy(static x => x.Key).ToList();
            var l_バイト列 = new byte[l_パック長];
            var l_件数 = 0;
            using (var l_読み込み = new エントリ読み込み(l_結果.Get_読込ストリーム(), l_パック長))
            {
                for (; l_読み込み.A_Has項目; l_読み込み.V_進む())
                {
                    Assert.True(l_件数 < l_期待の並び.Count, "期待より件が多い");
                    CountingDB.V_変換_パック済みバイト列(l_期待の並び[l_件数].Key, p_k長, l_バイト列);
                    Assert.True(l_読み込み.A_キー.SequenceEqual(l_バイト列), $"{l_件数} 件目の k-mer が違う");
                    Assert.Equal(l_期待の並び[l_件数].Value, l_読み込み.A_出現回数);
                    l_件数++;
                }
            }

            Assert.Equal(l_期待.Count, l_件数);
            Assert.Equal(Get_素朴な度数分布(l_期待.Values), l_度数分布);
            Assert.Equal(l_結果.A_パス is null ? 0 : 1, this.Get_残ったファイル数());
            return (l_途中のファイル数, l_結果);
        }

        /// <summary>
        /// 予算 1M で、長さ p_k長 の乱数の塩基列を p_種類数 種類作って p_登録数 回数え (パック済みバイト列の道)、まとめた件がキーの昇順に並び、素朴に数えた結果と度数分布に一致することを確かめる
        /// </summary>
        /// <param name="p_k長">k-mer の長さ (128 より長い)</param>
        /// <param name="p_登録数">数える回数</param>
        /// <param name="p_種類数">塩基列の種類の数</param>
        private void V_長いkの確かめ(int p_k長, int p_登録数, int p_種類数)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1,
                A_メモリ予算 = C_項目_1M
            };
            var l_乱数 = new Random(p_k長 + p_登録数);
            var l_種類群 = Enumerable.Range(0, p_種類数).Select(_ => Enumerable.Range(0, p_k長).Select(_ => (byte)l_乱数.Next(1, 5)).ToArray()).ToList();
            var l_期待 = new Dictionary<string, ulong>();
            using var l_数え = new CountingDB(this._作業ディレクトリ, p_k長);
            for (var l_登録 = 0; l_登録 < p_登録数; l_登録++)
            {
                var l_kmer = l_種類群[l_乱数.Next(p_種類数)];
                l_数え.V_登録(l_kmer);
                var l_キー = Convert.ToHexString(Get_素朴なパック(l_kmer));
                l_期待[l_キー] = l_期待.GetValueOrDefault(l_キー) + 1UL;
            }

            var l_度数分布 = new Dictionary<ulong, long>();
            var l_結果 = l_数え.Get_統合結果(x => l_度数分布[x] = l_度数分布.GetValueOrDefault(x) + 1L);
            var l_件数 = 0;
            byte[]? l_前のキー = null;
            using (var l_読み込み = new エントリ読み込み(l_結果.Get_読込ストリーム(), (p_k長 + 3) / 4))
            {
                for (; l_読み込み.A_Has項目; l_読み込み.V_進む())
                {
                    Assert.True(l_前のキー is null || l_読み込み.A_キー.SequenceCompareTo(l_前のキー) > 0, $"{l_件数} 件目のキーが昇順でない");
                    l_前のキー = l_読み込み.A_キー.ToArray();
                    Assert.Equal(l_期待[Convert.ToHexString(l_前のキー)], l_読み込み.A_出現回数);
                    l_件数++;
                }
            }

            Assert.Equal(l_期待.Count, l_件数);
            Assert.Equal(Get_素朴な度数分布(l_期待.Values), l_度数分布);
        }

        /// <summary>
        /// 塩基 ID の列を、先頭の塩基を上位に 1 塩基 2 ビットで詰める (足りない末尾は A)
        /// </summary>
        /// <param name="p_kmer">塩基 ID (1〜4) の列</param>
        /// <returns>パック済みバイト列</returns>
        private static byte[] Get_素朴なパック(byte[] p_kmer)
        {
            var l_結果 = new byte[(p_kmer.Length + 3) / 4];
            for (var l_kmerの位置 = 0; l_kmerの位置 < p_kmer.Length; l_kmerの位置++)
            {
                l_結果[l_kmerの位置 / 4] |= (byte)((p_kmer[l_kmerの位置] - 1) << (2 * (3 - (l_kmerの位置 % 4))));
            }

            return l_結果;
        }

        /// <summary>
        /// 出現回数の並びから、出現回数ごとの件数を数える
        /// </summary>
        /// <param name="p_出現回数群">件ごとの出現回数</param>
        /// <returns>出現回数ごとの件数</returns>
        private static Dictionary<ulong, long> Get_素朴な度数分布(IEnumerable<ulong> p_出現回数群)
        {
            return p_出現回数群.GroupBy(static x => x).ToDictionary(static x => x.Key, static x => (long)x.Count());
        }

        /// <summary>
        /// 作業ディレクトリに残っている途中のファイルの数 (ディスクと中間データ置き場の両方)
        /// </summary>
        /// <returns>ファイルの数</returns>
        private int Get_残ったファイル数()
        {
            return 中間データ置き場.Get_一覧(this._作業ディレクトリ, string.Empty, string.Empty).Count;
        }

        #endregion
    }
}
