using System.Buffers.Binary;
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
            _ = this.Get_併合の確かめ(p_k長, 60_000, 20_000);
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

            var l_途中のファイル数 = this.Get_併合の確かめ(p_k長, 1_400_000, 700_000);

            Assert.True(l_途中のファイル数 > 32, $"途中のファイルが {l_途中のファイル数} 本で、2 段のまとめにならない");
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 予算 1M で、p_種類数 種類の値を p_登録数 回数えてまとめ、まとめたファイルが素朴に数えた結果とキーの昇順で 1 件ずつ一致することを確かめる
        /// </summary>
        /// <param name="p_k長">k-mer の長さ</param>
        /// <param name="p_登録数">数える回数</param>
        /// <param name="p_種類数">値の種類の数</param>
        /// <returns>まとめる前の途中のファイルの数</returns>
        private int Get_併合の確かめ(int p_k長, int p_登録数, int p_種類数)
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
            for (var i = 0; i < p_登録数; i++)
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

            var l_途中のファイル数 = 中間データ置き場.Get_一覧(this._作業ディレクトリ, string.Empty, string.Empty).Count;
            var l_パス = l_数え.Get_統合ファイル();
            var l_パック長 = (p_k長 + 3) / 4;
            using var l_流れ = new MemoryStream();
            using (var l_読み込み = 中間データ置き場.Get_読込ストリーム(l_パス))
            {
                l_読み込み.CopyTo(l_流れ);
            }

            var l_中身 = l_流れ.ToArray();
            var l_エントリ長 = l_パック長 + sizeof(ulong);
            Assert.Equal(0, l_中身.Length % l_エントリ長);
            var l_件数 = l_中身.Length / l_エントリ長;
            Assert.Equal(l_期待.Count, l_件数);
            var l_期待の並び = l_期待.OrderBy(static x => x.Key).ToList();
            var l_バイト列 = new byte[l_パック長];
            for (var i = 0; i < l_件数; i++)
            {
                CountingDB.V_変換_パック済みバイト列(l_期待の並び[i].Key, p_k長, l_バイト列);
                Assert.True(l_中身.AsSpan(i * l_エントリ長, l_パック長).SequenceEqual(l_バイト列), $"{i} 件目の k-mer が違う");
                Assert.Equal(l_期待の並び[i].Value, BinaryPrimitives.ReadUInt64LittleEndian(l_中身.AsSpan((i * l_エントリ長) + l_パック長)));
            }

            return l_途中のファイル数;
        }

        #endregion
    }
}
