using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;
using Tsumiki.Tests.Utility;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 合成リードの庫に書いた合成リードを、ディスクでもメモリでも元のとおりに読み戻せることの検証
    /// </summary>
    [Collection(中間データ置き場の集まり.C_名前)]
    public class 合成リード庫Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki superread store tests
        /// </summary>
        private const string C_項目_tsumiki_superread_store_tests = "tsumiki_superread_store_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// ファイル名 superreads store
        /// </summary>
        private const string C_ファイル名_superreads_store = "superreads.store";

        /// <summary>
        /// 塩基配列 ACGTACGTAC
        /// </summary>
        private const string C_塩基配列_ACGTACGTAC = "ACGTACGTAC";

        /// <summary>
        /// 塩基配列 TTTTGGGGCC
        /// </summary>
        private const string C_塩基配列_TTTTGGGGCC = "TTTTGGGGCC";

        /// <summary>
        /// 塩基配列 GGGCCCAAATTT
        /// </summary>
        private const string C_塩基配列_GGGCCCAAATTT = "GGGCCCAAATTT";

        #endregion

        #region 内部変数

        /// <summary>
        /// テスト専用の作業パス
        /// </summary>
        private readonly string _作業パス = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_superread_store_tests + Guid.NewGuid().ToString(C_GUID書式));

        /// <summary>
        /// テストの前の置き場の有効・無効
        /// </summary>
        private readonly bool _元の置き場 = 中間データ置き場.A_Is有効;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// テスト用ディレクトリを用意する
        /// </summary>
        public 合成リード庫Tests()
        {
            _ = Directory.CreateDirectory(this._作業パス);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 置き場の設定を戻し、テスト用ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            中間データ置き場.A_Is有効 = this._元の置き場;
            if (Directory.Exists(this._作業パス))
            {
                Directory.Delete(this._作業パス, recursive: true);
            }
        }

        /// <summary>
        /// 書いた合成リードを、配列・カバレッジ・k 長・確定経路・継ぎ目・未観測の範囲まで元のとおりに、何度でも読み戻せること
        /// </summary>
        /// <param name="p_Isメモリ">中間データをメモリに置くか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_書いた合成リードを元のとおりに読み戻す(bool p_Isメモリ)
        {
            中間データ置き場.A_Is有効 = p_Isメモリ;
            var l_パス = Path.Combine(this._作業パス, C_ファイル名_superreads_store);
            var l_庫 = new 合成リード庫(l_パス);
            var l_元 = Get_合成リード群();
            l_庫.V_書き込み(l_元);
            Assert.Equal(l_元.Count, l_庫.A_本数);
            Assert.Equal(!p_Isメモリ, File.Exists(l_パス));
            V_確認_同じ(l_元, [.. l_庫.Get_列()]);
            V_確認_同じ(l_元, [.. l_庫.Get_列()]);
            l_庫.V_削除();
            Assert.Equal(0, l_庫.A_本数);
            Assert.Empty(l_庫.Get_列());
            Assert.False(中間データ置き場.Is存在(l_パス));
        }

        /// <summary>
        /// 書き直すと前の中身と置き換わり、空を書くと本数が 0 になること
        /// </summary>
        [Fact]
        public void V_書き直すと置き換わる()
        {
            var l_庫 = new 合成リード庫(Path.Combine(this._作業パス, C_ファイル名_superreads_store));
            var l_元 = Get_合成リード群();
            l_庫.V_書き込み(l_元);
            l_庫.V_書き込み(l_元.Take(1));
            V_確認_同じ([l_元[0]], [.. l_庫.Get_列()]);
            l_庫.V_書き込み([]);
            Assert.Equal(0, l_庫.A_本数);
            Assert.Empty(l_庫.Get_列());
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 項目のあるものと無いものを混ぜた合成リードを作る
        /// </summary>
        /// <returns></returns>
        private static List<引き継ぎ配列> Get_合成リード群()
        {
            return [
                new(C_塩基配列_ACGTACGTAC, [5, 6, 7, 300_000, 127, 128], 5, A_Is確定経路: true, A_分岐の継ぎ目位置: [1, 3], A_未観測の連続範囲: [(0, 2), (4, 5)]),
                new(C_塩基配列_TTTTGGGGCC, [1, 1, 16_384, 1, 1, 0], 5),
                new(C_塩基配列_GGGCCCAAATTT, [9, 9, 9, 9, 9, 9, 9, 9], 5, A_分岐の継ぎ目位置: [], A_未観測の連続範囲: []),
            ];
        }

        /// <summary>
        /// 2 つの合成リードの並びが、中身まで同じことを確かめる
        /// </summary>
        /// <param name="p_期待"></param>
        /// <param name="p_実際"></param>
        private static void V_確認_同じ(IReadOnlyList<引き継ぎ配列> p_期待, IReadOnlyList<引き継ぎ配列> p_実際)
        {
            Assert.Equal(p_期待.Count, p_実際.Count);
            for (var l_期待の番号 = 0; l_期待の番号 < p_期待.Count; l_期待の番号++)
            {
                Assert.Equal(p_期待[l_期待の番号].A_配列, p_実際[l_期待の番号].A_配列);
                Assert.Equal(p_期待[l_期待の番号].A_カバレッジ, p_実際[l_期待の番号].A_カバレッジ);
                Assert.Equal(p_期待[l_期待の番号].A_k長, p_実際[l_期待の番号].A_k長);
                Assert.Equal(p_期待[l_期待の番号].A_Is確定経路, p_実際[l_期待の番号].A_Is確定経路);
                Assert.Equal(p_期待[l_期待の番号].A_分岐の継ぎ目位置, p_実際[l_期待の番号].A_分岐の継ぎ目位置);
                Assert.Equal(p_期待[l_期待の番号].A_未観測の連続範囲, p_実際[l_期待の番号].A_未観測の連続範囲);
            }
        }

        #endregion
    }
}
