using Tsumiki.Commons;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Core;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// パック経路 (k &lt;= 64) と逐次経路が、同じリードに対して同じ訂正を返すことの確認
    /// </summary>
    public class ErrorCorrectorPackedPathTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 tsumiki ec packed
        /// </summary>
        private const string C_項目_tsumiki_ec_packed = "tsumiki_ec_packed_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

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
        public ErrorCorrectorPackedPathTests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_項目_tsumiki_ec_packed + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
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
        /// さまざまな k 長でパック経路と逐次経路の訂正結果が一致することを検証する
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(63)]
        public void V_パック経路は逐次経路と同じ訂正を返す(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_真の配列 = string.Concat(Enumerable.Range(0, 4_000).Select(_ => C_塩基[l_乱数.Next(4)]));
            using var l_インデックス = this.Get_インデックス(l_真の配列, p_k長);
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_開始 = l_乱数.Next(l_真の配列.Length - 150);
                var l_リード = l_真の配列.Substring(l_開始, 150).ToCharArray();
                for (var l_誤り = 0; l_誤り < l_乱数.Next(4); l_誤り++)
                {
                    l_リード[l_乱数.Next(l_リード.Length)] = C_塩基[l_乱数.Next(4)];
                }

                if (l_回 % 10 == 0)
                {
                    l_リード[l_乱数.Next(l_リード.Length)] = 'N';
                }

                var l_塩基列 = Get_塩基列(new string(l_リード));
                var l_パック = ErrorCorrector.Get_訂正結果(l_塩基列, l_インデックス, p_k長);
                var l_逐次 = ErrorCorrector.Get_訂正結果_逐次([..l_塩基列], l_インデックス, p_k長, p_最大反復数: 10);
                Assert.Equal(l_逐次.A_訂正数, l_パック.A_訂正数);
                Assert.Equal(l_逐次.A_塩基列, l_パック.A_塩基列);
            }
        }

        /// <summary>
        /// 末尾に誤りが密集したリード (何度も置き換えが続き、控えた改善数を使い回す) でも、パック経路と逐次経路の訂正結果が一致することを検証する
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(31)]
        [InlineData(63)]
        public void V_誤りが密集したリードでもパック経路は逐次経路と同じ訂正を返す(int p_k長)
        {
            var l_乱数 = new Random(100 + p_k長);
            var l_固有 = string.Concat(Enumerable.Range(0, 3_000).Select(_ => C_塩基[l_乱数.Next(4)]));
            var l_写し = l_固有.Substring(1_000, 400).ToCharArray();
            for (var l_内側のインデックス = 0; l_内側のインデックス < 12; l_内側のインデックス++)
            {
                l_写し[l_乱数.Next(l_写し.Length)] = C_塩基[l_乱数.Next(4)];
            }

            var l_真の配列 = l_固有 + new string(l_写し) + string.Concat(Enumerable.Range(0, 600).Select(_ => C_塩基[l_乱数.Next(4)]));
            using var l_インデックス = this.Get_インデックス(l_真の配列, p_k長);
            for (var l_回 = 0; l_回 < 60; l_回++)
            {
                var l_開始 = l_乱数.Next(l_真の配列.Length - 250);
                var l_リード = l_真の配列.Substring(l_開始, 250).ToCharArray();
                var l_誤り数 = 3 + l_乱数.Next(23);
                for (var l_誤り = 0; l_誤り < l_誤り数; l_誤り++)
                {
                    var l_位置 = l_乱数.Next(2) == 0 ? l_リード.Length - 1 - l_乱数.Next(80) : l_乱数.Next(l_リード.Length);
                    l_リード[l_位置] = C_塩基[l_乱数.Next(4)];
                }

                var l_塩基列 = Get_塩基列(new string(l_リード));
                var l_パック = ErrorCorrector.Get_訂正結果(l_塩基列, l_インデックス, p_k長);
                var l_逐次 = ErrorCorrector.Get_訂正結果_逐次([..l_塩基列], l_インデックス, p_k長, p_最大反復数: 10);
                Assert.Equal(l_逐次.A_訂正数, l_パック.A_訂正数);
                Assert.Equal(l_逐次.A_塩基列, l_パック.A_塩基列);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列を塩基 ID 列へ変換する
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <returns>塩基 ID 列</returns>
        private static byte[] Get_塩基列(string p_配列)
        {
            return[..p_配列.Select(Util.Get_塩基ID)];
        }

        /// <summary>
        /// 与えた配列から信頼できる k-mer 集合を組み立てる
        /// </summary>
        /// <param name="p_真の配列">元になる配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex Get_インデックス(string p_真の配列, int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._一時ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_塩基列 = Get_塩基列(p_真の配列);
            for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
            {
                for (var l_回 = 0; l_回 < 3; l_回++)
                {
                    l_インデックス.V_登録(l_塩基列.AsSpan(l_塩基列の位置, p_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        #endregion
    }
}
