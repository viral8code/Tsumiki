using Tsumiki.Commons;
using Tsumiki.IO;

namespace Tsumiki.Tests.IO
{
    /// <summary>
    /// メモリの上限 (-maxmem) の読み込みと、そこから決め直す k-mer カウント時のメモリ予算の検証
    /// </summary>
    public class ArgumentsReaderMemoryLimitTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 1 GiB のバイト数
        /// </summary>
        private const long C_1G = 1_024L * 1_024L * 1_024L;

        /// <summary>
        /// 項目 1G
        /// </summary>
        private const string C_項目_1G = "1G";

        /// <summary>
        /// 項目 4G
        /// </summary>
        private const string C_項目_4G = "4G";

        /// <summary>
        /// 項目 16G
        /// </summary>
        private const string C_項目_16G = "16G";

        /// <summary>
        /// 容量として読めない値
        /// </summary>
        private const string C_項目_読めない = "abc";

        #endregion

        #region 内部変数

        /// <summary>
        /// 実在するだけのダミーのリードのパス
        /// </summary>
        private readonly string[] _ダミーリードパス = [Path.GetTempFileName(), Path.GetTempFileName()];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 片付ける
        /// </summary>
        public void Dispose()
        {
            foreach (var l_パス in this._ダミーリードパス)
            {
                File.Delete(l_パス);
            }
        }

        /// <summary>
        /// -maxmem だけを指定すると、上限を読み、メモリ予算を上限の 1/4 を 768 MiB〜4 GiB に収めた値にする<br/>
        /// 16G は 4 GiB、4G は 1 GiB、2G は 512 MiB を下限の 768 MiB に、64G は 16 GiB を上限の 4 GiB に収める
        /// </summary>
        /// <param name="p_上限">-maxmem に渡す値</param>
        /// <param name="p_上限GiB">上限 (GiB)</param>
        /// <param name="p_予算MiB">メモリ予算 (MiB)</param>
        [Theory]
        [InlineData("16G", 16L, 4_096L)]
        [InlineData("4G", 4L, 1_024L)]
        [InlineData("2G", 2L, 768L)]
        [InlineData("64G", 64L, 4_096L)]
        public void V_上限だけならメモリ予算を上限から決める(string p_上限, long p_上限GiB, long p_予算MiB)
        {
            var l_引数 = ArgumentsReader.Get_実行時引数(this.Get_引数列(Consts.引数キー.メモリ上限, p_上限));

            Assert.Equal(p_上限GiB * C_1G, l_引数.A_メモリ上限バイト数);
            Assert.Equal(p_予算MiB * 1_024L * 1_024L, l_引数.A_メモリ予算バイト数);
        }

        /// <summary>
        /// -mem も指定したときは、メモリ予算は -mem のまま
        /// </summary>
        [Fact]
        public void V_メモリ予算を指定すればそのまま使う()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数(this.Get_引数列(Consts.引数キー.メモリ上限, C_項目_16G, Consts.引数キー.メモリ予算, C_項目_1G));

            Assert.Equal(16L * C_1G, l_引数.A_メモリ上限バイト数);
            Assert.Equal(C_1G, l_引数.A_メモリ予算バイト数);
        }

        /// <summary>
        /// -maxmem を指定しなければ上限は無く、メモリ予算は今の既定値
        /// </summary>
        [Fact]
        public void V_上限を指定しなければ上限は無い()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数(this.Get_引数列());

            Assert.Null(l_引数.A_メモリ上限バイト数);
            Assert.Null(l_引数.A_メモリ上限);
            Assert.Equal(Util.Get_既定のメモリ予算(), l_引数.A_メモリ予算バイト数);
        }

        /// <summary>
        /// -mem が -maxmem 以上なら止め、小さければ通す
        /// </summary>
        /// <param name="p_予算">-mem に渡す値</param>
        /// <param name="p_Is止める">止めるべきか</param>
        [Theory]
        [InlineData(C_項目_4G, true)]
        [InlineData(C_項目_16G, true)]
        [InlineData(C_項目_1G, false)]
        public void V_メモリ予算が上限以上なら止める(string p_予算, bool p_Is止める)
        {
            var l_引数列 = this.Get_引数列(Consts.引数キー.メモリ予算, p_予算, Consts.引数キー.メモリ上限, C_項目_4G);
            if (!p_Is止める)
            {
                _ = ArgumentsReader.Get_実行時引数(l_引数列);
                return;
            }

            var l_例外 = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数(l_引数列));
            Assert.Contains(Consts.引数キー.メモリ上限, l_例外.Message, StringComparison.Ordinal);
        }

        /// <summary>
        /// 容量として読めない -maxmem は止める
        /// </summary>
        [Fact]
        public void V_読めない上限は止める()
        {
            _ = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数(this.Get_引数列(Consts.引数キー.メモリ上限, C_項目_読めない)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ダミーのペアのリードに、渡した引数を足した引数列
        /// </summary>
        /// <param name="p_追加">足す引数</param>
        /// <returns>引数列</returns>
        private string[] Get_引数列(params string[] p_追加)
        {
            return [Consts.引数キー.リード1のパス, this._ダミーリードパス[0], Consts.引数キー.リード2のパス, this._ダミーリードパス[1], .. p_追加];
        }

        #endregion
    }
}
