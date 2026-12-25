using System.Xml.Linq;
using Tsumiki.Commons;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 版を csproj の Version から読めることの検証
    /// </summary>
    public class バージョンTests
    {
        #region 定数

        /// <summary>
        /// 本体の csproj のファイル名
        /// </summary>
        private const string C_csprojのファイル名 = "Tsumiki.csproj";

        /// <summary>
        /// 版を書く要素の名前
        /// </summary>
        private const string C_版の要素名 = "Version";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 版は、本体の csproj に書いた Version と同じ
        /// </summary>
        [Fact]
        public void V_版はcsprojのVersionと同じ()
        {
            var l_csproj = XDocument.Load(Get_csprojのパス());
            var l_書いた版 = l_csproj.Descendants(C_版の要素名).Select(static x => x.Value.Trim()).SingleOrDefault();

            Assert.False(string.IsNullOrEmpty(l_書いた版), $"{C_csprojのファイル名} に {C_版の要素名} が無い");
            Assert.Equal(l_書いた版, Util.Get_バージョン());
        }

        /// <summary>
        /// 画面の版には、ビルドが記録したコミットの頭 7 桁を足し、無ければ版だけにする
        /// </summary>
        /// <param name="p_詳しい版">ビルドが記録した版</param>
        /// <param name="p_足す分">版のあとに続くはずの文字</param>
        [Theory]
        [InlineData("1.2.3+0123456789abcdef", " (0123456)")]
        [InlineData("1.2.3", "")]
        [InlineData(null, "")]
        public void V_コミットが分かれば版に足す(string? p_詳しい版, string p_足す分)
        {
            Assert.Equal(Util.Get_バージョン() + p_足す分, Util.Get_バージョン表示(p_詳しい版));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// テストの実行場所から上へたどって、本体の csproj を探す
        /// </summary>
        /// <returns>本体の csproj のパス</returns>
        private static string Get_csprojのパス()
        {
            for (var l_場所 = new DirectoryInfo(AppContext.BaseDirectory); l_場所 is not null; l_場所 = l_場所.Parent)
            {
                var l_パス = Path.Combine(l_場所.FullName, C_csprojのファイル名);
                if (File.Exists(l_パス))
                {
                    return l_パス;
                }
            }

            throw new FileNotFoundException(C_csprojのファイル名);
        }

        #endregion
    }
}
