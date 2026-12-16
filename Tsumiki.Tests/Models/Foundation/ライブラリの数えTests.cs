using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.Models.Foundation
{
    /// <summary>
    /// -1・-2 の組と -s のシングルエンドが、どちらもライブラリとして数えられることの検証
    /// </summary>
    public class ライブラリの数えTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリの名前の頭
        /// </summary>
        private const string C_作業ディレクトリの頭 = "tsumiki_library_count_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// パスの区切り
        /// </summary>
        private const string C_パスの区切り = ",";

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリのパス
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_作業ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 一時ディレクトリを作る
        /// </summary>
        public ライブラリの数えTests()
        {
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

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// -s のライブラリは、-1・-2 の組のあとに逆リードの無いライブラリとして入り、ライブラリ数にも数えられる
        /// </summary>
        [Fact]
        public void V_シングルエンドもライブラリ数に入る()
        {
            var (l_a1, l_a2, l_b1, l_b2, l_s) = (this.Get_空のファイル("a_1.fq"), this.Get_空のファイル("a_2.fq"), this.Get_空のファイル("b_1.fq"), this.Get_空のファイル("b_2.fq"), this.Get_空のファイル("s.fq"));
            var l_設定 = new Parameters
            {
                A_順リードのパス = l_a1 + C_パスの区切り + l_b1,
                A_逆リードのパス = l_a2 + C_パスの区切り + l_b2,
                A_シングルのパス = l_s
            };
            Assert.Equal(3, l_設定.A_ライブラリ数);
            Assert.Equal(2, l_設定.A_順リードの指定数);
            Assert.Equal([(l_a1, l_a2), (l_b1, l_b2), (l_s, string.Empty)], l_設定.A_ライブラリ群);
        }

        /// <summary>
        /// ライブラリ群を差し替えたあとは、差し替えた件数がライブラリ数になる
        /// </summary>
        [Fact]
        public void V_差し替えたあとは差し替えた件数()
        {
            var l_設定 = new Parameters
            {
                A_順リードのパス = this.Get_空のファイル("a_1.fq"),
                A_逆リードのパス = this.Get_空のファイル("a_2.fq"),
                A_シングルのパス = this.Get_空のファイル("s.fq")
            };
            l_設定.Set_ライブラリ群([("t_1.fq", "t_2.fq"), ("ts.fq", string.Empty)]);
            Assert.Equal(2, l_設定.A_ライブラリ数);
            Assert.Equal(("ts.fq", string.Empty), l_設定.A_ライブラリ群[1]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 一時ディレクトリに空のファイルを作る
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <returns>作ったファイルのパス</returns>
        private string Get_空のファイル(string p_名前)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_名前);
            File.WriteAllText(l_パス, string.Empty);
            return l_パス;
        }

        #endregion
    }
}
