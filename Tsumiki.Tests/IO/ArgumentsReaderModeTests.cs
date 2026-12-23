using Tsumiki.Commons;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Tests.IO
{
    /// <summary>
    /// -mode (積極性のプリセット) が -pu/-pc を正しく束ねること、および後ろに書いた個別指定で上書きできることの検証
    /// </summary>
    public class ArgumentsReaderModeTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 21 169
        /// </summary>
        private const string C_項目_21_169 = "21,169";

        /// <summary>
        /// 項目 41
        /// </summary>
        private const string C_項目_41 = "41";

        /// <summary>
        /// 項目 odd number
        /// </summary>
        private const string C_項目_odd_number = "odd number";

        /// <summary>
        /// 知らない引数で止めるメッセージの頭
        /// </summary>
        private const string C_知らない引数のメッセージの頭 = "Unknown argument: ";

        /// <summary>
        /// ファイル名 0 5
        /// </summary>
        private const string C_ファイル名_0_5 = "0.5";

        #endregion

        #region 内部変数

        /// <summary>
        /// 実在するだけのダミーのリードのパス
        /// </summary>
        private readonly string _ダミーリードパス;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public ArgumentsReaderModeTests()
        {
            this._ダミーリードパス = Path.GetTempFileName();
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 入力だけの CLI が標準機能を有効にすることを検証する
        /// </summary>
        [Fact]
        public void V_入力だけで標準プロファイルを使用する()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス]);
            Assert.True(l_引数.A_Is前処理);
            Assert.True(l_引数.A_Isエラー訂正);
        }

        /// <summary>
        /// 前処理とエラー訂正は、それぞれの -n で始まるフラグで 1 つずつ切れる
        /// </summary>
        /// <param name="p_キー">切るフラグ</param>
        /// <param name="p_項目">切れるはずの設定の名前</param>
        [Theory]
        [InlineData("-npp", nameof(Parameters.A_Is前処理))]
        [InlineData("-nec", nameof(Parameters.A_Isエラー訂正))]
        public void V_前処理とエラー訂正は1つずつ切れる(string p_キー, string p_項目)
        {
            string[] l_全項目 = [
                nameof(Parameters.A_Is前処理),
                nameof(Parameters.A_Isエラー訂正),
            ];
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, p_キー]);
            foreach (var l_項目 in l_全項目)
            {
                var l_値 = (bool)typeof(Parameters).GetProperty(l_項目)!.GetValue(l_引数)!;
                Assert.Equal(l_項目 != p_項目, l_値);
            }
        }

        /// <summary>
        /// 廃止した引数は、知らない引数と同じに止め、ヘルプにも出さない
        /// </summary>
        /// <param name="p_引数">渡す引数 (空白区切り)</param>
        [Theory]
        [InlineData("-profile legacy")]
        [InlineData("-po")]
        [InlineData("-mk")]
        [InlineData("-ab")]
        [InlineData("-mg")]
        [InlineData("-nmk")]
        [InlineData("-nc")]
        [InlineData("-nsr")]
        [InlineData("-nrv")]
        [InlineData("-nla")]
        [InlineData("-nmy")]
        [InlineData("-nt")]
        [InlineData("-npo")]
        [InlineData("-ncc")]
        [InlineData("-ngfa")]
        [InlineData("-cnb weighted")]
        public void V_廃止したフラグは受け付けない(string p_引数)
        {
            var l_例外 = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, ..p_引数.Split(' ')]));
            var l_キー = p_引数.Split(' ')[0];
            Assert.Equal(C_知らない引数のメッセージの頭 + l_キー, l_例外.Message);
            Assert.DoesNotContain(HelpText.Get_ヘルプ().Split('\n'), x => x.StartsWith(l_キー + ' ', StringComparison.Ordinal));
        }

        /// <summary>
        /// 偶数の -k・-eck は、k-mer がそれ自身の逆相補と一致しうるので、引数を読む段で止める
        /// </summary>
        /// <param name="p_引数">渡す引数 (空白区切り)</param>
        [Theory]
        [InlineData("-k 32")]
        [InlineData("-k 31,52")]
        [InlineData("-eck 40")]
        public void V_偶数のkは受け付けない(string p_引数)
        {
            var l_例外 = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, ..p_引数.Split(' ')]));
            Assert.Contains(C_項目_odd_number, l_例外.Message, StringComparison.Ordinal);
        }

        /// <summary>
        /// -prep で前処理とエラー訂正だけ済ませる指定になり、既定では組み立てまで流す
        /// </summary>
        [Fact]
        public void V_準備のみは指定したときだけ有効()
        {
            Assert.False(ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス]).A_Is準備のみ);
            Assert.True(ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.準備のみ]).A_Is準備のみ);
        }

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (File.Exists(this._ダミーリードパス))
            {
                File.Delete(this._ダミーリードパス);
            }
        }

        /// <summary>
        /// -eck は -k の一覧とは別にエラー訂正の k として読む
        /// </summary>
        [Fact]
        public void V_eckはkと独立に読む()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.k長, C_項目_21_169, Consts.引数キー.エラー訂正k長, C_項目_41]);
            Assert.Equal(169, l_引数.A_k長);
            Assert.Equal(41, l_引数.A_エラー訂正k長);
            Assert.True(l_引数.A_Isエラー訂正k長明示指定);
        }

        /// <summary>
        /// -mode に保守的を指定すると、両方の閾値が保守的モードの値へ引き上がることを検証する
        /// </summary>
        [Fact]
        public void V_modeに保守的を指定すると両方の閾値が上がる()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.積極性モード, Consts.積極性モード名.保守的]);
            Assert.Equal(Consts.保守的モードのペア結合閾値, l_引数.A_ペア結合閾値);
            Assert.Equal(Consts.保守的モードのペア支持数閾値, l_引数.A_ペア支持数閾値);
        }

        /// <summary>
        /// -mode に積極的を指定すると、両方の閾値が積極的モードの値へ引き下がることを検証する
        /// </summary>
        [Fact]
        public void V_modeに積極的を指定すると両方の閾値が下がる()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.積極性モード, Consts.積極性モード名.積極的]);
            Assert.Equal(Consts.積極的モードのペア結合閾値, l_引数.A_ペア結合閾値);
            Assert.Equal(Consts.積極的モードのペア支持数閾値, l_引数.A_ペア支持数閾値);
        }

        /// <summary>
        /// -mode に標準を指定すると、素の既定値と一致することを検証する
        /// </summary>
        [Fact]
        public void V_modeに標準を指定すると素の既定値と一致する()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.積極性モード, Consts.積極性モード名.標準]);
            Assert.Equal(Consts.ペア結合閾値の既定値, l_引数.A_ペア結合閾値);
            Assert.Equal(Consts.ペア支持数閾値の既定値, l_引数.A_ペア支持数閾値);
        }

        /// <summary>
        /// -mode の後ろに個別の -pu/-pc を書けば、そちらで上書きできる (通常の CLI 引数と同じく、後に書いたものが勝つ)
        /// </summary>
        [Fact]
        public void V_modeの後ろに書いた個別指定が優先される()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス, Consts.引数キー.積極性モード, Consts.積極性モード名.保守的, Consts.引数キー.ペア結合閾値, C_ファイル名_0_5]);
            Assert.Equal(0.5M, l_引数.A_ペア結合閾値);
            Assert.Equal(Consts.保守的モードのペア支持数閾値, l_引数.A_ペア支持数閾値);
        }

        #endregion
    }
}
