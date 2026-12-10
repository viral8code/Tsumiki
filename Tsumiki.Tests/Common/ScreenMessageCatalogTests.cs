using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.Foundation;
using Xunit;

namespace Tsumiki.Tests.Common
{
    /// <summary>
    /// 標準の画面に出す文言の検査
    /// </summary>
    public class ScreenMessageCatalogTests
    {
        #region 定数

        /// <summary>
        /// 内訳の行の目印
        /// </summary>
        private const string C_内訳の目印 = "\n    ";

        /// <summary>
        /// 内訳として残る行
        /// </summary>
        private const string C_内訳の行 = "[Debug] 内訳";

        /// <summary>
        /// 画面にだけ出す行
        /// </summary>
        private const string C_画面だけの行 = "画面だけの要約";

        /// <summary>
        /// カタログを通さない行
        /// </summary>
        private const string C_そのままの行 = "そのままの内訳";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// どの文言も全量の文言の引数の数で絞れて、行数が言語で変わらない
        /// </summary>
        [Fact]
        public void V_全てのIDを絞っても引数の番号が合い行数が言語で揃う()
        {
            foreach (var l_ID in Enum.GetValues<メッセージID>())
            {
                var l_引数の数 = Regex.Matches(MessageCatalog.Get_書式(言語.英語, l_ID), @"(?<!\{)\{(\d+)").Select(x => int.Parse(x.Groups[1].Value) + 1).DefaultIfEmpty(0).Max();
                var l_引数 = Enumerable.Range(1, l_引数の数).Cast<object?>().ToArray();
                var l_行数 = Enum.GetValues<言語>().Select(x => ScreenMessageCatalog.Get_画面の文(x, l_ID, l_引数, C_画面だけの行)?.Split('\n').Length ?? 0).Distinct();
                _ = Assert.Single(l_行数);
            }
        }

        /// <summary>
        /// 件数がすべて 0 なら行ごと出さず、0 件の項目は並べない
        /// </summary>
        [Fact]
        public void V_0件の項目と行は出さない()
        {
            object?[] l_全部0 = [10, 0, 0, 0, 0, 0, 40, 40];
            Assert.Null(ScreenMessageCatalog.Get_画面の文(言語.日本語, メッセージID.票の少ない辺をペアで橋渡しした, l_全部0, C_画面だけの行));

            object?[] l_一部 = [10, 0, 3, 0, 0, 0, 40, 37];
            var l_文 = ScreenMessageCatalog.Get_画面の文(言語.日本語, メッセージID.票の少ない辺をペアで橋渡しした, l_一部, C_画面だけの行);
            Assert.Equal($"[PairBridge] 票の少ない辺も繋いだ: 配列 40 本 → 37 本{Environment.NewLine}    重なりで畳んだ 3 組", l_文);

            object?[] l_N無し = [100, 90, 5, 0, 0, 0, 0, 0, 0, 0, 0, 40, 35, 0];
            var l_道 = ScreenMessageCatalog.Get_画面の文(言語.英語, メッセージID.リードを辿って端を繋いだ, l_N無し, C_画面だけの行);
            Assert.Equal("[ReadWalk] Joined 5 end pair(s) by walking reads: 40 → 35 sequences", l_道);
            Assert.DoesNotContain(C_内訳の目印, l_道);
        }

        /// <summary>
        /// ファイルには水準によらず全量が残り、画面は水準で出し分ける
        /// </summary>
        /// <param name="p_水準の値">ログ水準</param>
        [Theory]
        [InlineData((int)ログ水準.最小)]
        [InlineData((int)ログ水準.標準)]
        [InlineData((int)ログ水準.詳細)]
        public void V_ファイルには全量を残し画面は水準で出し分ける(int p_水準の値)
        {
            var l_水準 = (ログ水準)p_水準の値;
            object?[] l_引数 = [10, 0, 3, 0, 0, 0, 40, 37];
            var l_全文 = Messages.Get_文言(メッセージID.票の少ない辺をペアで橋渡しした, l_引数);
            var l_短文 = ScreenMessageCatalog.Get_画面の文(Messages.A_言語, メッセージID.票の少ない辺をペアで橋渡しした, l_引数, l_全文)!;
            var l_ディレクトリ = Directory.CreateTempSubdirectory().FullName;
            var l_元の出力 = Console.Out;
            var l_元の水準 = Logger.A_水準;
            using var l_出力 = new StringWriter();
            Logger.V_終了_ファイル出力();
            Console.SetOut(l_出力);
            Logger.A_水準 = l_水準;
            try
            {
                Logger.V_開始_ファイル出力(l_ディレクトリ);
                Logger.V_出力(メッセージID.票の少ない辺をペアで橋渡しした, l_引数);
                Logger.V_出力_そのまま(C_そのままの行);
                Logger.V_出力_そのまま(C_内訳の行);
                Logger.V_出力_画面だけ(C_画面だけの行);
            }
            finally
            {
                Logger.V_終了_ファイル出力();
                Console.SetOut(l_元の出力);
                Logger.A_水準 = l_元の水準;
            }

            var l_ファイル = File.ReadAllText(Path.Combine(l_ディレクトリ, Consts.ログファイル名));
            Directory.Delete(l_ディレクトリ, recursive: true);
            Assert.Contains(l_全文, l_ファイル);
            Assert.Contains(C_そのままの行, l_ファイル);
            Assert.Contains(C_内訳の行, l_ファイル);
            Assert.DoesNotContain(C_画面だけの行, l_ファイル);

            var l_画面 = l_出力.ToString();
            Assert.Equal(l_水準 == ログ水準.標準, l_画面.Contains(l_短文));
            Assert.Equal(l_水準 == ログ水準.標準, l_画面.Contains(C_画面だけの行));
            Assert.Equal(l_水準 == ログ水準.詳細, l_画面.Contains(l_全文));
            Assert.Equal(l_水準 == ログ水準.詳細, l_画面.Contains(C_そのままの行));
            Assert.Equal(l_水準 == ログ水準.詳細, l_画面.Contains(C_内訳の行));
        }

        /// <summary>
        /// 見出しの長さが違っても統計の区切りの位置が揃う
        /// </summary>
        [Fact]
        public void V_統計の行は桁が揃う()
        {
            var l_統計 = AssemblyStatsReporter.Get_統計(["ACGTACGT", "ACGT"]);
            var l_短い = AssemblyStatsReporter.Get_画面の統計行("unitigs (>=500bp)", l_統計);
            var l_長い = AssemblyStatsReporter.Get_画面の統計行("scaffolds (local assembly) (N-split, >=500bp)", l_統計);
            Assert.Equal(l_短い.IndexOf(':'), l_長い.IndexOf(':'));
            Assert.EndsWith($": {l_統計}", l_短い);
        }

        #endregion
    }
}
