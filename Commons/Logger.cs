using Tsumiki.Models.Foundation;

namespace Tsumiki.Commons
{
    /// <summary>
    /// 進行状況と結果を、画面とファイルへ書き出す
    /// </summary>
    internal class Logger
    {
        #region 定数

        /// <summary>
        /// 控えの上限
        /// </summary>
        private const int C_控えの上限 = 10_000;

        #endregion

        #region 内部変数

        /// <summary>
        /// 錠
        /// </summary>
        private static readonly Lock _錠 = new();

        /// <summary>
        /// 全量を残す書き出し先、まだ開いていなければ null
        /// </summary>
        private static StreamWriter? _ファイル;

        /// <summary>
        /// 全量を残すファイルのパス、まだ開いていなければ null
        /// </summary>
        private static string? _ファイルのパス;

        /// <summary>
        /// 一時ディレクトリを作る前に出た行の控え
        /// </summary>
        private static readonly List<string> _書き出し待ち = [];

        /// <summary>
        /// 画面に最後に出したのが空行か
        /// </summary>
        private static bool _Is直前が空行;

        #endregion

        #region プロパティ

        /// <summary>
        /// 画面へ出す量
        /// </summary>
        public static ログ水準 A_水準 { get; set; } = ログ水準.標準;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 以降の出力をファイルにも残す
        /// </summary>
        /// <param name="p_一時ディレクトリ"></param>
        public static void V_開始_ファイル出力(string p_一時ディレクトリ)
        {
            lock (_錠)
            {
                if (_ファイル is not null)
                {
                    return;
                }

                _ファイルのパス = Path.Combine(p_一時ディレクトリ, Consts.ログファイル名);
                _ファイル = new StreamWriter(_ファイルのパス, append: true)
                {
                    AutoFlush = true,
                };
                foreach (var l_行 in _書き出し待ち)
                {
                    _ファイル.WriteLine(l_行);
                }

                _書き出し待ち.Clear();
            }
        }

        /// <summary>
        /// 標準出力へ 1 行出す、標準の画面では絞った文にする
        /// </summary>
        /// <param name="p_ID"></param>
        /// <param name="p_引数"></param>
        public static void V_出力(メッセージID p_ID, params object?[] p_引数)
        {
            var l_文 = Messages.Get_文言(p_ID, p_引数);
            V_書き出し(l_文, ScreenMessageCatalog.Get_画面の文(Messages.A_言語, p_ID, p_引数, l_文), p_Is標準エラー: false);
        }

        /// <summary>
        /// 標準エラーへ 1 行出す
        /// </summary>
        /// <param name="p_ID"></param>
        /// <param name="p_引数"></param>
        public static void V_出力_標準エラー(メッセージID p_ID, params object?[] p_引数)
        {
            var l_文 = Messages.Get_文言(p_ID, p_引数);
            V_書き出し(l_文, l_文, p_Is標準エラー: true);
        }

        /// <summary>
        /// カタログを通さない内訳を出す、画面には詳細の水準でだけ出る
        /// </summary>
        /// <param name="p_文"></param>
        public static void V_出力_そのまま(string p_文)
        {
            V_書き出し(p_文, p_画面の行: null, p_Is標準エラー: false);
        }

        /// <summary>
        /// 標準の水準の画面にだけ出し、ファイルには残さない
        /// </summary>
        /// <param name="p_文">ファイルへ残す行を言い直した要約</param>
        public static void V_出力_画面だけ(string p_文)
        {
            lock (_錠)
            {
                if (A_水準 == ログ水準.標準)
                {
                    V_画面へ(p_文);
                }
            }
        }

        /// <summary>
        /// 止まった理由を画面へ 1 行で出し、例外の全文はファイルへ残す
        /// </summary>
        /// <param name="p_理由">画面に出す理由の行</param>
        /// <param name="p_例外">止まった元の例外</param>
        /// <param name="p_Is想定内">入力や使い方の誤りのように、理由の行だけで直せるもの</param>
        public static void V_出力_停止(string p_理由, Exception p_例外, bool p_Is想定内)
        {
            V_書き出し(p_理由, p_理由, p_Is標準エラー: true);
            var l_全文 = p_例外.ToString();
            lock (_錠)
            {
                if (_ファイル is { } l_ファイル)
                {
                    l_ファイル.WriteLine(l_全文);
                }
            }

            if (_ファイルのパス is { } l_パス)
            {
                V_出力_標準エラー(メッセージID.停止_記録, l_パス);
            }
            else if (!p_Is想定内)
            {
                V_書き出し(l_全文, l_全文, p_Is標準エラー: true);
            }
        }

        /// <summary>
        /// 現在時刻を出力する
        /// </summary>
        public static void V_出力_タイムスタンプ()
        {
            V_出力(メッセージID.タイムスタンプ, DateTime.Now);
        }

        /// <summary>
        /// 区切りの空行
        /// </summary>
        public static void V_出力_空行()
        {
            V_書き出し(string.Empty, string.Empty, p_Is標準エラー: false);
        }

        /// <summary>
        /// 記録を閉じる
        /// </summary>
        public static void V_終了_ファイル出力()
        {
            lock (_錠)
            {
                _ファイル?.Dispose();
                _ファイル = null;
                _ファイルのパス = null;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 行を、必要ならば画面へ出し、常にファイルへ残す
        /// </summary>
        /// <param name="p_行">ファイルへ残す行</param>
        /// <param name="p_画面の行">標準の水準で画面に出す行、出さないなら null</param>
        /// <param name="p_Is標準エラー"></param>
        private static void V_書き出し(string p_行, string? p_画面の行, bool p_Is標準エラー)
        {
            lock (_錠)
            {
                if (_ファイル is { } l_ファイル)
                {
                    l_ファイル.WriteLine(p_行);
                }
                else if (_書き出し待ち.Count < C_控えの上限)
                {
                    _書き出し待ち.Add(p_行);
                }

                if (p_Is標準エラー)
                {
                    Console.Error.WriteLine(p_行);
                    return;
                }

                var l_必要な水準 = Get_水準(p_行);
                if (l_必要な水準 > A_水準)
                {
                    return;
                }

                var l_画面の行 = A_水準 == ログ水準.標準 && l_必要な水準 == ログ水準.標準 ? p_画面の行 : p_行;
                if (l_画面の行 is not null)
                {
                    V_画面へ(l_画面の行);
                }
            }
        }

        /// <summary>
        /// 画面へ書く、標準の水準では空行を続けない
        /// </summary>
        /// <param name="p_行"></param>
        private static void V_画面へ(string p_行)
        {
            var l_Is空行 = p_行.Length == 0;
            if (!(l_Is空行 && _Is直前が空行 && A_水準 == ログ水準.標準))
            {
                Console.WriteLine(p_行);
            }

            _Is直前が空行 = l_Is空行;
        }

        /// <summary>
        /// その行を出すのに必要な水準
        /// </summary>
        /// <param name="p_行"></param>
        /// <returns></returns>
        private static ログ水準 Get_水準(string p_行)
        {
            return p_行.StartsWith(Consts.ログ目印.詳細, StringComparison.Ordinal) ? ログ水準.詳細 : p_行.StartsWith(Consts.ログ目印.結果, StringComparison.Ordinal) ? ログ水準.最小 : ログ水準.標準;
        }

        #endregion
    }
}
