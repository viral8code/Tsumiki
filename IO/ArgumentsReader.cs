using Tsumiki.Commons;
using Tsumiki.Models.Foundation;

namespace Tsumiki.IO
{
    /// <summary>
    /// コマンドライン引数を読み取る
    /// </summary>
    internal class ArgumentsReader
    {
        #region 定数

        /// <summary>
        /// 選択肢の区切り
        /// </summary>
        private const string C_選択肢の区切り = ", ";

        #endregion

        #region 内部変数

        /// <summary>
        /// 最終段だけを流す指定と一緒に使えない引数
        /// </summary>
        private static readonly string[] _最終段の入力元と併用できないキー群 = [Consts.引数キー.最終段の入力の書き出し, Consts.引数キー.再開, Consts.引数キー.準備のみ];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// コマンドライン引数を実行時引数へ組み立てて返す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>実行時引数</returns>
        public static Parameters Get_実行時引数(string[] p_引数列)
        {
            var l_引数 = new Parameters();
            l_引数.V_適用_既定の機能();
            HashSet<string> l_指定済み = [];
            var l_キー = string.Empty;
            var l_位置 = 0;
            try
            {
                while (l_位置 < p_引数列.Length)
                {
                    l_キー = p_引数列[l_位置++];
                    _ = l_指定済み.Add(l_キー);
                    switch (l_キー)
                    {
                        case Consts.引数キー.リード1のパス:
                            l_引数.A_順リードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.リード2のパス:
                            l_引数.A_逆リードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.シングルのパス:
                            l_引数.A_シングルのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.ロングリードのパス:
                            l_引数.A_ロングリードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.k長:
                            l_引数.Set_k長一覧(Get_値(p_引数列, l_位置++).Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).Select(int.Parse));
                            break;
                        case Consts.引数キー.エラー訂正k長:
                            l_引数.A_エラー訂正k長 = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.kmerカットオフ:
                            l_引数.A_kmerカットオフ = ulong.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.Phredオフセット:
                            l_引数.A_Phredオフセット = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.クオリティカットオフ:
                            l_引数.A_クオリティカットオフ = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.品質トリム閾値:
                            l_引数.A_品質トリム閾値 = int.Parse(Get_値(p_引数列, l_位置++));
                            if (l_引数.A_品質トリム閾値 < 0)
                            {
                                throw new ArgumentException(Messages.Get_文言(メッセージID.引数_0以上, l_キー));
                            }

                            break;
                        case Consts.引数キー.メモリ予算:
                            l_引数.A_メモリ予算 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.メモリ上限:
                            l_引数.A_メモリ上限 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.インサートサイズ:
                            l_引数.A_インサートサイズ = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.一時ディレクトリ削除:
                            l_引数.A_Is一時ディレクトリ削除 = true;
                            break;
                        case Consts.引数キー.一時ディレクトリ:
                            l_引数.A_一時ディレクトリ = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.スレッド数:
                            l_引数.A_スレッド数 = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.ペア結合閾値:
                            l_引数.A_ペア結合閾値 = decimal.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.ペア支持数閾値:
                            l_引数.A_ペア支持数閾値 = ulong.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.目標深度:
                            l_引数.A_目標深度 = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.ヘルプ or Consts.引数キー.ヘルプの別名:
                            l_引数.A_Isヘルプモード = true;
                            break;
                        case Consts.引数キー.バージョン or Consts.引数キー.バージョンの別名:
                            l_引数.A_Isバージョンモード = true;
                            break;
                        case Consts.引数キー.エラー訂正なし:
                            l_引数.A_Isエラー訂正 = false;
                            break;
                        case Consts.引数キー.前処理なし:
                            l_引数.A_Is前処理 = false;
                            break;
                        case Consts.引数キー.言語:
                            l_引数.A_言語 = Get_言語(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.積極性モード:
                            V_適用_積極性モード(l_引数, Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.継ぎ目モデル:
                            l_引数.A_継ぎ目モデル = JunctionRiskModelReader.Get_読込(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.再開:
                            l_引数.A_Is再開 = true;
                            break;
                        case Consts.引数キー.オンメモリ:
                            l_引数.A_Isオンメモリ = true;
                            break;
                        case Consts.引数キー.準備のみ:
                            l_引数.A_Is準備のみ = true;
                            break;
                        case Consts.引数キー.最終段の入力の書き出し:
                            l_引数.A_最終段の入力の書き出し先 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.最終段の入力元:
                            l_引数.A_最終段の入力元 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.ログ水準:
                            l_引数.A_ログ水準 = Get_ログ水準(Get_値(p_引数列, l_位置++));
                            break;
                        default:
                            throw new ArgumentException(Messages.Get_文言(メッセージID.引数_知らない引数, l_キー));
                    }
                }
            }
            catch (Exception l_例外) when (l_例外 is FormatException or OverflowException)
            {
                throw new ArgumentException(Messages.Get_文言(メッセージID.引数_値が読めない, l_キー, p_引数列[l_位置 - 1]), l_例外);
            }

            if (l_引数.A_Isヘルプモード || l_引数.A_Isバージョンモード)
            {
                return l_引数;
            }

            if (!l_指定済み.Contains(Consts.引数キー.継ぎ目モデル) && JunctionRiskModelReader.Get_読込_あれば(Path.Combine(AppContext.BaseDirectory, Consts.継ぎ目モデルのファイル名)) is { } l_見つけたモデル)
            {
                l_引数.A_継ぎ目モデル = l_見つけたモデル;
            }

            if (string.IsNullOrWhiteSpace(l_引数.A_順リードのパス) && !string.IsNullOrWhiteSpace(l_引数.A_逆リードのパス))
            {
                l_引数.A_順リードのパス = l_引数.A_逆リードのパス;
                l_引数.A_逆リードのパス = string.Empty;
            }

            if (l_引数.A_順リードの指定数 == 0)
            {
                throw new ArgumentException(Messages.Get_文言(メッセージID.引数_リード未指定, Consts.引数キー.リード1のパス));
            }

            if (!l_引数.A_Isライブラリ数が一致)
            {
                throw new ArgumentException(Messages.Get_文言(メッセージID.引数_ライブラリ数不一致, Consts.引数キー.リード1のパス, Consts.引数キー.リード2のパス));
            }

            if (Get_重なったパス(l_引数.A_ライブラリ群) is { } l_重なったパス)
            {
                throw new ArgumentException(Messages.Get_文言(メッセージID.引数_同じファイル, l_重なったパス));
            }

            if (Get_相反する指定(l_指定済み, l_引数) is { } l_理由)
            {
                throw new ArgumentException(l_理由);
            }

            if (!l_指定済み.Contains(Consts.引数キー.メモリ予算))
            {
                l_引数.Set_メモリ上限からのメモリ予算();
            }

            return l_引数;
        }

        /// <summary>
        /// 同時に指定すると意味が通らない組を探す
        /// </summary>
        /// <param name="p_指定済み">コマンドラインに書かれたキー</param>
        /// <param name="p_引数">組み立て済みの実行時引数</param>
        /// <returns>見つかれば理由、無ければ null</returns>
        public static string? Get_相反する指定(IReadOnlySet<string> p_指定済み, Parameters p_引数)
        {
            var l_Isオンメモリ = p_指定済み.Contains(Consts.引数キー.オンメモリ);
            if (l_Isオンメモリ && p_指定済み.Contains(Consts.引数キー.メモリ予算))
            {
                return Messages.Get_文言(メッセージID.併用_オンメモリと予算, Consts.引数キー.オンメモリ, Consts.引数キー.メモリ予算);
            }

            if (l_Isオンメモリ && p_指定済み.Contains(Consts.引数キー.再開))
            {
                return Messages.Get_文言(メッセージID.併用_オンメモリと再開, Consts.引数キー.オンメモリ, Consts.引数キー.再開);
            }

            if (l_Isオンメモリ && p_指定済み.Contains(Consts.引数キー.準備のみ))
            {
                return Messages.Get_文言(メッセージID.併用_オンメモリと準備, Consts.引数キー.オンメモリ, Consts.引数キー.準備のみ);
            }

            if (p_指定済み.Contains(Consts.引数キー.最終段の入力元) && _最終段の入力元と併用できないキー群.FirstOrDefault(p_指定済み.Contains) is { } l_併用できないキー)
            {
                return Messages.Get_文言(メッセージID.併用_最終段, Consts.引数キー.最終段の入力元, l_併用できないキー);
            }

            if (p_指定済み.Contains(Consts.引数キー.インサートサイズ) && p_引数.A_ライブラリ群.Count(x => !string.IsNullOrWhiteSpace(x.A_逆リード)) > 1)
            {
                return Messages.Get_文言(メッセージID.併用_挿入長と複数ライブラリ, Consts.引数キー.インサートサイズ);
            }

            return p_引数.A_メモリ上限バイト数 is { } l_上限 && p_指定済み.Contains(Consts.引数キー.メモリ予算) && p_引数.A_メモリ予算バイト数 >= l_上限 ? Messages.Get_文言(メッセージID.併用_予算が上限以上, Consts.引数キー.メモリ予算, Consts.引数キー.メモリ上限) : null;
        }

        /// <summary>
        /// 引数を読み終える前の誤りも選んだ言語で出せるように、-lang の値だけを先に探す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>言語、指定が無いか読めなければ null</returns>
        public static 言語? Get_先読みの言語(IReadOnlyList<string> p_引数列)
        {
            var l_名前 = p_引数列.Zip(p_引数列.Skip(1)).LastOrDefault(x => x.First == Consts.引数キー.言語).Second;
            return l_名前 switch
            {
                Consts.言語名.日本語 => 言語.日本語,
                Consts.言語名.英語 => 言語.英語,
                Consts.言語名.中国語 => 言語.中国語,
                _ => null,
            };
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// キーに続く値を取り出す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <param name="p_位置">値の位置</param>
        /// <returns>値</returns>
        private static string Get_値(string[] p_引数列, int p_位置)
        {
            return p_位置 < p_引数列.Length ? p_引数列[p_位置] : throw new ArgumentException(Messages.Get_文言(メッセージID.引数_値がない, p_引数列[^1]));
        }

        /// <summary>
        /// 2 度渡されたリードのファイルを探す
        /// </summary>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <returns>2 度目に出たパス、無ければ null</returns>
        private static string? Get_重なったパス(IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            HashSet<string> l_既出 = new(OperatingSystem.IsWindows() ? StringComparer.OrdinalIgnoreCase : StringComparer.Ordinal);
            return p_ライブラリ群.SelectMany(static x => new[] { x.A_順リード, x.A_逆リード }).FirstOrDefault(x => !string.IsNullOrWhiteSpace(x) && !l_既出.Add(Path.GetFullPath(x)));
        }

        /// <summary>
        /// -lang に渡された言語名を解釈する
        /// </summary>
        /// <param name="p_言語名"></param>
        /// <returns></returns>
        private static 言語 Get_言語(string p_言語名)
        {
            return p_言語名 switch
            {
                Consts.言語名.日本語 => 言語.日本語,
                Consts.言語名.英語 => 言語.英語,
                Consts.言語名.中国語 => 言語.中国語,
                _ => throw new ArgumentException(Messages.Get_文言(メッセージID.引数_選択肢, Consts.引数キー.言語, p_言語名, string.Join(C_選択肢の区切り, Consts.言語名.日本語, Consts.言語名.英語, Consts.言語名.中国語))),
            };
        }

        /// <summary>
        /// -log に渡された水準名を解釈する
        /// </summary>
        /// <param name="p_水準名"></param>
        /// <returns></returns>
        private static ログ水準 Get_ログ水準(string p_水準名)
        {
            return p_水準名 switch
            {
                Consts.ログ水準名.最小 => ログ水準.最小,
                Consts.ログ水準名.標準 => ログ水準.標準,
                Consts.ログ水準名.詳細 => ログ水準.詳細,
                _ => throw new ArgumentException(Messages.Get_文言(メッセージID.引数_選択肢, Consts.引数キー.ログ水準, p_水準名, string.Join(C_選択肢の区切り, Consts.ログ水準名.最小, Consts.ログ水準名.標準, Consts.ログ水準名.詳細))),
            };
        }

        /// <summary>
        /// -pu (優勢閾値) と -pc (支持数閾値) を、完全性/正確性のどちらに倒すかの 1 軸で束ねて適用する
        /// </summary>
        /// <param name="p_引数"></param>
        /// <param name="p_モード名"></param>
        private static void V_適用_積極性モード(Parameters p_引数, string p_モード名)
        {
            switch (p_モード名)
            {
                case Consts.積極性モード名.保守的:
                    p_引数.A_ペア結合閾値 = Consts.保守的モードのペア結合閾値;
                    p_引数.A_ペア支持数閾値 = Consts.保守的モードのペア支持数閾値;
                    break;
                case Consts.積極性モード名.標準:
                    p_引数.A_ペア結合閾値 = Consts.ペア結合閾値の既定値;
                    p_引数.A_ペア支持数閾値 = Consts.ペア支持数閾値の既定値;
                    break;
                case Consts.積極性モード名.積極的:
                    p_引数.A_ペア結合閾値 = Consts.積極的モードのペア結合閾値;
                    p_引数.A_ペア支持数閾値 = Consts.積極的モードのペア支持数閾値;
                    break;
                default:
                    throw new ArgumentException(Messages.Get_文言(メッセージID.引数_選択肢, Consts.引数キー.積極性モード, p_モード名, string.Join(C_選択肢の区切り, Consts.積極性モード名.保守的, Consts.積極性モード名.標準, Consts.積極性モード名.積極的)));
            }
        }

        #endregion
    }
}
