using System.Buffers;
using Tsumiki.Commons;
using Tsumiki.Cores.Mapping;
using Tsumiki.IO;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Mapping;
using Tsumiki.Models.Polishing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Polishing
{
    /// <summary>
    /// 最終配列に元リードを貼り直し、各位置の塩基の多数決で置換を直す
    /// </summary>
    internal static class Polisher
    {
        #region 定数

        /// <summary>
        /// 項目 polishing
        /// </summary>
        private const string C_項目_polishing = "polishing";

        /// <summary>
        /// リードの置き場所を探す種にする長さ
        /// </summary>
        private const int C_シード長 = 21;

        /// <summary>
        /// 投票に使う整列として意味を持つ最小の対応塩基数
        /// </summary>
        private const int C_最小整列長 = C_シード長;

        /// <summary>
        /// 置換を認めるのに必要な、その位置の深度
        /// </summary>
        private const int C_訂正に必要な深度 = 5;

        /// <summary>
        /// 置換を認めるのに必要な、対立塩基の占有率
        /// </summary>
        private const double C_訂正に必要な占有率 = 0.7D;

        /// <summary>
        /// 対立塩基の占有率が C_訂正に必要な占有率 に届かないとき、票が割れた候補にするのに必要な占有率
        /// </summary>
        private const double C_票が割れた候補に要る占有率 = 0.3D;

        /// <summary>
        /// 深度が不足しているとみなす、中央値に対する比
        /// </summary>
        private const double C_深度不足とみなす比 = 0.2D;

        /// <summary>
        /// 深さがこの倍以上の位置は、反復のコピーのリードが重なっているとみなして書き換えない
        /// </summary>
        private const double C_書き換えない深度の比 = 1.5D;

        /// <summary>
        /// 深度のヒストグラムを取る上限
        /// </summary>
        private const int C_深度ヒストグラムの上限 = 65_535;

        /// <summary>
        /// 票を数える塩基の文字
        /// </summary>
        private static readonly SearchValues<char> C_塩基 = SearchValues.Create([Consts.塩基コード.A, Consts.塩基コード.C, Consts.塩基コード.G, Consts.塩基コード.T]);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// p_FASTAパス を磨いて p_出力パス へ書き出す
        /// </summary>
        /// <param name="p_FASTAパス"></param>
        /// <param name="p_ライブラリ群">ライブラリごとのリードの組</param>
        /// <param name="p_出力パス"></param>
        /// <returns></returns>
        public static ポリッシュ統計? Get_磨いた結果(string p_FASTAパス, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, string p_出力パス)
        {
            using var l_計測 = new StageTimer(C_項目_polishing);
            var l_エントリ群 = FastaReader.Get_全エントリ(p_FASTAパス);
            if (l_エントリ群.Count == 0)
            {
                return null;
            }

            var l_配列群 = l_エントリ群.Select(x => x.A_配列.ToCharArray()).ToList();
            var l_総延長 = l_配列群.Sum(x => (long)x.Length);
            Logger.V_出力(メッセージID.ポリッシュの索引構築, l_エントリ群.Count, l_総延長);
            var l_マッパー = new ReadMapper([.. l_配列群.Select(x => new string(x))]);
            if (l_配列群.All(x => x.Length < C_シード長))
            {
                Logger.V_出力(メッセージID.ポリッシュの種が無い, C_シード長);
                return null;
            }

            var l_数える得票 = new 塩基の得票(l_配列群);
            var l_数える掛からない得票 = new 塩基の得票(l_配列群);
            var l_数える逆鎖の得票 = new 塩基の得票(l_配列群);
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_マップ数 = new long[l_スレッド数];
            var l_棄却数 = new long[l_スレッド数];
            var l_最大リード長 = new int[l_スレッド数];
            string[] l_リードのパス群 = [.. p_ライブラリ群.SelectMany(x => new[] { x.A_順リード, x.A_逆リード })];
            Logger.V_出力(メッセージID.ポリッシュのマッピング開始);
            ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 256, FastqReader.Get_生リード列(l_リードのパス群), (l_リード, l_ワーカー番号) =>
            {
                l_最大リード長[l_ワーカー番号] = Math.Max(l_最大リード長[l_ワーカー番号], l_リード.Length);
                if (Is成功_集計_塩基票(l_リード, l_マッパー, l_配列群, l_数える得票, l_数える掛からない得票, l_数える逆鎖の得票))
                {
                    l_マップ数[l_ワーカー番号]++;
                }
                else
                {
                    l_棄却数[l_ワーカー番号]++;
                }
            });
            var l_得票 = l_数える得票.Get_まとめた票();
            var l_掛からない得票 = l_数える掛からない得票.Get_まとめた票();
            var l_逆鎖の得票 = l_数える逆鎖の得票.Get_まとめた票();
            var l_中央値 = Get_深度中央値(l_配列群, l_得票);
            Logger.V_出力(メッセージID.ポリッシュの深度中央値, l_中央値);
            List<ポリッシュの書き換え候補> l_候補群 = [.. Get_両方の票で残る候補群(Get_書き換え候補群(l_配列群, l_得票, l_中央値, out var l_深度不足数, out var l_評価位置数), Get_書き換え候補群(l_配列群, l_掛からない得票, l_中央値, out _, out _)).Where(x => Is両方の向きが支える(x, l_得票, l_逆鎖の得票))];
            var l_訂正数 = V_書き換え([.. l_エントリ群.Select(static x => x.A_ID)], l_配列群, l_候補群, l_マッパー, l_リードのパス群, l_最大リード長.Max(), l_スレッド数);
            using (var l_書き込み = new FastaWriter(p_出力パス))
            {
                for (var l_エントリ群の番号 = 0; l_エントリ群の番号 < l_エントリ群.Count; l_エントリ群の番号++)
                {
                    l_書き込み.V_書き込み(l_エントリ群[l_エントリ群の番号].A_ID, new string(l_配列群[l_エントリ群の番号]));
                }
            }

            return new ポリッシュ統計(A_配列数: l_エントリ群.Count, A_総延長: l_総延長, A_マップされたリード数: l_マップ数.Sum(), A_棄却されたリード数: l_棄却数.Sum(), A_訂正した塩基数: l_訂正数, A_深度不足の位置数: l_深度不足数, A_評価できた位置数: l_評価位置数, A_深度の中央値: l_中央値);
        }

        /// <summary>
        /// ポリッシュの結果をログへ出力する
        /// </summary>
        /// <param name="p_統計">ポリッシュの結果</param>
        public static void V_出力_統計(ポリッシュ統計? p_統計)
        {
            if (p_統計 is not { } l_統計)
            {
                Logger.V_出力(メッセージID.ポリッシュを行えず);
                return;
            }

            Logger.V_出力(メッセージID.ポリッシュのマッピング結果, l_統計.A_マップされたリード数, l_統計.A_棄却されたリード数);
            Logger.V_出力(メッセージID.ポリッシュの訂正結果, l_統計.A_訂正した塩基数, l_統計.A_総延長);
            Logger.V_出力(メッセージID.ポリッシュの深度不足, l_統計.A_深度不足の位置数, l_統計.A_評価できた位置数, l_統計.A_深度不足率 * 100D);
        }

        /// <summary>
        /// 配置を得票に使うか: 配列に置け、ほかの場所より得点が高く、整列が種の長さ以上
        /// </summary>
        /// <param name="p_配置">リードの配置</param>
        /// <returns></returns>
        internal static bool Is投票に使う配置(リード配置 p_配置)
        {
            return p_配置.A_配列番号 >= 0 && p_配置.A_信頼度 != 0 && p_配置.A_整列位置群.Count >= C_最小整列長;
        }

        /// <summary>
        /// 整列が N に掛かるか: 整列した参照の最初の位置から最後の位置までに N があるか (リードの端が N の中で終わっても、整列が N の手前で止まれば掛からない)
        /// </summary>
        /// <param name="p_配置">リードの配置 (整列が 1 つ以上)</param>
        /// <param name="p_配列">配置先の配列</param>
        /// <returns>N か未確認の繋ぎ目の印があれば真</returns>
        internal static bool IsNに掛かる整列(リード配置 p_配置, char[] p_配列)
        {
            return IsNを含む範囲(p_配列, p_配置.A_整列位置群[0].A_参照位置, p_配置.A_整列位置群[^1].A_参照位置);
        }

        /// <summary>
        /// 配列の p_最初 から p_最後 まで (両端を含む) に N があるか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_最初">範囲の最初の位置</param>
        /// <param name="p_最後">範囲の最後の位置</param>
        /// <returns>N か未確認の繋ぎ目の印があれば真</returns>
        internal static bool IsNを含む範囲(char[] p_配列, int p_最初, int p_最後)
        {
            return p_配列.AsSpan(p_最初, p_最後 - p_最初 + 1).IndexOfAny(Consts.塩基コード.N, Consts.未確認の繋ぎ目) >= 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 本のリードを置ける場所へ置き、各位置の得票を加算する。整列が N に掛からない配置は、掛からない配置だけの得票にも加算する
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_マッパー"></param>
        /// <param name="p_配列群">配置先の配列</param>
        /// <param name="p_得票">全部の配置の得票</param>
        /// <param name="p_掛からない得票">整列が N に掛からない配置だけの得票</param>
        /// <param name="p_逆鎖の得票">全部の配置のうち、逆鎖に置いたリードだけの得票</param>
        /// <returns></returns>
        private static bool Is成功_集計_塩基票(string p_リード, ReadMapper p_マッパー, IReadOnlyList<char[]> p_配列群, 塩基の得票 p_得票, 塩基の得票 p_掛からない得票, 塩基の得票 p_逆鎖の得票)
        {
            var l_配置 = p_マッパー.Get_配置(p_リード);
            if (!Is投票に使う配置(l_配置))
            {
                return false;
            }

            var l_配列 = p_配列群[l_配置.A_配列番号];
            塩基の得票?[] l_足す先 = [p_得票, l_配置.A_Is逆鎖 ? p_逆鎖の得票 : null, IsNに掛かる整列(l_配置, l_配列) ? null : p_掛からない得票];
            if (l_配置.A_整列位置群 is 対角線の整列位置群 l_対角線)
            {
                V_足す_続いた整列(l_対角線.A_照合リード, 0, l_対角線.A_照合リード.Length, l_配置.A_配列番号, l_配列, l_対角線.A_開始, l_足す先);
            }
            else
            {
                V_足す_整列(p_リード, l_配置, l_配列, l_足す先);
            }

            return l_配置.A_整列位置群.Count >= C_最小整列長;
        }

        /// <summary>
        /// 挿入か欠失のある整列を、続いた区間に分けて票を足す
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_配置"></param>
        /// <param name="p_配列">配置先の配列</param>
        /// <param name="p_足す先">null は飛ばす</param>
        private static void V_足す_整列(string p_リード, リード配置 p_配置, char[] p_配列, 塩基の得票?[] p_足す先)
        {
            var l_照合リード = p_配置.A_Is逆鎖 ? 塩基の詰め替え.Get_逆相補(p_リード) : p_リード;
            var l_位置群 = p_配置.A_整列位置群;
            var l_区間の最初 = 0;
            for (var l_番号 = 1; l_番号 <= l_位置群.Count; l_番号++)
            {
                if (l_番号 < l_位置群.Count && l_位置群[l_番号].A_参照位置 == l_位置群[l_番号 - 1].A_参照位置 + 1 && Math.Abs(l_位置群[l_番号].A_リード位置 - l_位置群[l_番号 - 1].A_リード位置) == 1)
                {
                    continue;
                }

                var l_最初 = l_位置群[l_区間の最初];
                V_足す_続いた整列(l_照合リード, p_配置.A_Is逆鎖 ? p_リード.Length - 1 - l_最初.A_リード位置 : l_最初.A_リード位置, l_番号 - l_区間の最初, p_配置.A_配列番号, p_配列, l_最初.A_参照位置, p_足す先);
                l_区間の最初 = l_番号;
            }
        }

        /// <summary>
        /// リードと配列が 1 塩基ずつ続いて対になる区間の票を足す
        /// </summary>
        /// <param name="p_照合リード">配列の向きに合わせたリード</param>
        /// <param name="p_リードの開始">照合リードでの区間の始まり</param>
        /// <param name="p_長さ">区間の長さ</param>
        /// <param name="p_配列番号"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_配列の開始">配列での区間の始まり</param>
        /// <param name="p_足す先">null は飛ばす</param>
        private static void V_足す_続いた整列(string p_照合リード, int p_リードの開始, int p_長さ, int p_配列番号, char[] p_配列, int p_配列の開始, 塩基の得票?[] p_足す先)
        {
            var l_リード = p_照合リード.AsSpan(p_リードの開始, p_長さ);
            var l_区間の配列 = p_配列.AsSpan(p_配列の開始, p_長さ);
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_一致 = l_リード[l_位置..].CommonPrefixLength(l_区間の配列[l_位置..]);
                var l_塩基でない位置 = l_リード.Slice(l_位置, l_一致).IndexOfAnyExcept(C_塩基);
                l_一致 = l_塩基でない位置 < 0 ? l_一致 : l_塩基でない位置;
                foreach (var l_票 in p_足す先)
                {
                    if (l_一致 > 0)
                    {
                        l_票?.V_足す_区間(p_配列番号, p_配列の開始 + l_位置, p_配列の開始 + l_位置 + l_一致);
                    }

                    if (l_位置 + l_一致 < p_長さ && 塩基の詰め替え.Get_値(l_リード[l_位置 + l_一致]) is not 塩基の詰め替え.C_無効な値 and var l_塩基)
                    {
                        l_票?.V_足す_塩基(p_配列番号, p_配列の開始 + l_位置 + l_一致, l_塩基);
                    }
                }

                l_位置 += l_一致;
            }
        }

        /// <summary>
        /// 全部の配置の得票で作った書き換えの候補のうち、整列が N に掛からない配置だけの得票でも同じ位置を同じ塩基に書き換える候補だけを残す
        /// </summary>
        /// <param name="p_全部の候補群">全部の配置の得票で作った候補</param>
        /// <param name="p_掛からない候補群">整列が N に掛からない配置だけの得票で作った候補</param>
        /// <returns>両方にある候補 (全部の配置の得票の候補をそのまま返す)</returns>
        private static List<ポリッシュの書き換え候補> Get_両方の票で残る候補群(List<ポリッシュの書き換え候補> p_全部の候補群, List<ポリッシュの書き換え候補> p_掛からない候補群)
        {
            var l_掛からない候補 = p_掛からない候補群.Select(static x => (x.A_配列番号, x.A_位置, x.A_書き換える塩基)).ToHashSet();
            return [.. p_全部の候補群.Where(x => l_掛からない候補.Contains((x.A_配列番号, x.A_位置, x.A_書き換える塩基)))];
        }

        /// <summary>
        /// 書き換える塩基を、順鎖に置いたリードと逆鎖に置いたリードの両方が支えるか (片方の向きにだけ出る塩基は読み誤りとみる)
        /// </summary>
        /// <param name="p_候補">書き換えの候補</param>
        /// <param name="p_得票">全部の配置の得票</param>
        /// <param name="p_逆鎖の得票">逆鎖に置いたリードだけの得票</param>
        /// <returns>どちらの向きにも 1 本以上あれば真</returns>
        private static bool Is両方の向きが支える(ポリッシュの書き換え候補 p_候補, int[][] p_得票, int[][] p_逆鎖の得票)
        {
            var l_添字 = (p_候補.A_位置 * 4) + Util.Get_塩基ID(p_候補.A_書き換える塩基) - 1;
            var l_逆鎖 = p_逆鎖の得票[p_候補.A_配列番号][l_添字];
            return l_逆鎖 > 0 && l_逆鎖 < p_得票[p_候補.A_配列番号][l_添字];
        }

        /// <summary>
        /// リードが載っている位置での深度の中央値
        /// </summary>
        /// <param name="p_配列群"></param>
        /// <param name="p_得票"></param>
        /// <returns></returns>
        private static double Get_深度中央値(List<char[]> p_配列群, int[][] p_得票)
        {
            var l_ヒストグラム = new long[C_深度ヒストグラムの上限 + 1];
            var l_総数 = 0L;
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                for (var l_位置 = 0; l_位置 < p_配列群[l_配列群の番号].Length; l_位置++)
                {
                    if (p_配列群[l_配列群の番号][l_位置] == 'N')
                    {
                        continue;
                    }

                    var l_深度 = Get_深度(p_得票[l_配列群の番号], l_位置);
                    if (l_深度 == 0)
                    {
                        continue;
                    }

                    l_ヒストグラム[Math.Min(C_深度ヒストグラムの上限, l_深度)]++;
                    l_総数++;
                }
            }

            if (l_総数 == 0L)
            {
                return 0D;
            }

            var l_累積 = 0L;
            for (var l_深度 = 0; l_深度 <= C_深度ヒストグラムの上限; l_深度++)
            {
                l_累積 += l_ヒストグラム[l_深度];
                if (l_累積 * 2L >= l_総数)
                {
                    return l_深度;
                }
            }

            return 0D;
        }

        /// <summary>
        /// その位置に載ったリードの本数を返す
        /// </summary>
        /// <param name="p_得票">位置と塩基ごとの得票</param>
        /// <param name="p_位置">調べる位置</param>
        /// <returns>載ったリードの本数</returns>
        private static int Get_深度(int[] p_得票, int p_位置)
        {
            var l_起点 = p_位置 * 4;
            return p_得票[l_起点] + p_得票[l_起点 + 1] + p_得票[l_起点 + 2] + p_得票[l_起点 + 3];
        }

        /// <summary>
        /// 得票の多数決で書き換える候補を決める (配列はまだ書き換えない)。今の塩基のほかで最も多い塩基の占有率が C_訂正に必要な占有率 に届かなくても C_票が割れた候補に要る占有率 以上なら、票が割れた候補にする。深度不足の位置と評価できた位置も数える
        /// </summary>
        /// <param name="p_配列群"></param>
        /// <param name="p_得票"></param>
        /// <param name="p_深度の中央値"></param>
        /// <param name="p_深度不足数"></param>
        /// <param name="p_評価位置数"></param>
        /// <returns>配列と位置の順に並んだ候補</returns>
        private static List<ポリッシュの書き換え候補> Get_書き換え候補群(List<char[]> p_配列群, int[][] p_得票, double p_深度の中央値, out long p_深度不足数, out long p_評価位置数)
        {
            var l_深度不足の閾値 = p_深度の中央値 * C_深度不足とみなす比;
            List<ポリッシュの書き換え候補> l_候補群 = [];
            p_深度不足数 = 0L;
            p_評価位置数 = 0L;
            for (var l_配列群の番号 = 0; l_配列群の番号 < p_配列群.Count; l_配列群の番号++)
            {
                var l_配列 = p_配列群[l_配列群の番号];
                var l_票 = p_得票[l_配列群の番号];
                for (var l_位置 = 0; l_位置 < l_配列.Length; l_位置++)
                {
                    if (l_配列[l_位置] == 'N')
                    {
                        continue;
                    }

                    p_評価位置数++;
                    var l_深度 = Get_深度(l_票, l_位置);
                    if (l_深度 == 0 || l_深度 < l_深度不足の閾値)
                    {
                        p_深度不足数++;
                    }

                    var l_深すぎる = p_深度の中央値 > 0D && l_深度 >= p_深度の中央値 * C_書き換えない深度の比;
                    if (l_深度 < C_訂正に必要な深度 || l_深すぎる)
                    {
                        continue;
                    }

                    var l_起点 = l_位置 * 4;
                    var l_別の塩基ID = Consts.塩基ID.A;
                    var l_別の塩基の得票 = -1;
                    for (var l_塩基ID = Consts.塩基ID.A; l_塩基ID <= Consts.塩基ID.T; l_塩基ID++)
                    {
                        if (Util.Get_塩基文字(l_塩基ID) != l_配列[l_位置] && l_票[l_起点 + l_塩基ID - 1] > l_別の塩基の得票)
                        {
                            l_別の塩基の得票 = l_票[l_起点 + l_塩基ID - 1];
                            l_別の塩基ID = l_塩基ID;
                        }
                    }

                    var l_Is票が割れた = l_別の塩基の得票 < l_深度 * C_訂正に必要な占有率;
                    if (l_Is票が割れた && (l_別の塩基の得票 < C_訂正に必要な深度 || l_別の塩基の得票 < l_深度 * C_票が割れた候補に要る占有率))
                    {
                        continue;
                    }

                    l_候補群.Add(new ポリッシュの書き換え候補(l_配列群の番号, l_位置, l_配列[l_位置], Util.Get_塩基文字(l_別の塩基ID), l_深度, l_別の塩基の得票, l_Is票が割れた));
                }
            }

            return l_候補群;
        }

        /// <summary>
        /// 候補ごとに写しを見分け、書き換える塩基のリードを別の写しのリードとみた候補を除いて書き換える。票が割れた候補は、今の塩基のリードを別の写しのリードとみたものだけを書き換える。候補ごとの見分けと書き換えをログに出す
        /// </summary>
        /// <param name="p_ID群">配列の ID (p_配列群 と同じ順)</param>
        /// <param name="p_配列群">書き換える配列</param>
        /// <param name="p_候補群">書き換えの候補</param>
        /// <param name="p_マッパー">1 回目と同じマッパー</param>
        /// <param name="p_リードのパス群">リードのファイル</param>
        /// <param name="p_最大リード長">1 回目に読んだリードの最大長</param>
        /// <param name="p_スレッド数">使うスレッドの数</param>
        /// <returns>書き換えた塩基の数</returns>
        private static long V_書き換え(IReadOnlyList<string> p_ID群, List<char[]> p_配列群, List<ポリッシュの書き換え候補> p_候補群, ReadMapper p_マッパー, string[] p_リードのパス群, int p_最大リード長, int p_スレッド数)
        {
            List<写しの見分けの集計> l_集計群 = p_候補群.Count == 0 ? [] : CopyMixChecker.Get_集計群(p_候補群, p_配列群, p_マッパー, p_リードのパス群, p_最大リード長, p_スレッド数);
            var l_結果群 = CopyMixChecker.Get_見分けの結果群(l_集計群, C_訂正に必要な深度, C_訂正に必要な占有率);
            var l_訂正数 = 0L;
            var l_止めた数 = 0;
            var l_票が割れた数 = 0;
            var l_票が割れて書き換えた数 = 0;
            for (var l_集計群の番号 = 0; l_集計群の番号 < l_集計群.Count; l_集計群の番号++)
            {
                var l_集計 = l_集計群[l_集計群の番号];
                var l_候補 = l_集計.A_候補;
                var l_ID = p_ID群[l_候補.A_配列番号];
                Logger.V_出力(メッセージID.ポリッシュの写しの見分け, l_ID, l_候補.A_位置, l_候補.A_今の塩基, l_候補.A_書き換える塩基, l_集計.A_書き換える塩基の本数, l_集計.Get_連れた違いの数(true), l_集計.A_今の塩基の本数, l_集計.Get_連れた違いの数(false), l_集計.Get_連れた違いの表記(true), l_集計.Get_連れた違いの表記(false));
                if (l_候補.A_Is票が割れた)
                {
                    l_票が割れた数++;
                    if (l_結果群[l_集計群の番号].A_Is止める)
                    {
                        continue;
                    }

                    Logger.V_出力(メッセージID.ポリッシュで票の割れた所を書き換えた, l_ID, l_候補.A_位置, l_候補.A_今の塩基, l_集計.Get_連れた違いの数(false, C_訂正に必要な深度, C_訂正に必要な占有率));
                    l_票が割れて書き換えた数++;
                }
                else if (l_結果群[l_集計群の番号].A_Is止める)
                {
                    Logger.V_出力(メッセージID.ポリッシュで別の写しとみて書き換えなかった所, l_ID, l_候補.A_位置, l_候補.A_今の塩基, l_候補.A_書き換える塩基, l_候補.A_深度);
                    l_止めた数++;
                    continue;
                }

                if (l_結果群[l_集計群の番号].A_揃わない候補の位置 >= 0)
                {
                    Logger.V_出力(メッセージID.ポリッシュで写しが揃わず止めなかった所, l_ID, l_候補.A_位置, l_結果群[l_集計群の番号].A_揃わない候補の位置);
                }

                Logger.V_出力(メッセージID.ポリッシュで書き換えた所, l_ID, l_候補.A_位置, l_候補.A_今の塩基, l_候補.A_書き換える塩基, l_候補.A_深度, l_候補.A_得票);
                p_配列群[l_候補.A_配列番号][l_候補.A_位置] = l_候補.A_書き換える塩基;
                l_訂正数++;
            }

            Logger.V_出力(メッセージID.ポリッシュで別の写しとみて止めた数, l_止めた数);
            Logger.V_出力(メッセージID.ポリッシュで票の割れた候補を書き換えた数, l_票が割れた数, l_票が割れて書き換えた数);
            return l_訂正数;
        }

        #endregion
    }
}
