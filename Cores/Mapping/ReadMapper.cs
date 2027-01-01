using System.Buffers;
using System.Numerics;
using Tsumiki.Commons;
using Tsumiki.Models.Mapping;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Mapping
{
    /// <summary>
    /// 種ヒットのチェインと帯域制限整列でリードを配置する
    /// </summary>
    internal sealed class ReadMapper
    {
        #region 定数

        /// <summary>
        /// 種の長さ
        /// </summary>
        internal const int C_種長 = 21;

        /// <summary>
        /// 参照で種を取る間隔
        /// </summary>
        internal const int C_種間隔 = 4;

        /// <summary>
        /// 1 種で保持する位置の上限
        /// </summary>
        private const int C_種ヒット上限 = 16;

        /// <summary>
        /// 整列で許容する対角線からのずれ
        /// </summary>
        internal const int C_帯域幅 = 24;

        /// <summary>
        /// 一致の得点
        /// </summary>
        internal const int C_一致得点 = 2;

        /// <summary>
        /// 不一致の罰点
        /// </summary>
        internal const int C_不一致罰点 = -3;

        /// <summary>
        /// ギャップを開く罰点
        /// </summary>
        internal const int C_ギャップ開始罰点 = -5;

        /// <summary>
        /// ギャップを延長する罰点
        /// </summary>
        internal const int C_ギャップ延長罰点 = -1;

        /// <summary>
        /// 得点を 16 bit で持てるリードの長さの上限
        /// </summary>
        private const int C_16ビットで整列するリード長 = 4_000;

        /// <summary>
        /// 配置に必要な最小スコア
        /// </summary>
        private const int C_最小スコア = 30;

        /// <summary>
        /// ペアとして組むために、それぞれが単独の最良から譲ってよい得点 (不一致 2 つ分)
        /// </summary>
        private const int C_組むために譲れる得点 = 2 * (C_一致得点 - C_不一致罰点);

        /// <summary>
        /// ほかの候補の得点が信頼度にも組にも効かないと言えるのに要る、組の数と食い違いの数の差 (得点差 20 で信頼度が上限になる)
        /// </summary>
        private const int C_省くのに要る組の差 = 4;

        /// <summary>
        /// 最良の配置の信頼度が上限になる、次善との得点差
        /// </summary>
        private const int C_信頼度が上限になる得点差 = 20;

        /// <summary>
        /// 整列せずに見分けるのを試す損失の上限
        /// </summary>
        private const int C_見分ける損失の上限 = 30;

        #endregion

        #region 内部変数

        /// <summary>
        /// 配置先の配列群
        /// </summary>
        private readonly IReadOnlyList<string> _参照配列群;

        /// <summary>
        /// 種から参照上の位置を引く索引
        /// </summary>
        private readonly 種の索引 _種索引;

        /// <summary>
        /// 参照の位置ごとの、種がほかの場所に当たらない印
        /// </summary>
        private readonly 一意な種の印 _印;

        /// <summary>
        /// スレッドごとに使い回す、候補を数える場所
        /// </summary>
        [ThreadStatic]
        private static 候補の数え? _候補の数え;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 参照配列群の種索引を構築する
        /// </summary>
        /// <param name="p_参照配列群"></param>
        public ReadMapper(IReadOnlyList<string> p_参照配列群)
        {
            this._参照配列群 = p_参照配列群;
            this._種索引 = new 種の索引(p_参照配列群, C_種長, C_種間隔, C_種ヒット上限);
            this._印 = new 一意な種の印(p_参照配列群, this._種索引, C_種長, C_種間隔, ConfigurationManager.A_実行時引数.A_スレッド数);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードを最も尤もらしい参照位置へ配置する
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns>配置結果</returns>
        public リード配置 Get_配置(string p_リード)
        {
            return Get_最良の配置(this.Get_効く配置候補群(p_リード));
        }

        /// <summary>
        /// 種の多い対角線から順に整列した、配置の候補
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns>候補 (信頼度は 0)、種が当たらなければ空</returns>
        public List<リード配置> Get_配置候補群(string p_リード)
        {
            return this.Get_配置候補群(p_リード, false);
        }

        /// <summary>
        /// 配置の候補のうち、最良の配置とその信頼度、組んだ配置とその信頼度を変えうるもの
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns>候補 (信頼度は 0)、種が当たらなければ空</returns>
        public List<リード配置> Get_効く配置候補群(string p_リード)
        {
            return this.Get_配置候補群(p_リード, true);
        }

        /// <summary>
        /// 候補から最も得点の高い配置を選び、次に良い別の場所との得点差を信頼度にする
        /// </summary>
        /// <param name="p_配置候補"></param>
        /// <returns>配置、得点が足りなければ配置なし</returns>
        public static リード配置 Get_最良の配置(List<リード配置> p_配置候補)
        {
            if (p_配置候補.Count == 0)
            {
                return リード配置.C_配置なし;
            }

            var l_最良 = p_配置候補.MaxBy(x => x.A_スコア);
            if (l_最良.A_スコア < C_最小スコア)
            {
                return リード配置.C_配置なし;
            }

            var l_次善スコア = 0;
            foreach (var l_配置 in p_配置候補)
            {
                if (Is異なる配置(l_最良, l_配置))
                {
                    l_次善スコア = Math.Max(l_次善スコア, l_配置.A_スコア);
                }
            }

            return l_最良 with
            {
                A_信頼度 = Get_信頼度(l_最良.A_スコア, l_次善スコア)
            };
        }

        /// <summary>
        /// ペアの 2 本の候補から、同じ配列に向かい合わせで p_断片長の上限 未満に収まり、どちらも単独の最良から 組むために譲れる得点 以内の組のうち、得点の合計が最も高いものを選ぶ<br/>
        /// 信頼度は、別の場所を含む次に良い組との得点差 (反復に入った片方も、相方の近くのコピーに置けば組として一意に決まる)
        /// </summary>
        /// <param name="p_候補1"></param>
        /// <param name="p_候補2"></param>
        /// <param name="p_断片長の上限"></param>
        /// <returns>組んだ 2 本の配置、組めなければ null</returns>
        public static (リード配置 A_配置1, リード配置 A_配置2)? Get_組んだ配置(List<リード配置> p_候補1, List<リード配置> p_候補2, int p_断片長の上限)
        {
            if (p_候補1.Count == 0 || p_候補2.Count == 0)
            {
                return null;
            }

            var l_下限1 = p_候補1.Max(x => x.A_スコア) - C_組むために譲れる得点;
            var l_下限2 = p_候補2.Max(x => x.A_スコア) - C_組むために譲れる得点;
            (リード配置 A_配置1, リード配置 A_配置2)? l_最良 = null;
            var l_最良スコア = int.MinValue;
            List<(リード配置 A_配置1, リード配置 A_配置2, int A_スコア)> l_組群 = [];
            foreach (var l_1 in p_候補1)
            {
                foreach (var l_2 in p_候補2)
                {
                    if (l_1.A_スコア < Math.Max(C_最小スコア, l_下限1) || l_2.A_スコア < Math.Max(C_最小スコア, l_下限2) || !Is向かい合う組(l_1, l_2, p_断片長の上限))
                    {
                        continue;
                    }

                    var l_スコア = l_1.A_スコア + l_2.A_スコア;
                    l_組群.Add((l_1, l_2, l_スコア));
                    if (l_スコア > l_最良スコア)
                    {
                        l_最良スコア = l_スコア;
                        l_最良 = (l_1, l_2);
                    }
                }
            }

            if (l_最良 is not { } l_決定)
            {
                return null;
            }

            var l_次善スコア = 0;
            foreach (var (l_1, l_2, l_スコア) in l_組群)
            {
                if (Is異なる配置(l_決定.A_配置1, l_1) || Is異なる配置(l_決定.A_配置2, l_2))
                {
                    l_次善スコア = Math.Max(l_次善スコア, l_スコア);
                }
            }

            var l_信頼度 = Get_信頼度(l_最良スコア, l_次善スコア);
            return (l_決定.A_配置1 with { A_信頼度 = l_信頼度 }, l_決定.A_配置2 with { A_信頼度 = l_信頼度 });
        }

        /// <summary>
        /// 種の対角線ごとに候補を数える
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns>候補とそれを支持する種の数</returns>
        public Dictionary<(int A_配列番号, bool A_Is逆鎖, int A_対角線), int> Get_候補数(string p_リード)
        {
            var l_数え = this.Get_数えた候補(p_リード);
            Dictionary<(int A_配列番号, bool A_Is逆鎖, int A_対角線), int> l_候補数 = new(配置候補比較器.C_既定);
            foreach (var (l_数, _, l_候補) in l_数え.Get_登録順の候補群())
            {
                l_候補数.Add(l_候補, l_数);
            }

            return l_候補数;
        }

        /// <summary>
        /// 候補の近傍で半大域整列を行う
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_照合リード">候補の向きに合わせたリード</param>
        /// <param name="p_候補"></param>
        /// <returns>整列した配置</returns>
        public リード配置 Get_整列(string p_リード, string p_照合リード, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補)
        {
            var l_照合リード = p_照合リード;
            var l_参照 = this._参照配列群[p_候補.A_配列番号];
            if (Get_完全一致の配置(p_リード, l_照合リード, l_参照, p_候補) is { } l_完全一致)
            {
                return l_完全一致;
            }

            return l_照合リード.Length <= C_16ビットで整列するリード長 ? Get_帯つきの整列<short>(p_リード, l_照合リード, l_参照, p_候補) : Get_帯つきの整列<int>(p_リード, l_照合リード, l_参照, p_候補);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種の多い対角線から順に整列した、配置の候補
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_Is効くものだけ">最良の配置、組んだ配置、それぞれの信頼度を変えない候補を省くか</param>
        /// <returns>候補 (信頼度は 0)、種が当たらなければ空</returns>
        private List<リード配置> Get_配置候補群(string p_リード, bool p_Is効くものだけ)
        {
            List<リード配置> l_配置候補 = [];
            if (p_リード.Length < C_種長)
            {
                return l_配置候補;
            }

            var l_数え = this.Get_数えた候補(p_リード);
            if (l_数え.A_Is錨だけ)
            {
                l_配置候補.Add(this.Get_錨の配置(p_リード, l_数え, int.MinValue)!.Value);
                return l_配置候補;
            }

            var l_候補順 = l_数え.Get_登録順の候補群();
            if (l_候補順.Length > 1)
            {
                Array.Sort(l_候補順, static (x, y) => x.A_数 != y.A_数 ? y.A_数.CompareTo(x.A_数) : x.A_順.CompareTo(y.A_順));
            }

            var l_採る数 = Math.Min(C_種ヒット上限, l_候補順.Length);
            var l_Has錨 = Array.FindIndex(l_候補順, 0, l_採る数, static x => x.A_順 == 0) >= 0;
            var l_Is省く = l_Has錨 && l_数え.Is錨が十分に良い(C_省くのに要る組の差);
            var l_最良の下限 = l_Has錨 && l_数え.A_見立て.A_Is参照の中 ? Get_対角線の得点(p_リード.Length, l_数え.A_見立て.A_食い違いの数) : 0;
            for (var l_順位 = 0; l_順位 < l_採る数; l_順位++)
            {
                var (_, l_順, l_候補) = l_候補順[l_順位];
                if (p_Is効くものだけ && l_順 != 0 && l_Is省く && !l_数え.Is錨に触れうる(l_候補))
                {
                    continue;
                }

                var l_省く得点 = p_Is効くものだけ ? l_最良の下限 - C_信頼度が上限になる得点差 : int.MinValue;
                if ((l_順 == 0 ? this.Get_錨の配置(p_リード, l_数え, l_省く得点) : this.Get_見分けた配置(p_リード, l_候補, l_数え, l_省く得点)) is { } l_配置)
                {
                    l_配置候補.Add(l_配置);
                    l_最良の下限 = Math.Max(l_最良の下限, l_配置.A_スコア);
                }
            }

            return l_配置候補;
        }

        /// <summary>
        /// 最初に当たった候補の配置を、対角線のままが最良と分かれば整列せずに返す
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_数え">p_リード を数えたもの</param>
        /// <param name="p_省く得点">得点がこれ以下なら返さない</param>
        /// <returns>配置、得点が足りなければ null</returns>
        private リード配置? Get_錨の配置(string p_リード, 候補の数え p_数え, int p_省く得点)
        {
            return p_数え.A_Is錨の対角線が最良
                ? Get_対角線の配置(p_数え.Get_照合リード(p_リード, p_数え.A_錨.A_Is逆鎖), p_数え.A_錨, p_数え.A_見立て.A_食い違いの数)
                : this.Get_見分けた配置(p_リード, p_数え.A_錨, p_数え, p_省く得点);
        }

        /// <summary>
        /// 候補の配置を、対角線のままが最良と分かれば整列せずに返す
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_候補"></param>
        /// <param name="p_数え">p_リード を数えたもの</param>
        /// <param name="p_省く得点">得点がこれ以下なら返さない</param>
        /// <returns>配置、得点が足りなければ null</returns>
        private リード配置? Get_見分けた配置(string p_リード, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補, 候補の数え p_数え, int p_省く得点)
        {
            var l_省く損失 = (int)Math.Min(int.MaxValue, (2L * p_リード.Length) - p_省く得点);
            if (l_省く損失 != int.MaxValue && p_数え.Get_損失の下限(p_候補, p_リード.Length) >= l_省く損失)
            {
                return null;
            }

            var l_照合リード = p_数え.Get_照合リード(p_リード, p_候補.A_Is逆鎖);
            var l_参照 = this._参照配列群[p_候補.A_配列番号];
            var l_Is参照の中 = p_候補.A_対角線 >= 0 && p_候補.A_対角線 + l_照合リード.Length <= l_参照.Length;
            var l_食い違いの数 = l_Is参照の中 ? 損失の前線.Get_食い違いの数(l_照合リード, l_参照.AsSpan(p_候補.A_対角線, l_照合リード.Length), C_見分ける損失の上限 / 損失の前線.C_不一致の損失) : -1;
            if (l_省く損失 > C_見分ける損失の上限 && (l_食い違いの数 < 0 || l_食い違いの数 * 損失の前線.C_不一致の損失 > C_見分ける損失の上限))
            {
                return this.Get_整列(p_リード, l_照合リード, p_候補);
            }

            return p_数え.A_前線.Get_見分け(l_照合リード, l_参照, p_候補.A_対角線, l_省く損失 - 1, l_食い違いの数) switch
            {
                整列の見分け.対角線のまま => Get_対角線の配置(l_照合リード, p_候補, l_食い違いの数),
                整列の見分け.届かない => null,
                _ => this.Get_整列(p_リード, l_照合リード, p_候補),
            };
        }

        /// <summary>
        /// 候補の対角線の上の、挿入も欠失も無い配置
        /// </summary>
        /// <param name="p_照合リード">候補の向きに合わせたリード</param>
        /// <param name="p_候補"></param>
        /// <param name="p_食い違いの数"></param>
        /// <returns></returns>
        private static リード配置 Get_対角線の配置(string p_照合リード, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補, int p_食い違いの数)
        {
            return new リード配置(p_候補.A_配列番号, p_候補.A_Is逆鎖, Get_対角線の得点(p_照合リード.Length, p_食い違いの数), 0, new 対角線の整列位置群(p_照合リード, p_候補.A_対角線, p_候補.A_Is逆鎖));
        }

        /// <summary>
        /// 挿入も欠失も無い整列の得点
        /// </summary>
        /// <param name="p_リード長"></param>
        /// <param name="p_食い違いの数"></param>
        /// <returns></returns>
        private static int Get_対角線の得点(int p_リード長, int p_食い違いの数)
        {
            return (p_リード長 * C_一致得点) - (p_食い違いの数 * 損失の前線.C_不一致の損失);
        }

        /// <summary>
        /// 種の対角線ごとに候補を数える
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns>スレッドごとに使い回すので、次のリードを数えるまで有効</returns>
        private 候補の数え Get_数えた候補(string p_リード)
        {
            var l_数え = _候補の数え ??= new();
            l_数え.V_空にする();
            var l_最後の種 = p_リード.Length - C_種長;
            var l_当たり = this.Get_最初に当たった位置(p_リード, 0, l_最後の種, l_数え, true);
            if (l_当たり < 0)
            {
                return l_数え;
            }

            var l_錨 = l_数え.A_錨;
            l_数え.A_見立て.V_調べる(l_錨.A_Is逆鎖 ? l_数え.Get_逆相補(p_リード) : p_リード, this._参照配列群[l_錨.A_配列番号], l_錨.A_配列番号, l_錨.A_対角線, this._印);
            l_数え.V_足す_一意な種(l_錨.A_Is逆鎖 ? l_最後の種 - l_当たり : l_当たり);
            for (var l_種 = l_当たり + 1; l_種 <= l_最後の種;)
            {
                var l_終わり = l_種;
                if (l_錨.A_Is逆鎖)
                {
                    l_種 = l_最後の種 - l_数え.A_見立て.Get_前の位置(l_最後の種 - l_種, false);
                    l_終わり = l_最後の種 - l_数え.A_見立て.Get_前の位置(l_最後の種 - l_種, true);
                }
                else
                {
                    l_種 = l_数え.A_見立て.Get_後ろの位置(l_種, false);
                    l_終わり = l_数え.A_見立て.Get_後ろの位置(l_種, true);
                }

                if (l_種 > l_最後の種)
                {
                    break;
                }

                l_終わり = Math.Min(l_終わり, l_最後の種 + 1);
                _ = this.Get_最初に当たった位置(p_リード, l_種, l_終わり - 1, l_数え, false);
                l_種 = l_終わり;
            }

            return l_数え;
        }

        /// <summary>
        /// リードの範囲の種を索引から引き、当たりを数えに足す
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_最初">最初の種の位置</param>
        /// <param name="p_最後">最後の種の位置</param>
        /// <param name="p_数え">足す先</param>
        /// <param name="p_Is当たれば止める">1 つの種が当たったら、そこで止めるか</param>
        /// <returns>最初に当たった種の位置、無ければ -1</returns>
        private int Get_最初に当たった位置(string p_リード, int p_最初, int p_最後, 候補の数え p_数え, bool p_Is当たれば止める)
        {
            var l_窓 = 0UL;
            var l_有効数 = 0;
            var l_最初の当たり = -1;
            for (var l_末尾 = p_最初; l_末尾 < p_最後 + C_種長; l_末尾++)
            {
                var l_値 = 塩基の詰め替え.Get_値(p_リード[l_末尾]);
                if (l_値 == 塩基の詰め替え.C_無効な値)
                {
                    p_数え.V_覚える_数えない種();
                    l_有効数 = 0;
                    continue;
                }

                l_有効数++;
                l_窓 = ((l_窓 << 2) | l_値) & 種の索引.Get_マスク(C_種長);
                if (l_有効数 < C_種長 || this._種索引.Get_ヒット群(l_窓) is not { IsEmpty: false } l_ヒット群)
                {
                    continue;
                }

                if (l_ヒット群.Length == C_種ヒット上限)
                {
                    p_数え.V_覚える_数えない種();
                }

                var l_リードの位置 = l_末尾 - C_種長 + 1;
                foreach (var l_詰めた当たり in l_ヒット群)
                {
                    var l_ヒット = 種の索引.Get_ヒット(l_詰めた当たり);
                    p_数え.V_足す((l_ヒット.A_配列番号, l_ヒット.A_Is逆鎖, l_ヒット.A_参照位置 - (l_ヒット.A_Is逆鎖 ? p_リード.Length - l_リードの位置 - C_種長 : l_リードの位置)));
                }

                l_最初の当たり = l_最初の当たり < 0 ? l_リードの位置 : l_最初の当たり;
                if (p_Is当たれば止める)
                {
                    return l_最初の当たり;
                }
            }

            return l_最初の当たり;
        }

        /// <summary>
        /// 候補の対角線の前後の帯で半大域整列を行う
        /// </summary>
        /// <typeparam name="T">得点の型</typeparam>
        /// <param name="p_リード"></param>
        /// <param name="p_照合リード">候補の向きに合わせたリード</param>
        /// <param name="p_参照">参照配列</param>
        /// <param name="p_候補"></param>
        /// <returns>整列した配置</returns>
        private static リード配置 Get_帯つきの整列<T>(string p_リード, string p_照合リード, string p_参照, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補)
            where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        {
            var l_開始 = Math.Max(0, p_候補.A_対角線 - C_帯域幅);
            var l_終了 = Math.Min(p_参照.Length, p_候補.A_対角線 + p_照合リード.Length + C_帯域幅);
            if (l_終了 - l_開始 < C_種長)
            {
                return リード配置.C_配置なし;
            }

            var l_幅 = l_終了 - l_開始;
            var l_列数 = l_幅 + 1;
            var l_行数 = p_照合リード.Length;
            var l_得点領域 = ArrayPool<T>.Shared.Rent(l_列数 * 5);
            var l_経路領域 = ArrayPool<byte>.Shared.Rent(checked((l_行数 + 1) * l_列数));
            try
            {
                var l_前の得点 = l_得点領域.AsSpan(0, l_列数);
                var l_前の挿入得点 = l_得点領域.AsSpan(l_列数, l_列数);
                var l_今の得点 = l_得点領域.AsSpan(l_列数 * 2, l_列数);
                var l_今の挿入得点 = l_得点領域.AsSpan(l_列数 * 3, l_列数);
                var l_参照帯 = l_得点領域.AsSpan(l_列数 * 4, l_幅);
                for (var l_列 = 0; l_列 < l_幅; l_列++)
                {
                    l_参照帯[l_列] = T.CreateTruncating(p_参照[l_開始 + l_列]);
                }

                var l_経路 = l_経路領域.AsSpan(0, (l_行数 + 1) * l_列数);
                var l_最小値 = 整列の行<T>.C_最小値;
                l_前の得点.Clear();
                l_前の挿入得点.Fill(l_最小値);
                l_経路[..l_列数].Clear();
                for (var l_行 = 1; l_行 <= l_行数; l_行++)
                {
                    var l_中心 = l_行 + C_帯域幅;
                    var l_Is最後の行 = l_行 == l_行数;
                    var l_初期化左 = l_Is最後の行 ? 0 : Math.Max(0, l_中心 - (C_帯域幅 * 2) - 1);
                    var l_初期化右 = l_Is最後の行 ? l_幅 : Math.Min(l_幅, l_中心 + (C_帯域幅 * 2) + 1);
                    var l_経路行 = l_経路.Slice(l_行 * l_列数, l_列数);
                    l_経路行.Slice(Math.Min(l_初期化左, l_幅), Math.Max(0, l_初期化右 - l_初期化左 + 1)).Clear();
                    l_経路行[0] = 整列の行<T>.C_経路_挿入;
                    var l_左 = Math.Max(1, l_中心 - (C_帯域幅 * 2));
                    var l_右 = Math.Min(l_幅, l_中心 + (C_帯域幅 * 2));
                    if (l_Is最後の行)
                    {
                        l_今の得点.Fill(l_最小値);
                        l_今の挿入得点.Fill(l_最小値);
                    }
                    else
                    {
                        V_埋める_帯の外(l_今の得点, l_左, l_右, l_幅, l_最小値);
                        V_埋める_帯の外(l_今の挿入得点, l_左, l_右, l_幅, l_最小値);
                    }

                    l_今の得点[0] = T.CreateTruncating(C_ギャップ開始罰点 + ((l_行 - 1) * C_ギャップ延長罰点));
                    l_今の挿入得点[0] = l_今の得点[0];
                    if (l_左 <= l_右)
                    {
                        整列の行<T>.V_埋める(T.CreateTruncating(p_照合リード[l_行 - 1]), l_参照帯[(l_左 - 1)..l_右], l_前の得点[(l_左 - 1)..(l_右 + 1)], l_前の挿入得点[l_左..(l_右 + 1)], l_今の得点[(l_左 - 1)..(l_右 + 1)], l_今の挿入得点[l_左..(l_右 + 1)], l_経路行[l_左..(l_右 + 1)]);
                    }

                    var l_入れ替え = l_前の得点;
                    l_前の得点 = l_今の得点;
                    l_今の得点 = l_入れ替え;
                    l_入れ替え = l_前の挿入得点;
                    l_前の挿入得点 = l_今の挿入得点;
                    l_今の挿入得点 = l_入れ替え;
                }

                var l_末尾 = 0;
                for (var l_列 = 1; l_列 <= l_幅; l_列++)
                {
                    if (l_前の得点[l_列] > l_前の得点[l_末尾])
                    {
                        l_末尾 = l_列;
                    }
                }

                return new リード配置(p_候補.A_配列番号, p_候補.A_Is逆鎖, int.CreateTruncating(l_前の得点[l_末尾]), 0, Get_辿った位置群(l_経路, l_列数, l_行数, l_末尾, l_開始, p_候補.A_Is逆鎖));
            }
            finally
            {
                ArrayPool<T>.Shared.Return(l_得点領域);
                ArrayPool<byte>.Shared.Return(l_経路領域);
            }
        }

        /// <summary>
        /// 整列の経路を最後の行から戻り、リードと参照が対になる位置を前から順に返す
        /// </summary>
        /// <param name="p_経路">行ごとに並べた、マスへ来た向き</param>
        /// <param name="p_列数">1 行のマスの数</param>
        /// <param name="p_リード長">リードの長さ (最後の行の番号)</param>
        /// <param name="p_末尾">最後の行で得点の最も高い列</param>
        /// <param name="p_開始">列 0 に当たる参照の位置</param>
        /// <param name="p_Is逆鎖">リードを逆相補にして整列したか</param>
        /// <returns></returns>
        private static 整列位置[] Get_辿った位置群(ReadOnlySpan<byte> p_経路, int p_列数, int p_リード長, int p_末尾, int p_開始, bool p_Is逆鎖)
        {
            var l_位置群 = new 整列位置[p_リード長];
            var l_書く番号 = p_リード長;
            var l_行 = p_リード長;
            var l_列 = p_末尾;
            while (l_行 > 0)
            {
                var l_経路種別 = p_経路[(l_行 * p_列数) + l_列];
                if (l_経路種別 == 整列の行<int>.C_経路_対)
                {
                    l_位置群[--l_書く番号] = new 整列位置(p_Is逆鎖 ? p_リード長 - l_行 : l_行 - 1, p_開始 + l_列 - 1);
                    l_行--;
                    l_列--;
                }
                else if (l_経路種別 == 整列の行<int>.C_経路_挿入)
                {
                    l_行--;
                }
                else
                {
                    l_列--;
                }
            }

            return l_書く番号 == 0 ? l_位置群 : l_位置群[l_書く番号..];
        }

        /// <summary>
        /// 2 本の配置が同じ配列で向かい合い、右を向く側の始まりから左を向く側の終わりまでが p_断片長の上限 未満か
        /// </summary>
        /// <param name="p_配置1"></param>
        /// <param name="p_配置2"></param>
        /// <param name="p_断片長の上限"></param>
        /// <returns></returns>
        private static bool Is向かい合う組(リード配置 p_配置1, リード配置 p_配置2, int p_断片長の上限)
        {
            if (p_配置1.A_配列番号 != p_配置2.A_配列番号 || p_配置1.A_Is逆鎖 == p_配置2.A_Is逆鎖 || p_配置1.A_整列位置群.Count == 0 || p_配置2.A_整列位置群.Count == 0)
            {
                return false;
            }

            var (l_右向き, l_左向き) = p_配置1.A_Is逆鎖 ? (p_配置2, p_配置1) : (p_配置1, p_配置2);
            var l_始まり = l_右向き.A_整列位置群[0].A_参照位置;
            var l_終わり = l_左向き.A_整列位置群[^1].A_参照位置 + 1;
            return l_始まり <= l_終わり && l_終わり - l_始まり < p_断片長の上限;
        }

        /// <summary>
        /// 最良と次善の得点差から信頼度 (0〜60) を出す
        /// </summary>
        /// <param name="p_最良スコア"></param>
        /// <param name="p_次善スコア"></param>
        /// <returns></returns>
        private static int Get_信頼度(int p_最良スコア, int p_次善スコア)
        {
            return Math.Clamp((p_最良スコア - Math.Max(0, p_次善スコア)) * 3, 0, 60);
        }

        /// <summary>
        /// 2 つの配置が別の場所にあるかを返す
        /// </summary>
        /// <param name="p_基準"></param>
        /// <param name="p_比較対象"></param>
        /// <returns>別の配置なら true</returns>
        private static bool Is異なる配置(リード配置 p_基準, リード配置 p_比較対象)
        {
            if (p_基準.A_配列番号 != p_比較対象.A_配列番号 || p_基準.A_Is逆鎖 != p_比較対象.A_Is逆鎖)
            {
                return true;
            }

            if (p_基準.A_整列位置群.Count == 0 || p_比較対象.A_整列位置群.Count == 0)
            {
                return true;
            }

            var l_基準の開始 = p_基準.A_整列位置群[0].A_参照位置;
            var l_基準の終了 = p_基準.A_整列位置群[^1].A_参照位置;
            var l_比較対象の開始 = p_比較対象.A_整列位置群[0].A_参照位置;
            var l_比較対象の終了 = p_比較対象.A_整列位置群[^1].A_参照位置;
            var l_重なり = Math.Min(l_基準の終了, l_比較対象の終了) - Math.Max(l_基準の開始, l_比較対象の開始) + 1;
            return l_重なり * 2 < Math.Min(p_基準.A_整列位置群.Count, p_比較対象.A_整列位置群.Count);
        }

        /// <summary>
        /// 候補の対角線でリードが参照と完全に一致し、帯の左側に同じ得点の一致が無ければ、帯つきの整列と同じ結果を直接返す
        /// </summary>
        /// <param name="p_リード">元のリード</param>
        /// <param name="p_照合リード">候補の向きに直したリード</param>
        /// <param name="p_参照">参照配列</param>
        /// <param name="p_候補">候補</param>
        /// <returns>整列と同じ配置、当てはまらなければ null (帯つきの整列で求める)</returns>
        private static リード配置? Get_完全一致の配置(string p_リード, string p_照合リード, string p_参照, (int A_配列番号, bool A_Is逆鎖, int A_対角線) p_候補)
        {
            var l_長さ = p_照合リード.Length;
            if (p_候補.A_対角線 < C_帯域幅 || p_候補.A_対角線 + l_長さ + C_帯域幅 > p_参照.Length || !p_照合リード.AsSpan().SequenceEqual(p_参照.AsSpan(p_候補.A_対角線, l_長さ)))
            {
                return null;
            }

            for (var l_ずれ = 1; l_ずれ <= C_帯域幅; l_ずれ++)
            {
                if (p_照合リード.AsSpan().SequenceEqual(p_参照.AsSpan(p_候補.A_対角線 - l_ずれ, l_長さ)))
                {
                    return null;
                }
            }

            var l_位置群 = new 整列位置[l_長さ];
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                l_位置群[l_位置] = new 整列位置(p_候補.A_Is逆鎖 ? l_長さ - 1 - l_位置 : l_位置, p_候補.A_対角線 + l_位置);
            }

            return new リード配置(p_候補.A_配列番号, p_候補.A_Is逆鎖, l_長さ * C_一致得点, 0, l_位置群);
        }

        /// <summary>
        /// 帯 [p_左, p_右] のすぐ外側の 2 マスを p_値 で埋める (帯の内側はその行の計算で上書きされる)
        /// </summary>
        /// <typeparam name="T">得点の型</typeparam>
        /// <param name="p_行">1 行分の得点</param>
        /// <param name="p_左">帯の左端</param>
        /// <param name="p_右">帯の右端</param>
        /// <param name="p_幅">列の最大番号</param>
        /// <param name="p_値">埋める値</param>
        private static void V_埋める_帯の外<T>(Span<T> p_行, int p_左, int p_右, int p_幅, T p_値)
        {
            if (p_左 > p_右)
            {
                p_行.Slice(Math.Min(p_左 - 1, p_幅), Math.Max(0, p_幅 - p_左 + 2)).Fill(p_値);
                return;
            }

            p_行[p_左 - 1] = p_値;
            if (p_右 < p_幅)
            {
                p_行[p_右 + 1] = p_値;
            }
        }

        #endregion
    }
}
