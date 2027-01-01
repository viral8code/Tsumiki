using Tsumiki.Commons;
using Tsumiki.Cores.Scaffolding;
using Xunit;

namespace Tsumiki.Tests.Core.Scaffolding
{
    /// <summary>
    /// 錨の表と、錨の連なりで食い違いを集める処理を、錨を 1 つずつ見る元の探し方と比べて検証する
    /// </summary>
    public sealed class UniqueAnchorTableTests
    {
        #region 定数

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 20270101;

        /// <summary>
        /// 区間の長さの上限 (OtherKRepeatReplacer と同じ)
        /// </summary>
        private const int C_区間の長さの上限 = 2000;

        /// <summary>
        /// 長さの差の下限 (OtherKRepeatReplacer と同じ)
        /// </summary>
        private const int C_長さの差の下限 = 11;

        /// <summary>
        /// まとめる間の上限 (OtherKRepeatReplacer と同じ)
        /// </summary>
        private const int C_まとめる間の上限 = 100;

        #endregion

        #region 内部変数

        /// <summary>
        /// 乱数
        /// </summary>
        private readonly Random _乱数 = new(C_乱数の種);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// どの錨を引いても、辞書で数えた場所と同じになる (反復・逆相補の反復・N・小文字・空の配列を含む)
        /// </summary>
        [Fact]
        public void TryGetValue_辞書で数えた場所と同じ()
        {
            for (var l_回 = 0; l_回 < 20; l_回++)
            {
                var l_配列群 = this.Get_配列群();
                var l_元の表 = Get_元の表(l_配列群);
                var l_表 = OtherKRepeatReplacer.Get_一意な錨の表(l_配列群);
                foreach (var (l_正準, l_場所) in l_元の表)
                {
                    Assert.Equal(l_場所, l_表[l_正準]);
                }

                foreach (var (_, l_正準, _) in OtherKRepeatReplacer.Get_錨群(this.Get_乱数の配列(500)))
                {
                    Assert.Equal(l_元の表.ContainsKey(l_正準), l_表.TryGetValue(l_正準, out _));
                }

                for (var l_番号 = 0; l_番号 < l_配列群.Count; l_番号++)
                {
                    var l_一意 = OtherKRepeatReplacer.Get_錨群(l_配列群[l_番号].A_配列).Where(x => l_元の表[x.A_正準] >= 0L).Select(static x => x.A_位置).ToHashSet();
                    for (var l_位置 = 0; l_位置 < l_配列群[l_番号].A_配列.Length; l_位置++)
                    {
                        Assert.Equal(l_一意.Contains(l_位置), l_表.Is一意(l_番号, l_位置));
                    }
                }
            }
        }

        /// <summary>
        /// 食い違いの中身も順も、錨を 1 つずつ見る元の探し方と同じになる
        /// </summary>
        [Fact]
        public void V_集める_食い違い_元の探し方と同じ()
        {
            var l_合計 = 0;
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_配列群 = this.Get_配列群();
                var l_元の表 = Get_元の表(l_配列群);
                var l_表 = OtherKRepeatReplacer.Get_一意な錨の表(l_配列群);
                var l_ほかの配列 = this.Get_崩した配列(l_配列群);
                List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> l_結果 = [];
                OtherKRepeatReplacer.V_集める_食い違い(l_ほかの配列, l_表, l_配列群, l_結果);
                var l_期待 = Get_元の食い違い(l_ほかの配列, l_元の表, l_配列群);
                Assert.Equal(l_期待, l_結果);
                l_合計 += l_期待.Count;
            }

            Assert.True(l_合計 > 100);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <returns>A・C・G・T の配列</returns>
        private string Get_乱数の配列(int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[this._乱数.Next(4)]));
        }

        /// <summary>
        /// 反復・逆相補の反復・N の列・小文字・空の配列を混ぜた配列群を作る
        /// </summary>
        /// <returns>配列の ID と配列</returns>
        private List<(string A_ID, string A_配列)> Get_配列群()
        {
            var l_反復 = this.Get_乱数の配列(this._乱数.Next(31, 300));
            List<(string A_ID, string A_配列)> l_配列群 = [("空", string.Empty)];
            for (var l_番号 = 0; l_番号 < 4; l_番号++)
            {
                var l_中 = this._乱数.Next(4) switch
                {
                    0 => l_反復,
                    1 => Util.V_逆相補(l_反復),
                    2 => new string('N', this._乱数.Next(1, 40)),
                    _ => this.Get_乱数の配列(40).ToLowerInvariant(),
                };
                l_配列群.Add(($"s{l_番号}", this.Get_乱数の配列(this._乱数.Next(20, 900)) + l_中 + this.Get_乱数の配列(this._乱数.Next(20, 900)) + (this._乱数.Next(2) == 0 ? l_反復 : string.Empty)));
            }

            l_配列群.Add(("短い", this.Get_乱数の配列(12)));
            return l_配列群;
        }

        /// <summary>
        /// 配列群の一部を切り出し、向きを変え、塩基の挿入・欠失・置き換え・繰り返しを入れてつなぐ
        /// </summary>
        /// <param name="p_配列群">元の配列群</param>
        /// <returns>ほかの k の配列に見立てた配列</returns>
        private string Get_崩した配列(List<(string A_ID, string A_配列)> p_配列群)
        {
            var l_結果 = string.Empty;
            for (var l_片 = 0; l_片 < 5; l_片++)
            {
                var l_元 = p_配列群[this._乱数.Next(p_配列群.Count)].A_配列.ToUpperInvariant();
                if (l_元.Length < 50)
                {
                    continue;
                }

                var l_始め = this._乱数.Next(l_元.Length / 2);
                var l_切れ = l_元[l_始め..this._乱数.Next(l_始め + 1, l_元.Length)];
                for (var l_回 = this._乱数.Next(4); l_回 > 0 && l_切れ.Length > 1; l_回--)
                {
                    var l_位置 = this._乱数.Next(l_切れ.Length);
                    var l_長さ = Math.Min(this._乱数.Next(1, 120), l_切れ.Length - l_位置);
                    l_切れ = this._乱数.Next(4) switch
                    {
                        0 => l_切れ.Remove(l_位置, l_長さ),
                        1 => l_切れ.Insert(l_位置, this.Get_乱数の配列(l_長さ)),
                        2 => l_切れ.Insert(l_位置, l_切れ.Substring(l_位置, l_長さ)),
                        _ => l_切れ.Remove(l_位置, 1).Insert(l_位置, "ACGTN"[this._乱数.Next(5)].ToString()),
                    };
                }

                l_結果 += this._乱数.Next(2) == 0 ? l_切れ : Util.V_逆相補_曖昧塩基あり(l_切れ);
            }

            return this._乱数.Next(2) == 0 ? l_結果 : Util.V_逆相補_曖昧塩基あり(l_結果);
        }

        /// <summary>
        /// 錨の場所を辞書で数える (元の作り方)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>正準形から場所への表</returns>
        private static Dictionary<ulong, long> Get_元の表(List<(string A_ID, string A_配列)> p_配列群)
        {
            Dictionary<ulong, long> l_表 = [];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                foreach (var (l_位置, l_正準, l_順向き) in OtherKRepeatReplacer.Get_錨群(p_配列群[l_番号].A_配列))
                {
                    l_表[l_正準] = l_表.ContainsKey(l_正準) ? OtherKRepeatReplacer.C_一意でない : ((long)l_番号 << 32) | ((long)l_位置 << 1) | (l_順向き ? 1L : 0L);
                }
            }

            return l_表;
        }

        /// <summary>
        /// 当たる錨をすべて並べてから、隣どうしを 1 組ずつ見て食い違いを集める (元の探し方)
        /// </summary>
        /// <param name="p_ほかの配列">ほかの k の配列</param>
        /// <param name="p_錨表">錨の場所の辞書</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <returns>食い違い</returns>
        private static List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> Get_元の食い違い(string p_ほかの配列, Dictionary<ulong, long> p_錨表, List<(string A_ID, string A_配列)> p_配列群)
        {
            List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> l_食い違い群 = [];
            var l_当たり = OtherKRepeatReplacer.Get_錨群(p_ほかの配列).Where(x => p_錨表.TryGetValue(x.A_正準, out var l_場所) && l_場所 >= 0L).Select(x => (x.A_位置, x.A_正準, x.A_順向き, A_場所: p_錨表[x.A_正準])).ToList();
            var l_数 = l_当たり.CountBy(static x => x.A_正準).ToDictionary();
            var l_一意 = l_当たり.Where(x => l_数[x.A_正準] == 1).ToList();
            foreach (var l_Is同じ向き in new[] { true, false })
            {
                var l_並び全体 = l_一意.Where(x => (x.A_順向き == ((x.A_場所 & 1L) == 1L)) == l_Is同じ向き).Select(x => (A_q: l_Is同じ向き ? x.A_位置 : p_ほかの配列.Length - OtherKRepeatReplacer.C_錨長 - x.A_位置, A_配列番号: (int)(x.A_場所 >> 32), A_t: (int)((x.A_場所 >> 1) & int.MaxValue))).ToList();
                if (!l_Is同じ向き)
                {
                    l_並び全体.Reverse();
                }

                var l_向きの配列 = l_Is同じ向き ? p_ほかの配列 : Util.V_逆相補_曖昧塩基あり(p_ほかの配列);
                foreach (var l_群 in l_並び全体.GroupBy(static x => x.A_配列番号))
                {
                    V_集める_元の並び([.. l_群], l_向きの配列, p_配列群, l_食い違い群);
                }
            }

            return l_食い違い群;
        }

        /// <summary>
        /// 錨の並びの隣どうしを 1 組ずつ見て、間の長さが食い違う所を集める (元の探し方)
        /// </summary>
        /// <param name="p_並び">錨の並び</param>
        /// <param name="p_向きの配列">最終配列と同じ向きにしたほかの k の配列</param>
        /// <param name="p_配列群">最終配列の ID と配列</param>
        /// <param name="p_食い違い群">足す先</param>
        private static void V_集める_元の並び(List<(int A_q, int A_配列番号, int A_t)> p_並び, string p_向きの配列, List<(string A_ID, string A_配列)> p_配列群, List<(int A_配列番号, int A_始め, int A_終わり, string A_差し替える配列)> p_食い違い群)
        {
            var l_組の始め = -1;
            var l_組の終わり = -1;
            for (var l_番号 = 0; l_番号 + 1 < p_並び.Count; l_番号++)
            {
                var (l_前, l_後) = (p_並び[l_番号], p_並び[l_番号 + 1]);
                if (l_後.A_t <= l_前.A_t || l_後.A_q - l_前.A_q > C_区間の長さの上限 || l_後.A_t - l_前.A_t > C_区間の長さの上限)
                {
                    V_足す();
                    l_組の始め = -1;
                }
                else if (l_後.A_q - l_前.A_q != l_後.A_t - l_前.A_t)
                {
                    if (l_組の始め < 0 || l_前.A_q - p_並び[l_組の終わり + 1].A_q > C_まとめる間の上限)
                    {
                        V_足す();
                        l_組の始め = l_番号;
                    }

                    l_組の終わり = l_番号;
                }
            }

            V_足す();

            void V_足す()
            {
                if (l_組の始め < 0)
                {
                    return;
                }

                var (l_前, l_後) = (p_並び[l_組の始め], p_並び[l_組の終わり + 1]);
                var (l_q長, l_t長) = (l_後.A_q - l_前.A_q, l_後.A_t - l_前.A_t);
                if (l_q長 > C_区間の長さの上限 || l_t長 > C_区間の長さの上限 || Math.Abs(l_q長 - l_t長) < C_長さの差の下限)
                {
                    return;
                }

                var l_差し替える配列 = p_向きの配列.Substring(l_前.A_q, l_q長);
                if (p_配列群[l_前.A_配列番号].A_配列.Substring(l_前.A_t, l_t長).All(static x => "ACGT".Contains(x)) && l_差し替える配列.All(static x => "ACGT".Contains(x)))
                {
                    p_食い違い群.Add((l_前.A_配列番号, l_前.A_t, l_後.A_t, l_差し替える配列));
                }
            }
        }

        #endregion
    }
}
