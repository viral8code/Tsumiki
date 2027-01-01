using System.Text;
using Tsumiki.Commons;
using Tsumiki.Cores.Mapping;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Mapping;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core.Mapping
{
    /// <summary>
    /// 種引きと整列を省く道 (一意な種の印、対角線のままの見分け、効かない候補の省き) が、全部の種を引いて全部の候補を整列した結果と同じになることの検証
    /// </summary>
    public class ReadMapperShortcutTests
    {
        #region 定数

        /// <summary>
        /// 1 つの参照群に当てるペアの数
        /// </summary>
        private const int C_ペア数 = 300;

        /// <summary>
        /// ペアの断片の長さの上限
        /// </summary>
        private const int C_断片長の上限 = 5_000;

        /// <summary>
        /// ReadMapper の候補と種の当たりの上限
        /// </summary>
        private const int C_上限 = 16;

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = "ACGT";

        #endregion

        #region コンストラクタ

        /// <summary>
        /// テストに必要な共有状態を初期化する
        /// </summary>
        public ReadMapperShortcutTests()
        {
            ConfigurationManager.A_実行時引数 = new Parameters();
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 反復・縦列反復・N・端を含む参照に、誤り・挿入・欠失・キメラのリードを当てて、候補の数え、最良の配置、組んだ配置が、省かない計算と同じになる
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        [Theory]
        [InlineData(1)]
        [InlineData(2)]
        [InlineData(3)]
        [InlineData(4)]
        [InlineData(5)]
        [InlineData(6)]
        [InlineData(7)]
        [InlineData(8)]
        public void Get_配置_省かない計算と同じになる(int p_種)
        {
            var l_乱数 = new Random(p_種);
            for (var l_参照の回 = 0; l_参照の回 < 4; l_参照の回++)
            {
                var l_参照群 = Get_参照群(l_乱数);
                var l_マッパー = new ReadMapper(l_参照群);
                for (var l_ペアの番号 = 0; l_ペアの番号 < C_ペア数; l_ペアの番号++)
                {
                    var l_順リード = Get_リード(l_乱数, l_参照群);
                    var l_逆リード = Get_リード(l_乱数, l_参照群);
                    var l_全候補1 = Get_省かない候補群(l_マッパー, l_参照群, l_順リード);
                    var l_全候補2 = Get_省かない候補群(l_マッパー, l_参照群, l_逆リード);
                    V_確かめる_同じ配置(ReadMapper.Get_最良の配置(l_全候補1), l_マッパー.Get_配置(l_順リード));
                    V_確かめる_同じ配置(ReadMapper.Get_最良の配置(l_全候補2), l_マッパー.Get_配置(l_逆リード));
                    var l_期待 = ReadMapper.Get_組んだ配置(l_全候補1, l_全候補2, C_断片長の上限);
                    var l_実際 = ReadMapper.Get_組んだ配置(l_マッパー.Get_効く配置候補群(l_順リード), l_マッパー.Get_効く配置候補群(l_逆リード), C_断片長の上限);
                    Assert.Equal(l_期待 is null, l_実際 is null);
                    if (l_期待 is { } l_期待の組 && l_実際 is { } l_実際の組)
                    {
                        V_確かめる_同じ配置(l_期待の組.A_配置1, l_実際の組.A_配置1);
                        V_確かめる_同じ配置(l_期待の組.A_配置2, l_実際の組.A_配置2);
                    }
                }
            }
        }

        /// <summary>
        /// 一意な種の印は、索引の当たりが自分だけの位置にだけ付く (配列の外は 0)
        /// </summary>
        [Fact]
        public void Get_続く印_索引の当たりが自分だけの位置に付く()
        {
            var l_参照群 = Get_参照群(new Random(11));
            var l_索引 = new 種の索引(l_参照群, ReadMapper.C_種長, ReadMapper.C_種間隔, C_上限);
            var l_印 = new 一意な種の印(l_参照群, l_索引, ReadMapper.C_種長, ReadMapper.C_種間隔, 2);
            for (var l_配列番号 = 0; l_配列番号 < l_参照群.Count; l_配列番号++)
            {
                var l_参照 = l_参照群[l_配列番号];
                for (var l_位置 = -70; l_位置 < l_参照.Length + 70; l_位置++)
                {
                    var l_Is中 = l_位置 >= 0 && l_位置 + ReadMapper.C_種長 <= l_参照.Length;
                    var l_窓 = l_Is中 ? Get_詰めた種(l_参照.AsSpan(l_位置, ReadMapper.C_種長)) : null;
                    var l_期待 = l_窓 is { } l_種 && l_索引.Get_ヒット群(l_種).Length == (l_位置 % ReadMapper.C_種間隔 == 0 ? 1 : 0);
                    Assert.Equal(l_期待, (l_印.Get_続く印(l_配列番号, l_位置) & 1UL) != 0UL);
                    Assert.Equal(l_印.Get_続く印(l_配列番号, l_位置 + 37) & 1UL, (l_印.Get_続く印(l_配列番号, l_位置) >> 37) & 1UL);
                }
            }
        }

        /// <summary>
        /// 速く作る逆相補は、今までの逆相補と同じ
        /// </summary>
        [Fact]
        public void Get_逆相補_曖昧塩基を含んでも今までと同じ()
        {
            var l_乱数 = new Random(3);
            for (var l_長さ = 0; l_長さ < 70; l_長さ++)
            {
                var l_配列 = new string([.. Enumerable.Range(0, l_長さ).Select(_ => l_乱数.Next(20) == 0 ? "NRYKMBVDHSW"[l_乱数.Next(11)] : C_塩基[l_乱数.Next(4)])]);
                Assert.Equal(Util.V_逆相補_曖昧塩基あり(l_配列), 塩基の詰め替え.Get_逆相補(l_配列));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 2 つの配置が、整列した位置も含めて同じか
        /// </summary>
        /// <param name="p_期待"></param>
        /// <param name="p_実際"></param>
        private static void V_確かめる_同じ配置(リード配置 p_期待, リード配置 p_実際)
        {
            Assert.Equal(p_期待.A_配列番号, p_実際.A_配列番号);
            Assert.Equal(p_期待.A_Is逆鎖, p_実際.A_Is逆鎖);
            Assert.Equal(p_期待.A_スコア, p_実際.A_スコア);
            Assert.Equal(p_期待.A_信頼度, p_実際.A_信頼度);
            Assert.True(p_期待.A_整列位置群.SequenceEqual(p_実際.A_整列位置群));
        }

        /// <summary>
        /// 参照を総当たりで見て種の当たりを数え、上位の候補を全部整列する
        /// </summary>
        /// <param name="p_マッパー"></param>
        /// <param name="p_参照群"></param>
        /// <param name="p_リード"></param>
        /// <returns></returns>
        private static List<リード配置> Get_省かない候補群(ReadMapper p_マッパー, List<string> p_参照群, string p_リード)
        {
            if (p_リード.Length < ReadMapper.C_種長)
            {
                return [];
            }

            var l_表 = Get_種の表(p_参照群);
            List<(int, bool, int)> l_順 = [];
            Dictionary<(int, bool, int), int> l_数 = [];
            for (var l_位置 = 0; l_位置 + ReadMapper.C_種長 <= p_リード.Length; l_位置++)
            {
                foreach (var (l_配列番号, l_参照位置, l_Is逆鎖) in l_表.GetValueOrDefault(p_リード.Substring(l_位置, ReadMapper.C_種長), []).Take(C_上限))
                {
                    var l_候補 = (l_配列番号, l_Is逆鎖, l_参照位置 - (l_Is逆鎖 ? p_リード.Length - l_位置 - ReadMapper.C_種長 : l_位置));
                    if (!l_数.TryAdd(l_候補, 1))
                    {
                        l_数[l_候補]++;
                        continue;
                    }

                    l_順.Add(l_候補);
                }
            }

            Assert.Equal(l_数.OrderBy(static x => x.Key), p_マッパー.Get_候補数(p_リード).Select(static x => KeyValuePair.Create((x.Key.A_配列番号, x.Key.A_Is逆鎖, x.Key.A_対角線), x.Value)).OrderBy(static x => x.Key));
            return [.. l_順.OrderByDescending(x => l_数[x]).Take(C_上限).Select(x => p_マッパー.Get_整列(p_リード, x.Item2 ? Util.V_逆相補_曖昧塩基あり(p_リード) : p_リード, x))];
        }

        /// <summary>
        /// 直前に作った種の表 (同じ参照群なら使い回す)
        /// </summary>
        private static (List<string> A_参照群, Dictionary<string, List<(int A_配列番号, int A_参照位置, bool A_Is逆鎖)>> A_表)? _種の表;

        /// <summary>
        /// 参照の種を、登録する順に並べた表
        /// </summary>
        /// <param name="p_参照群"></param>
        /// <returns></returns>
        private static Dictionary<string, List<(int A_配列番号, int A_参照位置, bool A_Is逆鎖)>> Get_種の表(List<string> p_参照群)
        {
            if (_種の表 is { } l_前 && ReferenceEquals(l_前.A_参照群, p_参照群))
            {
                return l_前.A_表;
            }

            Dictionary<string, List<(int A_配列番号, int A_参照位置, bool A_Is逆鎖)>> l_表 = [];
            for (var l_配列番号 = 0; l_配列番号 < p_参照群.Count; l_配列番号++)
            {
                for (var l_位置 = 0; l_位置 + ReadMapper.C_種長 <= p_参照群[l_配列番号].Length; l_位置 += ReadMapper.C_種間隔)
                {
                    var l_種 = p_参照群[l_配列番号].Substring(l_位置, ReadMapper.C_種長);
                    if (l_種.Any(static x => !C_塩基.Contains(x)))
                    {
                        continue;
                    }

                    V_足す(l_表, l_種, (l_配列番号, l_位置, false));
                    V_足す(l_表, Util.V_逆相補_曖昧塩基あり(l_種), (l_配列番号, l_位置, true));
                }
            }

            _種の表 = (p_参照群, l_表);
            return l_表;
        }

        /// <summary>
        /// 種の当たりを表に足す
        /// </summary>
        /// <param name="p_表"></param>
        /// <param name="p_種"></param>
        /// <param name="p_当たり"></param>
        private static void V_足す(Dictionary<string, List<(int A_配列番号, int A_参照位置, bool A_Is逆鎖)>> p_表, string p_種, (int A_配列番号, int A_参照位置, bool A_Is逆鎖) p_当たり)
        {
            if (!p_表.TryGetValue(p_種, out var l_一覧))
            {
                p_表[p_種] = l_一覧 = [];
            }

            l_一覧.Add(p_当たり);
        }

        /// <summary>
        /// 種を 2 bit ずつ詰める
        /// </summary>
        /// <param name="p_種"></param>
        /// <returns>A・C・G・T でない文字があれば null</returns>
        private static ulong? Get_詰めた種(ReadOnlySpan<char> p_種)
        {
            var l_値 = 0UL;
            foreach (var l_塩基 in p_種)
            {
                if (!C_塩基.Contains(l_塩基))
                {
                    return null;
                }

                l_値 = (l_値 << 2) | (uint)C_塩基.IndexOf(l_塩基);
            }

            return l_値;
        }

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <param name="p_長さ"></param>
        /// <param name="p_種類">使う塩基の種類の数</param>
        /// <returns></returns>
        private static string Get_乱数列(Random p_乱数, int p_長さ, int p_種類 = 4)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => C_塩基[p_乱数.Next(p_種類)])]);
        }

        /// <summary>
        /// 写し (両向き)、N、短い単位の縦列反復、偏った塩基、固有の配列を混ぜた参照群
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <returns></returns>
        private static List<string> Get_参照群(Random p_乱数)
        {
            string[] l_写し群 = [.. Enumerable.Range(0, 3).Select(_ => Get_乱数列(p_乱数, p_乱数.Next(20, 400)))];
            List<string> l_参照群 = [];
            var l_本数 = p_乱数.Next(1, 5);
            for (var l_番号 = 0; l_番号 < l_本数; l_番号++)
            {
                var l_参照 = new StringBuilder();
                var l_部品数 = p_乱数.Next(1, 12);
                for (var l_部品 = 0; l_部品 < l_部品数; l_部品++)
                {
                    _ = l_参照.Append(p_乱数.Next(8) switch
                    {
                        0 => l_写し群[p_乱数.Next(3)],
                        1 => Util.V_逆相補_曖昧塩基あり(l_写し群[p_乱数.Next(3)]),
                        2 => new string('N', p_乱数.Next(1, 30)),
                        3 => string.Concat(Enumerable.Repeat(Get_乱数列(p_乱数, p_乱数.Next(1, 12)), p_乱数.Next(1, 12))),
                        4 => Get_乱数列(p_乱数, p_乱数.Next(1, 40), 2),
                        _ => Get_乱数列(p_乱数, p_乱数.Next(100, 600)),
                    });
                }

                l_参照群.Add(l_参照.ToString());
            }

            return l_参照群;
        }

        /// <summary>
        /// 参照から取り、誤り・かたまった誤り・挿入・欠失・別の場所の断片を混ぜたリード (半分は逆相補)
        /// </summary>
        /// <param name="p_乱数"></param>
        /// <param name="p_参照群"></param>
        /// <returns></returns>
        private static string Get_リード(Random p_乱数, List<string> p_参照群)
        {
            var l_参照 = p_参照群[p_乱数.Next(p_参照群.Count)];
            var l_長さ = p_乱数.Next(3) == 0 ? p_乱数.Next(15, 60) : p_乱数.Next(60, 320);
            var l_開始 = p_乱数.Next(-10, Math.Max(1, l_参照.Length));
            List<char> l_塩基列 = [.. Enumerable.Range(l_開始, l_長さ).Select(x => x >= 0 && x < l_参照.Length ? l_参照[x] : C_塩基[p_乱数.Next(4)])];
            var l_誤り率 = p_乱数.Next(4) switch { 0 => 0D, 1 => 0.01D, 2 => 0.04D, _ => 0.1D };
            for (var l_位置 = 0; l_位置 < l_塩基列.Count; l_位置++)
            {
                l_塩基列[l_位置] = p_乱数.NextDouble() < l_誤り率 ? "ACGTN"[p_乱数.Next(5)] : l_塩基列[l_位置];
            }

            for (var l_残り = p_乱数.Next(3) == 0 ? p_乱数.Next(1, 6) : 0; l_残り > 0; l_残り--)
            {
                l_塩基列[p_乱数.Next(l_塩基列.Count)] = C_塩基[p_乱数.Next(4)];
            }

            if (p_乱数.Next(4) == 0 && l_塩基列.Count > 30)
            {
                var l_位置 = p_乱数.Next(l_塩基列.Count - 10);
                if (p_乱数.Next(2) == 0)
                {
                    l_塩基列.RemoveRange(l_位置, p_乱数.Next(1, 9));
                }
                else
                {
                    l_塩基列.InsertRange(l_位置, Get_乱数列(p_乱数, p_乱数.Next(1, 9)));
                }
            }

            if (p_乱数.Next(5) == 0)
            {
                var l_別の参照 = p_参照群[p_乱数.Next(p_参照群.Count)];
                var l_位置 = p_乱数.Next(l_別の参照.Length);
                l_塩基列.AddRange(l_別の参照.AsSpan(l_位置, Math.Min(l_別の参照.Length - l_位置, p_乱数.Next(1, 100))));
            }

            var l_リード = new string([.. l_塩基列]);
            return p_乱数.Next(2) == 0 ? Util.V_逆相補_曖昧塩基あり(l_リード) : l_リード;
        }

        #endregion
    }
}
