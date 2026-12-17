using Tsumiki.Commons;
using Tsumiki.Core;
using Tsumiki.Cores.Preprocessing;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Core
{
    /// <summary>
    /// 短い並びの表の中身と、表を使っても誤り訂正が変わらないことの確認
    /// </summary>
    public class 部分kmerの表Tests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 一時ディレクトリの名前の頭
        /// </summary>
        private const string C_一時ディレクトリの頭 = "tsumiki_ec_subtable_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        #endregion

        #region 内部変数

        /// <summary>
        /// 一時ディレクトリ
        /// </summary>
        private readonly string _一時ディレクトリ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の状態を初期化する
        /// </summary>
        public 部分kmerの表Tests()
        {
            this._一時ディレクトリ = Path.Combine(Path.GetTempPath(), C_一時ディレクトリの頭 + Guid.NewGuid().ToString(C_GUID書式));
            _ = Directory.CreateDirectory(this._一時ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 一時ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._一時ディレクトリ))
            {
                Directory.Delete(this._一時ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 登録した k-mer の順鎖と逆相補の短い並びがすべて表にあり、それ以外は無いことを確かめる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(15)]
        [InlineData(31)]
        [InlineData(33)]
        [InlineData(63)]
        [InlineData(64)]
        public void Has並び_登録したkmerの両方の向きの並びだけがある(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_配列 = string.Concat(Enumerable.Range(0, p_k長).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            var l_表 = new 部分kmerの表();
            l_表.V_登録(Get_パック値(l_配列), p_k長);
            HashSet<uint> l_期待 = [];
            foreach (var l_向き in new[] { l_配列, Get_逆相補(l_配列) })
            {
                for (var l_向きの位置 = 0; l_向きの位置 + 部分kmerの表.C_部分長 <= l_向き.Length; l_向きの位置++)
                {
                    var l_並び = (uint)Get_パック値(l_向き.Substring(l_向きの位置, 部分kmerの表.C_部分長));
                    _ = l_期待.Add(l_並び);
                    Assert.True(l_表.Has並び(l_並び));
                }
            }

            for (var l_回 = 0; l_回 < 2_000; l_回++)
            {
                var l_並び = (uint)l_乱数.Next() & 部分kmerの表.C_マスク;
                Assert.Equal(l_期待.Contains(l_並び), l_表.Has並び(l_並び));
            }
        }

        /// <summary>
        /// 索引のパック値の列挙が、信頼できる k-mer の列挙と同じ k-mer を返すことを確かめる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(63)]
        public void Get_信頼パック値一覧_信頼できるkmerと同じものを返す(int p_k長)
        {
            var l_乱数 = new Random(7 + p_k長);
            var l_真の配列 = string.Concat(Enumerable.Range(0, 1_500).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
            using var l_インデックス = this.Get_インデックス(l_真の配列, p_k長);
            var l_期待 = l_インデックス.Get_信頼kmer一覧().Select(x => Get_パック値(x)).Order().ToList();
            var l_実際 = l_インデックス.Get_信頼パック値一覧().Order().ToList();
            Assert.Equal(1_500 - p_k長 + 1, l_実際.Count);
            Assert.Equal(l_期待, l_実際);
        }

        /// <summary>
        /// 散らばった誤り・密集した誤り・N を持つリードで、表を使っても使わなくても訂正が同じことを確かめる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(31)]
        [InlineData(33)]
        [InlineData(63)]
        public void Get_訂正結果_表を使っても訂正は同じ(int p_k長)
        {
            var l_乱数 = new Random(300 + p_k長);
            var l_固有 = Get_ランダムな配列(l_乱数, 3_000);
            var l_写し = l_固有.Substring(1_000, 400).ToCharArray();
            for (var l_内側のインデックス = 0; l_内側のインデックス < 12; l_内側のインデックス++)
            {
                l_写し[l_乱数.Next(l_写し.Length)] = Consts.塩基文字[l_乱数.Next(4)];
            }

            var l_真の配列 = l_固有 + new string(l_写し) + Get_ランダムな配列(l_乱数, 600);
            using var l_インデックス = this.Get_インデックス(l_真の配列, p_k長);
            var l_表 = 部分kmerの表.Get_作成(l_インデックス.Get_信頼パック値一覧(), p_k長, 1);
            var l_変わった数 = V_比べる_表の有無(l_乱数, l_真の配列, l_インデックス, l_表, p_k長);
            Assert.True(l_変わった数 > 100);
        }

        /// <summary>
        /// 表に余分な並びが多く入っていても (信頼できる k-mer に無い並びがあると答えにくくなっても)、訂正が同じことを確かめる
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(31)]
        [InlineData(63)]
        public void Get_訂正結果_表に余分な並びがあっても訂正は同じ(int p_k長)
        {
            var l_乱数 = new Random(500 + p_k長);
            var l_真の配列 = Get_ランダムな配列(l_乱数, 4_000);
            using var l_インデックス = this.Get_インデックス(l_真の配列, p_k長);
            var l_表 = 部分kmerの表.Get_作成(l_インデックス.Get_信頼パック値一覧(), p_k長, 1);
            for (var l_回 = 0; l_回 < 300_000; l_回++)
            {
                l_表.V_登録(Get_パック値(Get_ランダムな配列(l_乱数, p_k長)), p_k長);
            }

            var l_変わった数 = V_比べる_表の有無(l_乱数, l_真の配列, l_インデックス, l_表, p_k長);
            Assert.True(l_変わった数 > 100);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 誤りを入れたリードを作り、表を使ったときと使わないときの訂正が同じかを確かめて、訂正のあったリードの数を返す
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_真の配列">元の配列</param>
        /// <param name="p_インデックス">信頼できる k-mer 集合</param>
        /// <param name="p_表">短い並びの表</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>訂正のあったリードの数</returns>
        private static int V_比べる_表の有無(Random p_乱数, string p_真の配列, TrustedKmerIndex p_インデックス, 部分kmerの表 p_表, int p_k長)
        {
            var l_変わった数 = 0;
            for (var l_回 = 0; l_回 < 400; l_回++)
            {
                var l_長さ = l_回 % 2 == 0 ? 150 : 250;
                var l_リード = p_真の配列.Substring(p_乱数.Next(p_真の配列.Length - l_長さ), l_長さ).ToCharArray();
                var l_誤り数 = l_回 % 4 == 0 ? 3 + p_乱数.Next(30) : p_乱数.Next(5);
                for (var l_誤り = 0; l_誤り < l_誤り数; l_誤り++)
                {
                    var l_位置 = l_回 % 4 == 0 && p_乱数.Next(2) == 0 ? l_リード.Length - 1 - p_乱数.Next(80) : p_乱数.Next(l_リード.Length);
                    l_リード[l_位置] = Consts.塩基文字[p_乱数.Next(4)];
                }

                if (l_回 % 10 == 0)
                {
                    l_リード[p_乱数.Next(l_リード.Length)] = 'N';
                }

                var l_塩基列 = Get_塩基列(new string(l_リード));
                var l_表なし = ErrorCorrector.Get_訂正結果(l_塩基列, p_インデックス, p_k長);
                var l_表あり = ErrorCorrector.Get_訂正結果(l_塩基列, p_インデックス, p_k長, p_部分表: p_表);
                Assert.Equal(l_表なし.A_訂正数, l_表あり.A_訂正数);
                Assert.Equal(l_表なし.A_塩基列, l_表あり.A_塩基列);
                l_変わった数 += l_表なし.A_訂正数 > 0 ? 1 : 0;
            }

            return l_変わった数;
        }

        /// <summary>
        /// ランダムな配列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_ランダムな配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列を右詰めの 2 bit パック値にする
        /// </summary>
        /// <param name="p_配列">ACGT の配列 (64 塩基まで)</param>
        /// <returns>パック値</returns>
        private static UInt128 Get_パック値(string p_配列)
        {
            return Get_パック値(Get_塩基列(p_配列));
        }

        /// <summary>
        /// 塩基 ID 列を右詰めの 2 bit パック値にする
        /// </summary>
        /// <param name="p_塩基列">塩基 ID 列 (64 塩基まで)</param>
        /// <returns>パック値</returns>
        private static UInt128 Get_パック値(byte[] p_塩基列)
        {
            UInt128 l_値 = 0;
            foreach (var l_塩基 in p_塩基列)
            {
                l_値 = (l_値 << 2) | (UInt128)(l_塩基 - Consts.塩基ID.A);
            }

            return l_値;
        }

        /// <summary>
        /// 逆相補の配列を返す
        /// </summary>
        /// <param name="p_配列">ACGT の配列</param>
        /// <returns>逆相補</returns>
        private static string Get_逆相補(string p_配列)
        {
            return string.Concat(p_配列.Reverse().Select(Util.Get_相補塩基));
        }

        /// <summary>
        /// 配列を塩基 ID 列へ変換する
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <returns>塩基 ID 列</returns>
        private static byte[] Get_塩基列(string p_配列)
        {
            return [.. p_配列.Select(Util.Get_塩基ID)];
        }

        /// <summary>
        /// 与えた配列から信頼できる k-mer 集合を組み立てる
        /// </summary>
        /// <param name="p_真の配列">元になる配列</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>信頼できる k-mer 集合</returns>
        private TrustedKmerIndex Get_インデックス(string p_真の配列, int p_k長)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = p_k長,
                A_スレッド数 = 1
            };
            var l_インデックス = new TrustedKmerIndex(this._一時ディレクトリ, ConfigurationManager.A_実行時引数.A_k長);
            var l_塩基列 = Get_塩基列(p_真の配列);
            for (var l_塩基列の位置 = 0; l_塩基列の位置 + p_k長 <= l_塩基列.Length; l_塩基列の位置++)
            {
                for (var l_回 = 0; l_回 < 3; l_回++)
                {
                    l_インデックス.V_登録(l_塩基列.AsSpan(l_塩基列の位置, p_k長));
                }
            }

            _ = l_インデックス.V_カットオフ(p_カットオフ: 2UL);
            return l_インデックス;
        }

        #endregion
    }
}
