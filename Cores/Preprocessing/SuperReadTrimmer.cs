using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 合成リードから、前の合成リードに無い並びを含む部分だけを取り出す<br/>
    /// 取り出した部分だけを引き継いでも、足される k-mer とその深さは、すべての合成リードを引き継いだときと同じになる
    /// </summary>
    internal sealed class SuperReadTrimmer
    {
        #region 定数

        /// <summary>
        /// 窓の値を 1 塩基ずつ更新する乗数 (奇数)
        /// </summary>
        private const ulong C_乗数 = 0x9E3779B97F4A7C15UL;

        /// <summary>
        /// 塩基以外の文字に与える値
        /// </summary>
        private const ulong C_塩基以外の値 = 0x1F83D9ABFB41BD6BUL;

        /// <summary>
        /// 値を散らす 1 つ目の乗数
        /// </summary>
        private const ulong C_散らす乗数1 = 0xBF58476D1CE4E5B9UL;

        /// <summary>
        /// 値を散らす 2 つ目の乗数
        /// </summary>
        private const ulong C_散らす乗数2 = 0x94D049BB133111EBUL;

        /// <summary>
        /// 乗数の逆元を求める反復の回数
        /// </summary>
        private const int C_逆元の反復 = 6;

        /// <summary>
        /// 塩基 ID ごとの値 (A・C・G・T が 1〜4、塩基でなければ 5)
        /// </summary>
        private static readonly ulong[] C_塩基の値 = [C_塩基以外の値, 0x3C6EF372FE94F82BUL, 0xA54FF53A5F1D36F1UL, 0x510E527FADE682D1UL, 0x9B05688C2B3E6C1FUL, C_塩基以外の値];

        /// <summary>
        /// 塩基 ID ごとの、相補の塩基の値
        /// </summary>
        private static readonly ulong[] C_相補の値 = [C_塩基以外の値, 0x9B05688C2B3E6C1FUL, 0x510E527FADE682D1UL, 0xA54FF53A5F1D36F1UL, 0x3C6EF372FE94F82BUL, C_塩基以外の値];

        #endregion

        #region 内部変数

        /// <summary>
        /// 合成リードを引き継ぐ最も短い k
        /// </summary>
        private readonly int _最短k長;

        /// <summary>
        /// 合成リードを引き継ぐ最も長い k (窓の長さ)
        /// </summary>
        private readonly int _最長k長;

        /// <summary>
        /// 乗数の、2 の 64 乗を法とする逆元
        /// </summary>
        private readonly ulong _逆元;

        /// <summary>
        /// 窓の先頭の塩基に掛かっている乗数の冪
        /// </summary>
        private readonly ulong _先頭の冪;

        /// <summary>
        /// 取り出した部分に入っている窓の値
        /// </summary>
        private readonly 散らした値の集合 _既出 = new();

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 引き継ぐ k の範囲を決める
        /// </summary>
        /// <param name="p_最短k長">合成リードを引き継ぐ最も短い k</param>
        /// <param name="p_最長k長">合成リードを引き継ぐ最も長い k</param>
        public SuperReadTrimmer(int p_最短k長, int p_最長k長)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(p_最短k長, 1);
            ArgumentOutOfRangeException.ThrowIfLessThan(p_最長k長, p_最短k長);
            this._最短k長 = p_最短k長;
            this._最長k長 = p_最長k長;
            this._逆元 = C_乗数;
            for (var l_回 = 0; l_回 < C_逆元の反復; l_回++)
            {
                this._逆元 *= 2UL - (C_乗数 * this._逆元);
            }

            this._先頭の冪 = 1UL;
            for (var l_位置 = 1; l_位置 < p_最長k長; l_位置++)
            {
                this._先頭の冪 *= C_乗数;
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 最も長い k の窓ごとの、向きによらない値
        /// </summary>
        /// <param name="p_配列">合成リードの配列</param>
        /// <returns>窓に満たない配列なら空</returns>
        public ulong[] Get_窓の値(string p_配列)
        {
            if (p_配列.Length < this._最長k長)
            {
                return [];
            }

            var l_値群 = new ulong[p_配列.Length - this._最長k長 + 1];
            var l_塩基ID列 = 塩基の変換.Get_塩基ID列(p_配列);
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_冪 = 1UL;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_値 = C_塩基の値[l_塩基ID列[l_位置]];
                var l_相補の値 = C_相補の値[l_塩基ID列[l_位置]];
                if (l_位置 < this._最長k長)
                {
                    l_順 = (l_順 * C_乗数) + l_値;
                    l_逆 += l_相補の値 * l_冪;
                    l_冪 *= C_乗数;
                }
                else
                {
                    var l_去る値 = C_塩基の値[l_塩基ID列[l_位置 - this._最長k長]];
                    var l_去る相補の値 = C_相補の値[l_塩基ID列[l_位置 - this._最長k長]];
                    l_順 = ((l_順 - (l_去る値 * this._先頭の冪)) * C_乗数) + l_値;
                    l_逆 = ((l_逆 - l_去る相補の値) * this._逆元) + (l_相補の値 * this._先頭の冪);
                }

                if (l_位置 >= this._最長k長 - 1)
                {
                    l_値群[l_位置 - this._最長k長 + 1] = Math.Min(Get_散らした値(l_順), Get_散らした値(l_逆));
                }
            }

            return l_値群;
        }

        /// <summary>
        /// どの窓も、既に取り出した部分にあるか (取り出しと同時には呼ばない)
        /// </summary>
        /// <param name="p_窓の値">Get_窓の値 の結果</param>
        /// <returns>窓が無ければ false</returns>
        public bool Isすべて既出(ulong[] p_窓の値)
        {
            return p_窓の値.Length > 0 && Array.TrueForAll(p_窓の値, this._既出.Has値);
        }

        /// <summary>
        /// 引き継がれる k-mer のある範囲のうち、まだ取り出していない窓を含む部分
        /// </summary>
        /// <param name="p_合成リード">合成リード</param>
        /// <param name="p_窓の値">合成リードの配列の Get_窓の値 の結果</param>
        /// <returns>配列の順に並べた部分</returns>
        public IEnumerable<引き継ぎ配列> Get_新しい部分(引き継ぎ配列 p_合成リード, ulong[] p_窓の値)
        {
            foreach (var (l_開始, l_終了) in this.Get_引き継がれる範囲(p_合成リード))
            {
                if (l_終了 - l_開始 < this._最長k長)
                {
                    yield return Get_部分(p_合成リード, l_開始, l_終了);
                    continue;
                }

                var l_最初 = -1;
                var l_最後 = -1;
                for (var l_窓 = l_開始; l_窓 + this._最長k長 <= l_終了; l_窓++)
                {
                    if (!this._既出.Is成功_追加(p_窓の値[l_窓]))
                    {
                        continue;
                    }

                    if (l_最初 >= 0 && l_窓 - l_最後 > this._最長k長)
                    {
                        yield return Get_部分(p_合成リード, l_最初, l_最後 + this._最長k長);
                        l_最初 = -1;
                    }

                    l_最初 = l_最初 < 0 ? l_窓 : l_最初;
                    l_最後 = l_窓;
                }

                if (l_最初 >= 0)
                {
                    yield return Get_部分(p_合成リード, l_最初, l_最後 + this._最長k長);
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 深さ 0 の k-mer と、リードで読まれていない範囲で区切った、引き継がれる k-mer のある範囲
        /// </summary>
        /// <param name="p_合成リード">合成リード</param>
        /// <returns>塩基の開始位置と、終わりの次の位置</returns>
        private List<(int A_開始, int A_終了)> Get_引き継がれる範囲(引き継ぎ配列 p_合成リード)
        {
            var l_カバレッジ = p_合成リード.A_カバレッジ;
            var l_Is除く = new bool[l_カバレッジ.Length];
            foreach (var (l_範囲の開始, l_範囲の終了) in p_合成リード.A_未観測の連続範囲 ?? [])
            {
                var l_下 = Math.Max(0, l_範囲の開始 - p_合成リード.A_k長 + 1);
                var l_上 = Math.Min(l_カバレッジ.Length - 1, l_範囲の終了 + KmerCarryOver.C_持ち越し検証のr長 - 1);
                for (var l_位置 = l_下; l_位置 <= l_上; l_位置++)
                {
                    l_Is除く[l_位置] = true;
                }
            }

            List<(int A_開始, int A_終了)> l_範囲群 = [];
            var l_開始 = -1;
            for (var l_位置 = 0; l_位置 <= l_カバレッジ.Length; l_位置++)
            {
                if (l_位置 < l_カバレッジ.Length && l_カバレッジ[l_位置] > 0 && !l_Is除く[l_位置])
                {
                    l_開始 = l_開始 < 0 ? l_位置 : l_開始;
                    continue;
                }

                var l_終了 = l_位置 + p_合成リード.A_k長 - 1;
                if (l_開始 >= 0 && l_終了 - l_開始 >= this._最短k長)
                {
                    l_範囲群.Add((l_開始, l_終了));
                }

                l_開始 = -1;
            }

            return l_範囲群;
        }

        /// <summary>
        /// 合成リードの一部を、その範囲のカバレッジと一緒に切り出す
        /// </summary>
        /// <param name="p_合成リード">合成リード</param>
        /// <param name="p_開始">塩基の開始位置</param>
        /// <param name="p_終了">終わりの次の位置</param>
        /// <returns></returns>
        private static 引き継ぎ配列 Get_部分(引き継ぎ配列 p_合成リード, int p_開始, int p_終了)
        {
            return p_合成リード with
            {
                A_配列 = p_合成リード.A_配列[p_開始..p_終了],
                A_カバレッジ = p_合成リード.A_カバレッジ[p_開始..(p_終了 - p_合成リード.A_k長 + 1)],
                A_未観測の連続範囲 = null
            };
        }

        /// <summary>
        /// 窓の値のビットを散らす
        /// </summary>
        /// <param name="p_値">値</param>
        /// <returns></returns>
        private static ulong Get_散らした値(ulong p_値)
        {
            var l_値 = (p_値 ^ (p_値 >> 30)) * C_散らす乗数1;
            l_値 = (l_値 ^ (l_値 >> 27)) * C_散らす乗数2;
            return l_値 ^ (l_値 >> 31);
        }

        #endregion
    }
}
