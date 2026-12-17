using System.Text;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// 合成リードを中間データの置き場に 1 本ずつ書き、書いた順に読み戻す
    /// </summary>
    internal sealed class 合成リード庫
    {
        #region 定数

        /// <summary>
        /// 読み書きのバッファの大きさ
        /// </summary>
        private const int C_バッファの大きさ = 1 << 20;

        #endregion

        #region 内部変数

        /// <summary>
        /// 置き場のパス
        /// </summary>
        private readonly string _パス;

        #endregion

        #region プロパティ

        /// <summary>
        /// このプロセスで書いた合成リードの本数
        /// </summary>
        public int A_本数 { get; private set; }

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 置き場のパスを決める (まだ何も書かない)
        /// </summary>
        /// <param name="p_パス"></param>
        public 合成リード庫(string p_パス)
        {
            this._パス = p_パス;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 合成リードを順に書き、前に書いたものと置き換える
        /// </summary>
        /// <param name="p_合成リード"></param>
        public void V_書き込み(IEnumerable<引き継ぎ配列> p_合成リード)
        {
            this.A_本数 = 0;
            var l_本数 = 0;
            using (var l_書き込み = new BinaryWriter(new BufferedStream(中間データ置き場.Get_書込ストリーム(this._パス), C_バッファの大きさ), Encoding.UTF8))
            {
                foreach (var l_配列 in p_合成リード)
                {
                    V_書き込み_1本(l_書き込み, l_配列);
                    l_本数++;
                }
            }

            this.A_本数 = l_本数;
        }

        /// <summary>
        /// 書いた合成リードを、書いた順に 1 本ずつ読み戻す
        /// </summary>
        /// <returns></returns>
        public IEnumerable<引き継ぎ配列> Get_列()
        {
            var l_本数 = this.A_本数;
            if (l_本数 == 0)
            {
                yield break;
            }

            using var l_読み込み = new BinaryReader(new BufferedStream(中間データ置き場.Get_読込ストリーム(this._パス), C_バッファの大きさ), Encoding.UTF8);
            for (var l_本数の番号 = 0; l_本数の番号 < l_本数; l_本数の番号++)
            {
                yield return Get_読み込み_1本(l_読み込み);
            }
        }

        /// <summary>
        /// 置き場から消し、本数を 0 にする
        /// </summary>
        public void V_削除()
        {
            this.A_本数 = 0;
            if (中間データ置き場.Is存在(this._パス))
            {
                中間データ置き場.V_削除(this._パス);
            }
        }

        /// <summary>
        /// 引き継ぎ配列 1 本を書く (再開の記録と同じ書き方)
        /// </summary>
        /// <param name="p_書き込み"></param>
        /// <param name="p_配列"></param>
        public static void V_書き込み_1本(BinaryWriter p_書き込み, 引き継ぎ配列 p_配列)
        {
            p_書き込み.Write(p_配列.A_配列);
            p_書き込み.Write7BitEncodedInt(p_配列.A_k長);
            p_書き込み.Write(p_配列.A_Is確定経路);
            p_書き込み.Write7BitEncodedInt(p_配列.A_カバレッジ.Length);
            foreach (var l_値 in p_配列.A_カバレッジ)
            {
                p_書き込み.Write7BitEncodedInt(l_値);
            }

            p_書き込み.Write(p_配列.A_分岐の継ぎ目位置 is not null);
            if (p_配列.A_分岐の継ぎ目位置 is { } l_継ぎ目)
            {
                p_書き込み.Write7BitEncodedInt(l_継ぎ目.Count);
                foreach (var l_位置 in l_継ぎ目)
                {
                    p_書き込み.Write7BitEncodedInt(l_位置);
                }
            }

            p_書き込み.Write(p_配列.A_未観測の連続範囲 is not null);
            if (p_配列.A_未観測の連続範囲 is { } l_範囲群)
            {
                p_書き込み.Write7BitEncodedInt(l_範囲群.Count);
                foreach (var (l_開始, l_終了) in l_範囲群)
                {
                    p_書き込み.Write7BitEncodedInt(l_開始);
                    p_書き込み.Write7BitEncodedInt(l_終了);
                }
            }
        }

        /// <summary>
        /// 引き継ぎ配列 1 本を読む (再開の記録と同じ読み方)
        /// </summary>
        /// <param name="p_読み込み"></param>
        /// <returns></returns>
        public static 引き継ぎ配列 Get_読み込み_1本(BinaryReader p_読み込み)
        {
            var l_配列 = p_読み込み.ReadString();
            var l_k長 = p_読み込み.Read7BitEncodedInt();
            var l_Is確定経路 = p_読み込み.ReadBoolean();
            var l_カバレッジ = new int[p_読み込み.Read7BitEncodedInt()];
            for (var l_カバレッジの番号 = 0; l_カバレッジの番号 < l_カバレッジ.Length; l_カバレッジの番号++)
            {
                l_カバレッジ[l_カバレッジの番号] = p_読み込み.Read7BitEncodedInt();
            }

            List<int>? l_継ぎ目 = null;
            if (p_読み込み.ReadBoolean())
            {
                l_継ぎ目 = new List<int>(p_読み込み.Read7BitEncodedInt());
                for (var l_インデックス = l_継ぎ目.Capacity; l_インデックス > 0; l_インデックス--)
                {
                    l_継ぎ目.Add(p_読み込み.Read7BitEncodedInt());
                }
            }

            List<(int A_開始, int A_終了)>? l_範囲群 = null;
            if (p_読み込み.ReadBoolean())
            {
                l_範囲群 = new List<(int, int)>(p_読み込み.Read7BitEncodedInt());
                for (var l_インデックス = l_範囲群.Capacity; l_インデックス > 0; l_インデックス--)
                {
                    l_範囲群.Add((p_読み込み.Read7BitEncodedInt(), p_読み込み.Read7BitEncodedInt()));
                }
            }

            return new 引き継ぎ配列(l_配列, l_カバレッジ, l_k長, l_Is確定経路, l_継ぎ目, l_範囲群);
        }

        #endregion
    }
}
