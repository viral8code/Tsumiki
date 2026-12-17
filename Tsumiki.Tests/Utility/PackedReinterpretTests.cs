using Tsumiki.Commons;
using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// ディスク上のパック済みバイト列を、塩基列へ展開せずそのままパック値として読み替えられることを固定する
    /// </summary>
    public class PackedReinterpretTests
    {
        #region 公開メソッド

        /// <summary>
        /// 展開した塩基列をパックした結果と、読み替え_小の結果が一致する
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(21)]
        [InlineData(31)]
        [InlineData(32)]
        public void V_読み替え_小はパックした結果と一致する(int p_k長)
        {
            var l_塩基 = Get_塩基ID列(p_k長, 7 + p_k長);
            var l_パック = Get_パック済み(l_塩基);
            var l_余り = (8 * l_パック.Length) - (2 * p_k長);
            Assert.Equal(TrustedKmerIndex.Get_パック_小(l_塩基), TrustedKmerIndex.Get_読み替え_小(l_パック, l_余り));
        }

        /// <summary>
        /// 展開した塩基列をパックした結果と、読み替え_中の結果が一致する
        /// </summary>
        /// <param name="p_k長"></param>
        [Theory]
        [InlineData(33)]
        [InlineData(41)]
        [InlineData(63)]
        [InlineData(64)]
        public void V_読み替え_中はパックした結果と一致する(int p_k長)
        {
            var l_塩基 = Get_塩基ID列(p_k長, 11 + p_k長);
            var l_パック = Get_パック済み(l_塩基);
            var l_余り = (8 * l_パック.Length) - (2 * p_k長);
            Assert.Equal(TrustedKmerIndex.Get_パック_中(l_塩基), TrustedKmerIndex.Get_読み替え_中(l_パック, l_余り));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基 ID 列を、ディスク上と同じ並びのバイト列へ詰める
        /// </summary>
        /// <param name="p_塩基ID列">元の塩基 ID 列</param>
        /// <returns>詰めたバイト列</returns>
        private static byte[] Get_パック済み(byte[] p_塩基ID列)
        {
            var l_パック = new byte[(p_塩基ID列.Length + 3) / 4];
            var l_位置 = 0;
            for (var l_塩基ID列の位置 = 0; l_塩基ID列の位置 < p_塩基ID列.Length; l_塩基ID列の位置 += 4)
            {
                var l_バイト = 0;
                for (var l_インデックス = 0; l_インデックス < 4; l_インデックス++)
                {
                    var l_塩基ID = l_塩基ID列の位置 + l_インデックス < p_塩基ID列.Length ? p_塩基ID列[l_塩基ID列の位置 + l_インデックス] : Consts.塩基ID.A;
                    l_バイト <<= 2;
                    l_バイト |= l_塩基ID - 1;
                }

                l_パック[l_位置++] = (byte)l_バイト;
            }

            return l_パック;
        }

        /// <summary>
        /// 乱数から塩基 ID 列を作る
        /// </summary>
        /// <param name="p_長さ">作る長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基 ID 列</returns>
        private static byte[] Get_塩基ID列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return[..Enumerable.Range(0, p_長さ).Select(_ => (byte)(l_乱数.Next(4) + 1))];
        }

        #endregion
    }
}
