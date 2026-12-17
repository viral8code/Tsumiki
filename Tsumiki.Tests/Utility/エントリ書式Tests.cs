using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// k-mer と出現回数の 1 件の書き方と、それを読む部品の検証
    /// </summary>
    public class エントリ書式Tests
    {
        #region 公開メソッド

        /// <summary>
        /// 出現回数は 7 ビットずつ下の桁から置き、続きがあるバイトだけ上のビットを立てる (手で計算した値)
        /// </summary>
        /// <param name="p_出現回数"></param>
        /// <param name="p_期待">k-mer のあとのバイト列</param>
        [Theory]
        [InlineData(1UL, new byte[] { 0x01 })]
        [InlineData(127UL, new byte[] { 0x7F })]
        [InlineData(128UL, new byte[] { 0x80, 0x01 })]
        [InlineData(300UL, new byte[] { 0xAC, 0x02 })]
        [InlineData(16_384UL, new byte[] { 0x80, 0x80, 0x01 })]
        [InlineData(ulong.MaxValue, new byte[] { 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x01 })]
        public void V_出現回数は7ビットずつ置く(ulong p_出現回数, byte[] p_期待)
        {
            byte[] l_キー = [0x12, 0x34, 0x56];
            using var l_流れ = new MemoryStream();
            エントリ書式.V_書込(l_流れ, l_キー, p_出現回数);

            Assert.Equal([.. l_キー, .. p_期待], l_流れ.ToArray());
            Assert.Equal(p_期待.Length, エントリ書式.Get_回数の長さ(p_期待, out var l_読んだ回数));
            Assert.Equal(p_出現回数, l_読んだ回数);
        }

        /// <summary>
        /// 途中で切れた出現回数は読めない
        /// </summary>
        [Fact]
        public void V_途中で切れた出現回数は読めない()
        {
            Assert.Equal(0, エントリ書式.Get_回数の長さ([0x80, 0x80], out var l_回数));
            Assert.Equal(0UL, l_回数);
            Assert.Equal(0, エントリ書式.Get_回数の長さ([], out _));
        }

        /// <summary>
        /// 長さの違う件が読み込みの区切りをまたいで並んでも、書いた順に同じ k-mer と出現回数で読める (末尾の切れた件は読まない)
        /// </summary>
        /// <param name="p_パック長">パック済みの k-mer の長さ</param>
        [Theory]
        [InlineData(6)]
        [InlineData(25)]
        public void V_書いた順に同じ件が読める(int p_パック長)
        {
            var l_乱数 = new Random(p_パック長);
            var l_件群 = new List<(byte[] A_キー, ulong A_出現回数)>();
            using var l_流れ = new MemoryStream();
            for (var l_インデックス = 0; l_インデックス < 20_000; l_インデックス++)
            {
                var l_キー = new byte[p_パック長];
                l_乱数.NextBytes(l_キー);
                var l_出現回数 = (l_インデックス % 4) switch
                {
                    0 => 1UL,
                    1 => (ulong)l_乱数.Next(2, 128),
                    2 => (ulong)l_乱数.Next(128, 1 << 20),
                    _ => (ulong)l_乱数.NextInt64() << 1,
                };
                l_件群.Add((l_キー, l_出現回数));
                エントリ書式.V_書込(l_流れ, l_キー, l_出現回数);
            }

            l_流れ.Write([0x01, 0x02]);
            l_流れ.Position = 0;
            using var l_読み込み = new エントリ読み込み(l_流れ, p_パック長);
            foreach (var (l_キー, l_出現回数) in l_件群)
            {
                Assert.True(l_読み込み.A_Has項目);
                Assert.True(l_読み込み.A_キー.SequenceEqual(l_キー));
                Assert.Equal(l_出現回数, l_読み込み.A_出現回数);
                l_読み込み.V_進む();
            }

            Assert.False(l_読み込み.A_Has項目);
        }

        /// <summary>
        /// 空の流れからは何も読めない
        /// </summary>
        [Fact]
        public void V_空の流れからは何も読めない()
        {
            using var l_読み込み = new エントリ読み込み(new MemoryStream(), 6);
            Assert.False(l_読み込み.A_Has項目);
        }

        #endregion
    }
}
