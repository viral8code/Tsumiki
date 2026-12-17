using Tsumiki.Utilities;

namespace Tsumiki.Tests.Utility
{
    /// <summary>
    /// 1 回の門が、2 回以上印を付けたハッシュを必ず通し、1 回だけのハッシュは位置が重ならない限り通さないことの検証
    /// </summary>
    public class SingletonKmerGateTests
    {
        #region 定数

        /// <summary>
        /// 確かめに使う位置の数 (256 個の塊)
        /// </summary>
        private const long C_位置数 = 1L << 16;

        /// <summary>
        /// 塊 1、位置 3 と 2 を指すハッシュ
        /// </summary>
        private const ulong C_塊1のハッシュ = 0x0001_0203UL;

        /// <summary>
        /// 塊 2、位置 3 と 2 を指すハッシュ
        /// </summary>
        private const ulong C_塊2のハッシュ = 0x0002_0203UL;

        /// <summary>
        /// 塊を選ぶビットより上だけが塊 1 のハッシュと違うハッシュ (同じ塊、同じ位置)
        /// </summary>
        private const ulong C_塊1と重なるハッシュ = 0x0001_0000_0001_0203UL;

        /// <summary>
        /// 2 つの位置が同じ 5 を指すハッシュ (2 つ目は 4 に替わる)
        /// </summary>
        private const ulong C_位置が同じハッシュ = 0x0001_0505UL;

        /// <summary>
        /// 位置 5 と 6 を指すハッシュ (位置が同じハッシュと 5 だけを分ける)
        /// </summary>
        private const ulong C_位置5を分けるハッシュ = 0x0001_0605UL;

        /// <summary>
        /// 並列で印を付ける繰り返しの回数
        /// </summary>
        private const int C_並列の繰り返し数 = 1_000;

        /// <summary>
        /// メモリ予算 2 GiB
        /// </summary>
        private const long C_予算_2GiB = 1L << 31;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じハッシュは 1 回では通らず、2 回で通る
        /// </summary>
        [Fact]
        public void V_同じハッシュは2回目から通る()
        {
            var l_門 = new SingletonKmerGate(C_位置数);
            l_門.V_印(C_塊1のハッシュ);
            Assert.False(l_門.Is通す(C_塊1のハッシュ));
            l_門.V_印(C_塊1のハッシュ);
            Assert.True(l_門.Is通す(C_塊1のハッシュ));
            l_門.V_印(C_塊1のハッシュ);
            Assert.True(l_門.Is通す(C_塊1のハッシュ));
        }

        /// <summary>
        /// 別の塊を指す 2 つのハッシュは、1 回ずつではどちらも通らない
        /// </summary>
        [Fact]
        public void V_別の塊のハッシュは1回ずつでは通らない()
        {
            var l_門 = new SingletonKmerGate(C_位置数);
            l_門.V_印(C_塊1のハッシュ);
            l_門.V_印(C_塊2のハッシュ);
            Assert.False(l_門.Is通す(C_塊1のハッシュ));
            Assert.False(l_門.Is通す(C_塊2のハッシュ));
        }

        /// <summary>
        /// 同じ塊の同じ 2 つの位置を指す別のハッシュは、1 回ずつで互いに通す (数えは正確なまま、表に入る件が増えるだけ)
        /// </summary>
        [Fact]
        public void V_位置が重なる別のハッシュは1回ずつで通る()
        {
            var l_門 = new SingletonKmerGate(C_位置数);
            l_門.V_印(C_塊1のハッシュ);
            l_門.V_印(C_塊1と重なるハッシュ);
            Assert.True(l_門.Is通す(C_塊1のハッシュ));
            Assert.True(l_門.Is通す(C_塊1と重なるハッシュ));
        }

        /// <summary>
        /// 2 つの位置のうち 1 つだけに 2 回以上の印があっても通らない
        /// </summary>
        [Fact]
        public void V_位置の片方だけが2回以上では通らない()
        {
            var l_門 = new SingletonKmerGate(C_位置数);
            l_門.V_印(C_位置が同じハッシュ);
            Assert.False(l_門.Is通す(C_位置が同じハッシュ));
            l_門.V_印(C_位置5を分けるハッシュ);
            Assert.False(l_門.Is通す(C_位置が同じハッシュ));
            Assert.False(l_門.Is通す(C_位置5を分けるハッシュ));
            l_門.V_印(C_位置が同じハッシュ);
            Assert.True(l_門.Is通す(C_位置が同じハッシュ));
        }

        /// <summary>
        /// 2 つのスレッドが同じハッシュに 1 回ずつ同時に印を付けても、いつも通す
        /// </summary>
        [Fact]
        public void V_2つのスレッドから1回ずつ印を付けても通る()
        {
            for (var l_並列の繰り返し = 0; l_並列の繰り返し < C_並列の繰り返し数; l_並列の繰り返し++)
            {
                var l_門 = new SingletonKmerGate(C_位置数);
                using var l_そろえ = new Barrier(2);
                var l_スレッド群 = Enumerable.Range(0, 2).Select(_ => new Thread(() =>
                {
                    l_そろえ.SignalAndWait();
                    l_門.V_印(C_塊1のハッシュ);
                })).ToArray();
                foreach (var l_スレッド in l_スレッド群)
                {
                    l_スレッド.Start();
                }

                foreach (var l_スレッド in l_スレッド群)
                {
                    l_スレッド.Join();
                }

                Assert.True(l_門.Is通す(C_塊1のハッシュ));
            }
        }

        /// <summary>
        /// 位置の数は延べ数の見込みの 2 倍以上の 2 の冪で、下限 2^16、上限 2^31、予算のバイト数以下の 2 の冪で抑える
        /// </summary>
        /// <param name="p_延べ数の見込み">k-mer の延べ数の見込み</param>
        /// <param name="p_予算">メモリ予算のバイト数</param>
        /// <param name="p_期待">期待する位置の数</param>
        [Theory]
        [InlineData(0L, C_予算_2GiB, 1L << 16)]
        [InlineData(1_000_000L, C_予算_2GiB, 1L << 21)]
        [InlineData(1_000_000_000L, C_予算_2GiB, 1L << 31)]
        [InlineData(10_000_000_000L, C_予算_2GiB, 1L << 31)]
        [InlineData(10_000_000_000L, 805_306_368L, 1L << 29)]
        [InlineData(10_000_000_000L, 3L << 30, 1L << 31)]
        [InlineData(100L, 0L, 1L << 16)]
        public void V_位置の数を見込みと予算から決める(long p_延べ数の見込み, long p_予算, long p_期待)
        {
            Assert.Equal(p_期待, SingletonKmerGate.Get_位置数(p_延べ数の見込み, p_予算));
        }

        /// <summary>
        /// 位置の数は 1 つの塊 (256) 以上の 2 の冪だけを受け付ける
        /// </summary>
        [Fact]
        public void V_位置の数は塊以上の2の冪だけ()
        {
            _ = Assert.Throws<ArgumentOutOfRangeException>(() => new SingletonKmerGate(100L));
            _ = Assert.Throws<ArgumentOutOfRangeException>(() => new SingletonKmerGate(128L));
            Assert.Equal(256L, new SingletonKmerGate(256L).A_位置数);
            Assert.Equal(C_位置数, new SingletonKmerGate(C_位置数).A_位置数);
        }

        #endregion
    }
}
