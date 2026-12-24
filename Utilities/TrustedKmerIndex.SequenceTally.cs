using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Tsumiki.Models.Foundation;

namespace Tsumiki.Utilities
{
    /// <summary>
    /// 信頼できる k-mer が配列に出る数を、出現回数の値の上位に置いて数える部分
    /// </summary>
    internal partial class TrustedKmerIndex
    {
        #region 公開メソッド

        /// <summary>
        /// 正規形の k-mer が配列に 1 回出たことを、出現回数の値の上位に足す (k &lt;= 128、戻すまで出現回数は引けない)
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns>信頼できる k-mer 集合に無ければ false</returns>
        public bool Is成功_数える_配列_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            return Is成功_足す_配列の数(ref this.Get_値の参照(p_上位, p_下位));
        }

        /// <summary>
        /// 正規形の k-mer が配列に 1 回出たことを、出現回数の値の上位に足す (k &gt; 128、戻すまで出現回数は引けない)
        /// </summary>
        /// <param name="p_正規形"></param>
        /// <returns>信頼できる k-mer 集合に無ければ false</returns>
        public bool Is成功_数える_配列_正規形(KmerKey p_正規形)
        {
            return Is成功_足す_配列の数(ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_大!, p_正規形));
        }

        /// <summary>
        /// 正規形の k-mer の、配列に出た数を 0 に戻す (k &lt;= 128)
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        public void V_戻す_配列の数_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            V_戻す_配列の数(ref this.Get_値の参照(p_上位, p_下位));
        }

        /// <summary>
        /// 正規形の k-mer の、配列に出た数を 0 に戻す (k &gt; 128)
        /// </summary>
        /// <param name="p_正規形"></param>
        public void V_戻す_配列の数_正規形(KmerKey p_正規形)
        {
            V_戻す_配列の数(ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_大!, p_正規形));
        }

        /// <summary>
        /// 数えた配列に出た k-mer か
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>信頼できる k-mer で、配列に 1 回以上出ていれば true</returns>
        public bool Is配列に出た(ReadOnlySpan<byte> p_kmer)
        {
            return this.Get_生の値(p_kmer) >> C_配列の数の桁 > 0UL;
        }

        /// <summary>
        /// 数えた配列に 1 回も出ない信頼できる k-mer を、Get_信頼kmer一覧 の順と向きで返す
        /// </summary>
        /// <returns></returns>
        public List<byte[]> Get_配列に出ないkmer一覧()
        {
            return this._Is小経路使用 ? Get_配列に出ないkmer一覧(this._信頼kmer_小!, x => Get_復元_小(x, this._k長)) : this._Is中経路使用 ? Get_配列に出ないkmer一覧(this._信頼kmer_中!, x => Get_復元_中(x, this._k長)) : this._Is長経路使用 ? Get_配列に出ないkmer一覧(this._信頼kmer_長!, x => Get_復元_長(x, this._k長)) : Get_配列に出ないkmer一覧(this._信頼kmer_大!, x => x.Get_塩基列(this._k長));
        }

        /// <summary>
        /// 信頼できる k-mer ごとの、出現回数と、数えた配列に出た数を返す
        /// </summary>
        /// <returns></returns>
        public IEnumerable<(ulong A_カバレッジ, long A_配列の数)> Get_カバレッジと配列の数一覧()
        {
            IEnumerable<ulong> l_値群 = this._Is小経路使用 ? this._信頼kmer_小!.Values : this._Is中経路使用 ? this._信頼kmer_中!.Values : this._Is長経路使用 ? this._信頼kmer_長!.Values : this._信頼kmer_大!.Values;
            foreach (var l_値 in l_値群)
            {
                yield return (l_値 & C_カバレッジのマスク, (long)(l_値 >> C_配列の数の桁));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 正規形の右詰めパック値の k-mer の、出現回数の置き場所 (k &lt;= 128)
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns>集合に無ければ空の参照</returns>
        private ref ulong Get_値の参照(UInt128 p_上位, UInt128 p_下位)
        {
            if (this._Is小経路使用)
            {
                return ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_小!, (ulong)p_下位);
            }

            if (this._Is中経路使用)
            {
                return ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_中!, p_下位);
            }

            return ref CollectionsMarshal.GetValueRefOrNullRef(this._信頼kmer_長!, (p_上位, p_下位));
        }

        /// <summary>
        /// 出現回数の値の上位に、配列に出た数を 1 足す
        /// </summary>
        /// <param name="p_値">出現回数の置き場所、集合に無ければ空の参照</param>
        /// <returns>空の参照なら false</returns>
        private static bool Is成功_足す_配列の数(ref ulong p_値)
        {
            if (Unsafe.IsNullRef(ref p_値))
            {
                return false;
            }

            _ = Interlocked.Add(ref p_値, 1UL << C_配列の数の桁);
            return true;
        }

        /// <summary>
        /// 出現回数の値の上位の、配列に出た数を 0 に戻す
        /// </summary>
        /// <param name="p_値">出現回数の置き場所、集合に無ければ空の参照</param>
        private static void V_戻す_配列の数(ref ulong p_値)
        {
            if (!Unsafe.IsNullRef(ref p_値))
            {
                _ = Interlocked.And(ref p_値, (1UL << C_配列の数の桁) - 1UL);
            }
        }

        /// <summary>
        /// 数えた配列に 1 回も出ない k-mer を、集合の順に復元して返す
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_集合">信頼できる k-mer 集合</param>
        /// <param name="p_復元">鍵から塩基 ID 列への変換</param>
        /// <returns></returns>
        private static List<byte[]> Get_配列に出ないkmer一覧<T>(Dictionary<T, ulong> p_集合, Func<T, byte[]> p_復元)
            where T : notnull
        {
            List<byte[]> l_結果 = [];
            foreach (var (l_鍵, l_値) in p_集合)
            {
                if (l_値 >> C_配列の数の桁 == 0UL)
                {
                    l_結果.Add(p_復元(l_鍵));
                }
            }

            return l_結果;
        }

        #endregion
    }
}
