using System.Buffers.Binary;
using System.Runtime.InteropServices;
using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Models.Preprocessing;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.Preprocessing
{
    /// <summary>
    /// リードの k-mer を小さい束に分け、束ごとの表で数える
    /// </summary>
    internal static class SuperKmerCounter
    {
        #region 定数

        /// <summary>
        /// 同時に読むファイルの数
        /// </summary>
        private const int C_同時に読むファイル数 = 2;

        /// <summary>
        /// 小さい鍵 (64 bit) に載る k 長の上限
        /// </summary>
        private const int C_小さい鍵のk上限 = 32;

        /// <summary>
        /// 中くらいの鍵 (128 bit) に載る k 長の上限
        /// </summary>
        private const int C_中くらいの鍵のk上限 = 64;

        /// <summary>
        /// 塩基 1 つあたり、溜める並びのバイト数の見込み (k = 21 で 1.3、k が長いほど減る)
        /// </summary>
        private const double C_塩基あたりのバイト数 = 1.4D;

        /// <summary>
        /// 1 つの束を一度に数える k-mer の延べ数の上限、超えた束は鍵のハッシュで何回かに分けて数える
        /// </summary>
        private const long C_一度に数えるkmerの上限 = 1L << 22;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 数えの予算に収まるように、束を何組に分けて読み直すか
        /// </summary>
        /// <param name="p_塩基数の見込み"></param>
        /// <param name="p_予算バイト数">0 以下なら分けない</param>
        /// <returns></returns>
        public static int Get_組の数(long p_塩基数の見込み, long p_予算バイト数)
        {
            return p_予算バイト数 <= 0L ? 1 : (int)Math.Clamp(Math.Ceiling(p_塩基数の見込み * C_塩基あたりのバイト数 / p_予算バイト数), 1D, SuperKmerSplitter.C_束の数);
        }

        /// <summary>
        /// リードの k-mer を数える
        /// </summary>
        /// <param name="p_レコード群">ファイルごとの、配列と品質の列を返す処理と、これより低い品質の塩基を曖昧塩基とみなす下限</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_組の数">束を何組に分け、リードを何回読むか</param>
        /// <param name="p_スレッド数">並列度</param>
        /// <param name="p_Is1回も残す">1 回しか出ない k-mer も渡すか</param>
        /// <param name="p_Is度数だけ">度数分布だけを求め、k-mer は渡さないか</param>
        /// <param name="p_一時ディレクトリ">メモリに置けない大きさの結果を書く場所</param>
        /// <param name="p_置いたリード">p_レコード群 のほかに、場所の本数で数えるリード、無ければ null</param>
        /// <param name="p_一度に数える上限">1 つの束を一度に数える k-mer の延べ数の上限 (1 以上)</param>
        /// <returns>数えた結果</returns>
        public static 数えた結果 Get_数えた結果(IReadOnlyList<(Func<IEnumerable<(string A_配列, string A_クオリティ)>> A_読む, int A_品質下限)> p_レコード群, int p_k長, int p_組の数, int p_スレッド数, bool p_Is1回も残す, bool p_Is度数だけ, string p_一時ディレクトリ, 置いたリード? p_置いたリード = null, long p_一度に数える上限 = C_一度に数えるkmerの上限)
        {
            return p_k長 <= C_小さい鍵のk上限
                ? Get_数えた結果<束の鍵_小>(p_レコード群, p_k長, p_組の数, p_スレッド数, p_Is1回も残す, p_Is度数だけ, p_一時ディレクトリ, p_置いたリード, p_一度に数える上限)
                : p_k長 <= C_中くらいの鍵のk上限
                ? Get_数えた結果<束の鍵_中>(p_レコード群, p_k長, p_組の数, p_スレッド数, p_Is1回も残す, p_Is度数だけ, p_一時ディレクトリ, p_置いたリード, p_一度に数える上限)
                : p_k長 <= TrustedKmerIndex.C_パック値のk上限
                ? Get_数えた結果<束の鍵_長>(p_レコード群, p_k長, p_組の数, p_スレッド数, p_Is1回も残す, p_Is度数だけ, p_一時ディレクトリ, p_置いたリード, p_一度に数える上限)
                : Get_数えた結果_大(p_レコード群, p_k長, p_組の数, p_スレッド数, p_Is1回も残す, p_Is度数だけ, p_一時ディレクトリ, p_置いたリード, p_一度に数える上限);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 詰めた値の k-mer (k &lt;= 128) を数える
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_レコード群"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_スレッド数"></param>
        /// <param name="p_Is1回も残す"></param>
        /// <param name="p_Is度数だけ"></param>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_置いたリード"></param>
        /// <param name="p_一度に数える上限"></param>
        /// <returns></returns>
        private static 数えた結果 Get_数えた結果<T>(IReadOnlyList<(Func<IEnumerable<(string A_配列, string A_クオリティ)>> A_読む, int A_品質下限)> p_レコード群, int p_k長, int p_組の数, int p_スレッド数, bool p_Is1回も残す, bool p_Is度数だけ, string p_一時ディレクトリ, 置いたリード? p_置いたリード, long p_一度に数える上限)
            where T : unmanaged, I束の鍵<T>
        {
            var l_控え群 = Get_控え群<T, 束の表<T>>(p_レコード群, p_k長, p_組の数, p_スレッド数, p_置いたリード, p_一度に数える上限, static () => new 束の表<T>(), (l_塊群, l_分け数, l_分け番号, l_表, l_控え) =>
            {
                foreach (var (l_塊, l_Is重み付き) in l_塊群)
                {
                    V_数える_塊(l_塊, l_Is重み付き, p_k長, l_分け数, l_分け番号, l_表, l_控え.A_並び);
                }

                foreach (var (l_鍵, l_回数) in l_表.A_項目群)
                {
                    if (l_回数 == 0U || Is残さない(l_回数, p_Is1回も残す, l_控え))
                    {
                        continue;
                    }

                    var l_シャード = TrustedKmerIndex.Get_シャード番号(l_鍵.Get_値(p_k長), TrustedKmerIndex.C_シャード数);
                    if (p_Is度数だけ && l_回数 < TrustedKmerIndex.C_配列で数える出現回数の上限)
                    {
                        l_控え.V_足す_度数(l_シャード, l_回数);
                        continue;
                    }

                    l_控え.A_鍵群[l_シャード].Add(l_鍵);
                    l_控え.A_回数群[l_シャード].Add(l_回数);
                }

                l_表.V_空にする();
            });
            return Get_まとめた結果(l_控え群, p_組の数, p_Is度数だけ, p_スレッド数, s =>
            {
                var l_鍵群 = Get_繋いだ配列(l_控え群.Select(x => x.A_鍵群[s]));
                var l_回数群 = Get_繋いだ配列(l_控え群.Select(x => x.A_回数群[s]));
                Array.Sort(l_鍵群, l_回数群);
                return (l_回数群, () => CountingDB.Get_書いた件(p_一時ディレクトリ, (p_k長 + 3) / 4, l_鍵群.Length, (l_番号, l_書く先) =>
                {
                    CountingDB.V_変換_パック済みバイト列(l_鍵群[l_番号].Get_値(p_k長), p_k長, l_書く先);
                    return l_回数群[l_番号];
                }));
            });
        }

        /// <summary>
        /// 語の並びの k-mer (k &gt; 128) を数える
        /// </summary>
        /// <param name="p_レコード群"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_スレッド数"></param>
        /// <param name="p_Is1回も残す"></param>
        /// <param name="p_Is度数だけ"></param>
        /// <param name="p_一時ディレクトリ"></param>
        /// <param name="p_置いたリード"></param>
        /// <param name="p_一度に数える上限"></param>
        /// <returns></returns>
        private static 数えた結果 Get_数えた結果_大(IReadOnlyList<(Func<IEnumerable<(string A_配列, string A_クオリティ)>> A_読む, int A_品質下限)> p_レコード群, int p_k長, int p_組の数, int p_スレッド数, bool p_Is1回も残す, bool p_Is度数だけ, string p_一時ディレクトリ, 置いたリード? p_置いたリード, long p_一度に数える上限)
        {
            var l_パック長 = (p_k長 + 3) / 4;
            var l_語数 = (p_k長 + 31) / 32;
            var l_控え群 = Get_控え群<byte, 束の表_大>(p_レコード群, p_k長, p_組の数, p_スレッド数, p_置いたリード, p_一度に数える上限, () => new 束の表_大(l_語数), (l_塊群, l_分け数, l_分け番号, l_表, l_控え) =>
            {
                foreach (var (l_塊, l_Is重み付き) in l_塊群)
                {
                    V_数える_塊_大(l_塊, l_Is重み付き, p_k長, l_分け数, l_分け番号, l_表, l_控え.A_並び);
                }

                Span<byte> l_パック済み = stackalloc byte[l_パック長];
                for (var l_番号 = 0; l_番号 < l_表.A_件数; l_番号++)
                {
                    var l_回数 = l_表.Get_回数(l_番号);
                    if (Is残さない(l_回数, p_Is1回も残す, l_控え))
                    {
                        continue;
                    }

                    V_書く_語群(l_表.Get_語群(l_番号), l_パック済み);
                    var l_シャード = TrustedKmerIndex.Get_シャード番号(l_パック済み, TrustedKmerIndex.C_シャード数);
                    if (p_Is度数だけ && l_回数 < TrustedKmerIndex.C_配列で数える出現回数の上限)
                    {
                        l_控え.V_足す_度数(l_シャード, l_回数);
                        continue;
                    }

                    l_控え.A_鍵群[l_シャード].AddRange((ReadOnlySpan<byte>)l_パック済み);
                    l_控え.A_回数群[l_シャード].Add(l_回数);
                }

                l_表.V_空にする();
            });
            return Get_まとめた結果(l_控え群, p_組の数, p_Is度数だけ, p_スレッド数, s =>
            {
                var l_鍵群 = Get_繋いだ配列(l_控え群.Select(x => x.A_鍵群[s]));
                var l_回数群 = Get_繋いだ配列(l_控え群.Select(x => x.A_回数群[s]));
                var l_順 = Get_鍵の順(l_鍵群, l_パック長);
                return ([.. l_順.Select(x => l_回数群[x])], () => CountingDB.Get_書いた件(p_一時ディレクトリ, l_パック長, l_順.Length, (l_番号, l_書く先) =>
                {
                    l_鍵群.AsSpan(l_順[l_番号] * l_パック長, l_パック長).CopyTo(l_書く先);
                    return l_回数群[l_順[l_番号]];
                }));
            });
        }

        /// <summary>
        /// 組ごとに、リードを束に分けて溜め、束ごとの処理を並列に行う
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <typeparam name="TW">ワーカーごとの表</typeparam>
        /// <param name="p_レコード群"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_スレッド数"></param>
        /// <param name="p_置いたリード"></param>
        /// <param name="p_一度に数える上限"></param>
        /// <param name="p_表を作る"></param>
        /// <param name="p_数える">束の塊、束を分けて数える回数、数える回の番号を受け、その回の k-mer を表で数え、控えに足して、表を空にする処理</param>
        /// <returns>ワーカーごとの控え</returns>
        private static List<束の数えの控え<T>> Get_控え群<T, TW>(IReadOnlyList<(Func<IEnumerable<(string A_配列, string A_クオリティ)>> A_読む, int A_品質下限)> p_レコード群, int p_k長, int p_組の数, int p_スレッド数, 置いたリード? p_置いたリード, long p_一度に数える上限, Func<TW> p_表を作る, Action<List<(束の塊 A_塊, bool A_Is重み付き)>, int, int, TW, 束の数えの控え<T>> p_数える)
        {
            List<束の数えの控え<T>> l_控え群 = [];
            for (var l_組番号 = 0; l_組番号 < p_組の数; l_組番号++)
            {
                var l_分け手群 = Get_分け手群(p_レコード群, p_k長, p_組の数, l_組番号, p_スレッド数);
                var l_重み付きの分け手群 = p_置いたリード is null ? [] : Get_重み付きの分け手群(p_置いたリード, p_k長, p_組の数, l_組番号, p_スレッド数);
                _ = Parallel.For(0, SuperKmerSplitter.C_束の数, new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, () => (A_表: p_表を作る(), A_控え: new 束の数えの控え<T>(TrustedKmerIndex.C_シャード数)), (l_束, _, l_作業域) =>
                {
                    List<(束の塊 A_塊, bool A_Is重み付き)> l_塊群 = [.. l_分け手群.SelectMany(x => x.Get_渡す塊群(l_束)).Select(static x => (x, false)), .. l_重み付きの分け手群.SelectMany(x => x.Get_渡す塊群(l_束)).Select(static x => (x, true))];
                    var l_分け数 = (int)(1L + ((l_塊群.Sum(x => Get_kmerの延べ数(x.A_塊, x.A_Is重み付き, p_k長)) - 1L) / p_一度に数える上限));
                    for (var l_分け番号 = 0; l_分け番号 < l_分け数; l_分け番号++)
                    {
                        p_数える(l_塊群, l_分け数, l_分け番号, l_作業域.A_表, l_作業域.A_控え);
                    }

                    return l_作業域;
                }, l_作業域 =>
                {
                    lock (l_控え群)
                    {
                        l_控え群.Add(l_作業域.A_控え);
                    }
                });
            }

            return l_控え群;
        }

        /// <summary>
        /// リードを読み、ワーカーごとに束に分けて溜める
        /// </summary>
        /// <param name="p_レコード群"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_組番号">溜める組</param>
        /// <param name="p_スレッド数"></param>
        /// <returns>束に分けた並びを溜めた、ワーカーごとの部品</returns>
        private static SuperKmerSplitter[] Get_分け手群(IReadOnlyList<(Func<IEnumerable<(string A_配列, string A_クオリティ)>> A_読む, int A_品質下限)> p_レコード群, int p_k長, int p_組の数, int p_組番号, int p_スレッド数)
        {
            var l_1本あたり = (p_スレッド数 + C_同時に読むファイル数 - 1) / C_同時に読むファイル数;
            var l_分け手群 = Enumerable.Range(0, l_1本あたり * C_同時に読むファイル数).Select(_ => new SuperKmerSplitter(p_k長, p_組の数, p_組番号)).ToArray();
            foreach (var l_同時に読む群 in p_レコード群.Chunk(C_同時に読むファイル数))
            {
                _ = Parallel.For(0, l_同時に読む群.Length, f =>
                {
                    var (l_読む, l_品質下限) = l_同時に読む群[f];
                    ReadPipeline.V_実行(l_1本あたり, p_スレッド数 * 64, l_読む(), (l_レコード, l_ワーカー番号) => l_分け手群[(f * l_1本あたり) + l_ワーカー番号].V_分ける(l_レコード.A_配列, l_レコード.A_クオリティ, l_品質下限));
                });
            }

            return l_分け手群;
        }

        /// <summary>
        /// 置いたリードの k-mer を、片の k-mer と覆う本数にして、束に分けて溜める
        /// </summary>
        /// <param name="p_置いたリード"></param>
        /// <param name="p_k長"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_組番号">溜める組</param>
        /// <param name="p_スレッド数"></param>
        /// <returns>重みを付けた並びを溜めた、ワーカーごとの部品</returns>
        private static List<SuperKmerSplitter> Get_重み付きの分け手群(置いたリード p_置いたリード, int p_k長, int p_組の数, int p_組番号, int p_スレッド数)
        {
            List<SuperKmerSplitter> l_分け手群 = [];
            _ = Parallel.For(0, p_置いたリード.A_片群.Count, new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, () => new SuperKmerSplitter(p_k長, p_組の数, p_組番号), (l_片番号, _, l_分け手) =>
            {
                if (p_置いたリード.Get_本数列(l_片番号, p_k長) is { } l_本数列)
                {
                    l_分け手.V_分ける_重み付き(p_置いたリード.A_片群[l_片番号], l_本数列);
                }

                return l_分け手;
            }, l_分け手 =>
            {
                lock (l_分け手群)
                {
                    l_分け手群.Add(l_分け手);
                }
            });
            return l_分け手群;
        }

        /// <summary>
        /// 塊に溜めた k-mer の延べ数
        /// </summary>
        /// <param name="p_塊"></param>
        /// <param name="p_Is重み付き">並びのあとに k-mer ごとの重みが付いているか</param>
        /// <param name="p_k長"></param>
        /// <returns></returns>
        private static long Get_kmerの延べ数(束の塊 p_塊, bool p_Is重み付き, int p_k長)
        {
            var l_残り = p_塊.A_バイト列.AsSpan(p_塊.A_開始, p_塊.A_長さ);
            var l_延べ数 = 0L;
            while (l_残り.Length > 0)
            {
                var l_塩基数 = BinaryPrimitives.ReadUInt16LittleEndian(l_残り);
                var l_kmer数 = l_塩基数 - p_k長 + 1;
                l_延べ数 += l_kmer数;
                l_残り = l_残り[(SuperKmerSplitter.C_塩基数のバイト数 + ((l_塩基数 + 3) >> 2) + (p_Is重み付き ? l_kmer数 * SuperKmerSplitter.C_重みのバイト数 : 0))..];
            }

            return l_延べ数;
        }

        /// <summary>
        /// 束を分けて数えるとき、その k-mer を数える回か (同じ k-mer はいつも同じ回に入る)
        /// </summary>
        /// <param name="p_ハッシュ">k-mer のハッシュ</param>
        /// <param name="p_分け数">束を分けて数える回数</param>
        /// <param name="p_分け番号">今の回の番号</param>
        /// <returns></returns>
        private static bool Is数える回(ulong p_ハッシュ, int p_分け数, int p_分け番号)
        {
            return p_分け数 == 1 || (int)Math.BigMul(p_ハッシュ, (ulong)p_分け数, out _) == p_分け番号;
        }

        /// <summary>
        /// 塊の並びから k-mer の正規形を取り出し、表で数える (k &lt;= 128)
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_塊"></param>
        /// <param name="p_Is重み付き">並びのあとに k-mer ごとの重みが付いているか</param>
        /// <param name="p_k長"></param>
        /// <param name="p_分け数">束を分けて数える回数</param>
        /// <param name="p_分け番号">今の回の番号</param>
        /// <param name="p_表"></param>
        /// <param name="p_並び">並びを読む作業域</param>
        private static void V_数える_塊<T>(束の塊 p_塊, bool p_Is重み付き, int p_k長, int p_分け数, int p_分け番号, 束の表<T> p_表, 束の並び p_並び)
            where T : unmanaged, I束の鍵<T>
        {
            var l_先頭のマスク = p_k長 < 32 ? ulong.MaxValue << (64 - (2 * p_k長)) : ulong.MaxValue;
            for (var l_残り = p_塊.A_バイト列.AsSpan(p_塊.A_開始, p_塊.A_長さ); l_残り.Length > 0;)
            {
                l_残り = l_残り[p_並び.Get_読んだバイト数(l_残り, p_k長, p_Is重み付き)..];
                ReadOnlySpan<ulong> l_順 = p_並び.A_順;
                ReadOnlySpan<ulong> l_逆 = p_並び.A_逆;
                for (var l_番号 = 0; l_番号 < p_並び.A_kmer数; l_番号++)
                {
                    var l_逆の番号 = p_並び.A_kmer数 - 1 - l_番号;
                    var l_順の先頭 = 詰めた塩基.Get_32塩基(l_順, l_番号) & l_先頭のマスク;
                    var l_逆の先頭 = 詰めた塩基.Get_32塩基(l_逆, l_逆の番号) & l_先頭のマスク;
                    var l_鍵 = l_順の先頭 < l_逆の先頭 || (l_順の先頭 == l_逆の先頭 && Is順が小さい(l_順, l_番号, l_逆, l_逆の番号, p_k長))
                        ? T.Get_鍵(l_順, l_番号, l_順の先頭, p_k長)
                        : T.Get_鍵(l_逆, l_逆の番号, l_逆の先頭, p_k長);
                    var l_ハッシュ = l_鍵.Get_ハッシュ();
                    if (Is数える回(l_ハッシュ, p_分け数, p_分け番号))
                    {
                        p_表.V_数える(l_鍵, l_ハッシュ, p_Is重み付き ? p_並び.A_重み群[l_番号] : 1U);
                    }
                }
            }
        }

        /// <summary>
        /// 塊の並びから k-mer の正規形を取り出し、表で数える (k &gt; 128)
        /// </summary>
        /// <param name="p_塊"></param>
        /// <param name="p_Is重み付き">並びのあとに k-mer ごとの重みが付いているか</param>
        /// <param name="p_k長"></param>
        /// <param name="p_分け数">束を分けて数える回数</param>
        /// <param name="p_分け番号">今の回の番号</param>
        /// <param name="p_表"></param>
        /// <param name="p_並び">並びを読む作業域</param>
        private static void V_数える_塊_大(束の塊 p_塊, bool p_Is重み付き, int p_k長, int p_分け数, int p_分け番号, 束の表_大 p_表, 束の並び p_並び)
        {
            Span<ulong> l_鍵 = stackalloc ulong[(p_k長 + 31) / 32];
            var l_末尾のマスク = ulong.MaxValue << ((32 * l_鍵.Length * 2) - (2 * p_k長));
            for (var l_残り = p_塊.A_バイト列.AsSpan(p_塊.A_開始, p_塊.A_長さ); l_残り.Length > 0;)
            {
                l_残り = l_残り[p_並び.Get_読んだバイト数(l_残り, p_k長, p_Is重み付き)..];
                for (var l_番号 = 0; l_番号 < p_並び.A_kmer数; l_番号++)
                {
                    var l_逆の番号 = p_並び.A_kmer数 - 1 - l_番号;
                    var l_Is順 = Is順が小さい(p_並び.A_順, l_番号, p_並び.A_逆, l_逆の番号, p_k長);
                    ReadOnlySpan<ulong> l_向き = l_Is順 ? p_並び.A_順 : p_並び.A_逆;
                    for (var l_語番号 = 0; l_語番号 < l_鍵.Length; l_語番号++)
                    {
                        l_鍵[l_語番号] = 詰めた塩基.Get_32塩基(l_向き, (l_Is順 ? l_番号 : l_逆の番号) + (32 * l_語番号));
                    }

                    l_鍵[^1] &= l_末尾のマスク;
                    var l_ハッシュ = 束の表_大.Get_ハッシュ(l_鍵);
                    if (Is数える回(l_ハッシュ, p_分け数, p_分け番号))
                    {
                        p_表.V_数える(l_鍵, l_ハッシュ, p_Is重み付き ? p_並び.A_重み群[l_番号] : 1U);
                    }
                }
            }
        }

        /// <summary>
        /// k-mer が逆相補より塩基の並びの順で小さいか
        /// </summary>
        /// <param name="p_順"></param>
        /// <param name="p_順の位置">k-mer の最初の塩基</param>
        /// <param name="p_逆"></param>
        /// <param name="p_逆の位置">逆相補の最初の塩基</param>
        /// <param name="p_k長"></param>
        /// <returns>同じなら true</returns>
        private static bool Is順が小さい(ReadOnlySpan<ulong> p_順, int p_順の位置, ReadOnlySpan<ulong> p_逆, int p_逆の位置, int p_k長)
        {
            for (var l_位置 = 0; l_位置 < p_k長; l_位置 += 32)
            {
                var l_ずらし = Math.Max(0, 64 - (2 * (p_k長 - l_位置)));
                var l_順 = 詰めた塩基.Get_32塩基(p_順, p_順の位置 + l_位置) >> l_ずらし;
                var l_逆 = 詰めた塩基.Get_32塩基(p_逆, p_逆の位置 + l_位置) >> l_ずらし;
                if (l_順 != l_逆)
                {
                    return l_順 < l_逆;
                }
            }

            return true;
        }

        /// <summary>
        /// 語の並びの k-mer を、先頭の塩基が上に来るバイト列に書く
        /// </summary>
        /// <param name="p_語群"></param>
        /// <param name="p_書く先">k を 4 で割って切り上げた長さ</param>
        private static void V_書く_語群(ReadOnlySpan<ulong> p_語群, Span<byte> p_書く先)
        {
            for (var l_位置 = 0; l_位置 < p_書く先.Length; l_位置++)
            {
                p_書く先[l_位置] = (byte)(p_語群[l_位置 >> 3] >> (56 - ((l_位置 & 7) << 3)));
            }
        }

        /// <summary>
        /// 並べて置いた鍵を小さい順にしたときの番号を返す (先頭の 8 バイトで並べてから、同じ所だけを残りのバイトで並べる)
        /// </summary>
        /// <param name="p_鍵群">どれも違う鍵の並び (1 件は 8 バイト以上)</param>
        /// <param name="p_鍵のバイト数">1 件のバイト数</param>
        /// <returns>小さい順の番号</returns>
        internal static int[] Get_鍵の順(byte[] p_鍵群, int p_鍵のバイト数)
        {
            var l_先頭群 = new ulong[p_鍵群.Length / p_鍵のバイト数];
            var l_順 = new int[l_先頭群.Length];
            for (var l_番号 = 0; l_番号 < l_先頭群.Length; l_番号++)
            {
                l_先頭群[l_番号] = BinaryPrimitives.ReadUInt64BigEndian(p_鍵群.AsSpan(l_番号 * p_鍵のバイト数));
                l_順[l_番号] = l_番号;
            }

            Array.Sort(l_先頭群, l_順);
            for (var l_開始 = 0; l_開始 < l_先頭群.Length;)
            {
                var l_終わり = l_開始 + 1;
                while (l_終わり < l_先頭群.Length && l_先頭群[l_終わり] == l_先頭群[l_開始])
                {
                    l_終わり++;
                }

                if (l_終わり - l_開始 > 1)
                {
                    l_順.AsSpan(l_開始, l_終わり - l_開始).Sort((x, y) => p_鍵群.AsSpan(x * p_鍵のバイト数, p_鍵のバイト数).SequenceCompareTo(p_鍵群.AsSpan(y * p_鍵のバイト数, p_鍵のバイト数)));
                }

                l_開始 = l_終わり;
            }

            return l_順;
        }

        /// <summary>
        /// ワーカーごとの控えを、シャードごとに繋いだ配列にし、元の控えを空にする
        /// </summary>
        /// <typeparam name="T"></typeparam>
        /// <param name="p_控え群"></param>
        /// <returns></returns>
        private static T[] Get_繋いだ配列<T>(IEnumerable<List<T>> p_控え群)
        {
            var l_控え群 = p_控え群.ToArray();
            var l_配列 = new T[l_控え群.Sum(static x => x.Count)];
            var l_書いた数 = 0;
            foreach (var l_控え in l_控え群)
            {
                l_控え.CopyTo(l_配列, l_書いた数);
                l_書いた数 += l_控え.Count;
                l_控え.Clear();
                l_控え.TrimExcess();
            }

            return l_配列;
        }

        /// <summary>
        /// 1 回しか出ない k-mer を残さないなら、数だけを控えに足す
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_回数">k-mer の出現回数</param>
        /// <param name="p_Is1回も残す"></param>
        /// <param name="p_控え"></param>
        /// <returns>残さないなら true</returns>
        private static bool Is残さない<T>(uint p_回数, bool p_Is1回も残す, 束の数えの控え<T> p_控え)
        {
            if (p_回数 != 1U || p_Is1回も残す)
            {
                return false;
            }

            p_控え.A_残さなかった数++;
            return true;
        }

        /// <summary>
        /// シャードごとの件と度数分布を並列に作る (度数分布の並びは、シャードの順、鍵の順に出現回数を見ていったときの順で、ワーカーの割り振りに依らない)
        /// </summary>
        /// <typeparam name="T">k-mer の鍵</typeparam>
        /// <param name="p_控え群"></param>
        /// <param name="p_組の数"></param>
        /// <param name="p_Is度数だけ"></param>
        /// <param name="p_スレッド数"></param>
        /// <param name="p_並べた件">シャード番号から、控えの k-mer を鍵の順に並べたときの出現回数と、その件を書く処理を返す処理</param>
        /// <returns></returns>
        private static 数えた結果 Get_まとめた結果<T>(List<束の数えの控え<T>> p_控え群, int p_組の数, bool p_Is度数だけ, int p_スレッド数, Func<int, (uint[] A_回数群, Func<統合済みの件> A_書く)> p_並べた件)
        {
            var l_件群 = new 統合済みの件[TrustedKmerIndex.C_シャード数];
            var l_シャード別 = new (long[] A_配列, Dictionary<ulong, long> A_大きい回数)[l_件群.Length];
            _ = Parallel.For(0, l_件群.Length, new ParallelOptions { MaxDegreeOfParallelism = p_スレッド数 }, s =>
            {
                var (l_回数群, l_書く) = p_並べた件(s);
                l_シャード別[s] = (new long[TrustedKmerIndex.C_配列で数える出現回数の上限], []);
                foreach (var l_控え in p_控え群)
                {
                    l_控え.V_足し込む_度数(s, l_シャード別[s].A_配列);
                }

                foreach (var l_回数 in l_回数群)
                {
                    TrustedKmerIndex.V_加算_ヒストグラム(l_シャード別[s].A_配列, l_シャード別[s].A_大きい回数, l_回数);
                }

                if (!p_Is度数だけ)
                {
                    l_件群[s] = l_書く();
                }
            });
            var l_残さなかった数 = p_控え群.Sum(static x => x.A_残さなかった数);
            l_シャード別[0].A_配列[1] += l_残さなかった数;
            return new 数えた結果(p_Is度数だけ ? null : l_件群, TrustedKmerIndex.Get_合算ヒストグラム(l_シャード別), l_残さなかった数, p_組の数);
        }

        #endregion
    }
}
