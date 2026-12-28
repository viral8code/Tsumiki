using System.Collections.Concurrent;
using System.Runtime.InteropServices;
using System.Text;
using Tsumiki.Utilities;

namespace Tsumiki.IO
{
    /// <summary>
    /// FASTQ の ID と塩基列を詰めた控えを作り、2 回目からは FASTQ を読まずに返す
    /// </summary>
    internal static class 塩基列控え
    {
        #region 定数

        /// <summary>
        /// 項目 塩基列の控えが途中で切れている
        /// </summary>
        private const string C_項目_塩基列の控えが途中で切れている = "塩基列の控えが途中で切れている";

        /// <summary>
        /// 控えの拡張子
        /// </summary>
        private const string C_控えの拡張子 = ".bases";

        /// <summary>
        /// 1 バイトに詰める塩基数
        /// </summary>
        private const int C_バイトあたりの塩基数 = 4;

        /// <summary>
        /// 読み書きのバッファの大きさ
        /// </summary>
        private const int C_バッファの大きさ = 1 << 20;

        /// <summary>
        /// 詰めたバイト列をスタックに置く大きさの上限
        /// </summary>
        private const int C_スタックに置くバイト数の上限 = 1024;

        /// <summary>
        /// 詰めずにそのまま書いた記録の目印 (長さの最下位ビット)
        /// </summary>
        private const ulong C_そのままの目印 = 1UL;

        /// <summary>
        /// 詰めた塩基の並び (2 bit の値の順)
        /// </summary>
        private const string C_塩基の並び = "ACGT";

        /// <summary>
        /// 品質の文字を 1 つも見ていないときの最小値 (どの文字より大きい)
        /// </summary>
        private const int C_品質を見ていない最小値 = char.MaxValue + 1;

        /// <summary>
        /// パスの大文字小文字を区別するかは OS で違う
        /// </summary>
        private static readonly StringComparer C_パスの比較 = OperatingSystem.IsWindows() ? StringComparer.OrdinalIgnoreCase : StringComparer.Ordinal;

        /// <summary>
        /// 詰めた 1 バイトを、並べて置いた 4 文字に戻す表
        /// </summary>
        private static readonly ulong[] C_展開表 = Get_展開表();

        #endregion

        #region 内部変数

        /// <summary>
        /// 元のパスごとの、作り終えた控えの場所と、作ったときの元ファイルの版と、品質の文字の最小値
        /// </summary>
        private static readonly ConcurrentDictionary<string, (string A_控えパス, (long A_長さ, DateTime A_更新時刻) A_版, int A_最小品質)> _控え群 = new(C_パスの比較);

        /// <summary>
        /// 控えを作っている途中の元のパス
        /// </summary>
        private static readonly ConcurrentDictionary<string, byte> _作成中 = new(C_パスの比較);

        /// <summary>
        /// 控えの名前に振る通し番号
        /// </summary>
        private static int _通し番号;

        #endregion

        #region プロパティ

        /// <summary>
        /// 控えを置くディレクトリ、null なら控えを作らない
        /// </summary>
        public static string? A_置き場所 { get; set; }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// FASTQ の塩基列を先頭から順に返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <returns>塩基列の並び</returns>
        public static IEnumerable<string> Get_塩基列(string p_パス)
        {
            return Get_記録列(p_パス, false).Select(static x => x.A_配列);
        }

        /// <summary>
        /// FASTQ の ID と塩基列を先頭から順に返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <returns>ID (FASTQ の見出しの行) と塩基列の並び</returns>
        public static IEnumerable<(string A_ID, string A_配列)> Get_ID付き塩基列(string p_パス)
        {
            return Get_記録列(p_パス, true);
        }

        /// <summary>
        /// 作り終えた控えがあり、品質の文字がどれも下限以上のときだけ、控えから塩基列を返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <param name="p_品質下限">品質の文字の下限 (これより小さい文字の塩基を N にする読み手の下限)</param>
        /// <returns>控えの塩基列の並び、控えが無いか下限より小さい品質の文字があれば null</returns>
        public static IEnumerable<string>? Get_品質の下限を満たす控えの塩基列(string p_パス, int p_品質下限)
        {
            return A_置き場所 is not null && _控え群.TryGetValue(Path.GetFullPath(p_パス), out var l_控え) && l_控え.A_版 == Get_版(p_パス) && l_控え.A_最小品質 >= p_品質下限
                ? Get_控えの記録列(l_控え.A_控えパス, false).Select(static x => x.A_配列)
                : null;
        }

        /// <summary>
        /// 塩基列だけの控えを新しく書く (元のファイルとは結び付かないので、使い終えたら呼び手が消す)
        /// </summary>
        /// <param name="p_配列群">書く塩基列の並び</param>
        /// <returns>控えのパス</returns>
        public static string Get_書いた控え(IEnumerable<string> p_配列群)
        {
            var l_控えパス = Path.Combine(A_置き場所!, $"{Interlocked.Increment(ref _通し番号)}{C_控えの拡張子}");
            using var l_書き込み = new BufferedStream(中間データ置き場.Get_書込ストリーム(l_控えパス), C_バッファの大きさ);
            foreach (var l_配列 in p_配列群)
            {
                V_書込_1本(l_書き込み, string.Empty, l_配列);
            }

            return l_控えパス;
        }

        /// <summary>
        /// 控えの場所を指定して、塩基列を順に返す
        /// </summary>
        /// <param name="p_控えパス">Get_書いた控え が返したパス</param>
        /// <returns>塩基列の並び</returns>
        public static IEnumerable<string> Get_控えの塩基列(string p_控えパス)
        {
            return Get_控えの記録列(p_控えパス, false).Select(static x => x.A_配列);
        }

        /// <summary>
        /// 元のファイルが書き換わる・消えるときに、その控えを捨てる
        /// </summary>
        /// <param name="p_パス">元のパス</param>
        public static void V_無効化(string p_パス)
        {
            if (!_控え群.IsEmpty && _控え群.TryRemove(Path.GetFullPath(p_パス), out var l_控え))
            {
                中間データ置き場.V_削除(l_控え.A_控えパス);
            }
        }

        /// <summary>
        /// すべての控えを捨てる
        /// </summary>
        public static void V_全消去()
        {
            foreach (var l_キー in _控え群.Keys)
            {
                V_無効化(l_キー);
            }
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 作り終えた控えがあるか
        /// </summary>
        /// <param name="p_パス">元のパス</param>
        /// <returns></returns>
        public static bool Has控え(string p_パス)
        {
            return _控え群.ContainsKey(Path.GetFullPath(p_パス));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 控えがあれば控えから、無ければ FASTQ を読みながら控えを作って、ID と塩基列を返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <param name="p_IsIDも">控えから ID も読むか (読まなければ ID は空文字)</param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID, string A_配列)> Get_記録列(string p_パス, bool p_IsIDも)
        {
            if (A_置き場所 is null)
            {
                return Get_FASTQの記録列(p_パス);
            }

            var l_キー = Path.GetFullPath(p_パス);
            if (_控え群.TryGetValue(l_キー, out var l_控え))
            {
                if (l_控え.A_版 == Get_版(p_パス))
                {
                    return Get_控えの記録列(l_控え.A_控えパス, p_IsIDも);
                }

                V_無効化(p_パス);
            }

            return _作成中.TryAdd(l_キー, 0) ? Get_控えながらの記録列(p_パス, l_キー) : Get_FASTQの記録列(p_パス);
        }

        /// <summary>
        /// FASTQ を読んで ID と塩基列を返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID, string A_配列)> Get_FASTQの記録列(string p_パス)
        {
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                var (l_ID, l_配列, _) = l_読み込み.Get_次のレコード();
                yield return (l_ID, l_配列);
            }
        }

        /// <summary>
        /// FASTQ を読んで ID と塩基列を返しながら控えを書き、最後まで読めたら品質の文字の最小値と一緒に控えを登録する
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <param name="p_キー">控え群のキー</param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID, string A_配列)> Get_控えながらの記録列(string p_パス, string p_キー)
        {
            var l_版 = Get_版(p_パス);
            var l_控えパス = Path.Combine(A_置き場所!, $"{Interlocked.Increment(ref _通し番号)}{C_控えの拡張子}");
            var l_最小品質 = C_品質を見ていない最小値;
            var l_Is完了 = false;
            try
            {
                if (!中間データ置き場.A_Is有効)
                {
                    _ = Directory.CreateDirectory(A_置き場所!);
                }

                using (var l_書き込み = new BufferedStream(中間データ置き場.Get_書込ストリーム(l_控えパス), C_バッファの大きさ))
                using (var l_読み込み = new FastqReader(p_パス))
                {
                    while (l_読み込み.Has続き())
                    {
                        var (l_ID, l_配列, l_クオリティ) = l_読み込み.Get_次のレコード();
                        l_最小品質 = Get_最小値(l_クオリティ, l_最小品質);
                        V_書込_1本(l_書き込み, l_ID, l_配列);
                        yield return (l_ID, l_配列);
                    }
                }

                l_Is完了 = true;
            }
            finally
            {
                if (l_Is完了 && Get_版(p_パス) == l_版)
                {
                    _控え群[p_キー] = (l_控えパス, l_版, l_最小品質);
                }
                else
                {
                    中間データ置き場.V_削除(l_控えパス);
                }

                _ = _作成中.TryRemove(p_キー, out _);
            }
        }

        /// <summary>
        /// 控えから ID と塩基列を返す
        /// </summary>
        /// <param name="p_控えパス">控えのパス</param>
        /// <param name="p_IsIDも">ID も文字列に戻すか (戻さなければ空文字)</param>
        /// <returns></returns>
        private static IEnumerable<(string A_ID, string A_配列)> Get_控えの記録列(string p_控えパス, bool p_IsIDも)
        {
            using var l_読み込み = new BufferedStream(中間データ置き場.Get_読込ストリーム(p_控えパス), C_バッファの大きさ);
            var l_バッファ = new byte[256];
            while (Get_可変長整数(l_読み込み) is { } l_ID長)
            {
                var l_IDバイト数 = (int)l_ID長;
                if (l_バッファ.Length < l_IDバイト数)
                {
                    l_バッファ = new byte[l_IDバイト数];
                }

                l_読み込み.ReadExactly(l_バッファ, 0, l_IDバイト数);
                var l_ID = p_IsIDも ? Encoding.UTF8.GetString(l_バッファ, 0, l_IDバイト数) : string.Empty;
                var l_頭 = Get_可変長整数(l_読み込み) ?? throw new InvalidDataException(C_項目_塩基列の控えが途中で切れている);
                var l_長さ = (int)(l_頭 >> 1);
                var l_Isそのまま = (l_頭 & C_そのままの目印) != 0UL;
                var l_バイト数 = l_Isそのまま ? l_長さ : (l_長さ + C_バイトあたりの塩基数 - 1) / C_バイトあたりの塩基数;
                if (l_バッファ.Length < l_バイト数)
                {
                    l_バッファ = new byte[l_バイト数];
                }

                l_読み込み.ReadExactly(l_バッファ, 0, l_バイト数);
                yield return (l_ID, l_Isそのまま ? Encoding.UTF8.GetString(l_バッファ, 0, l_バイト数) : Get_展開済み(l_バッファ, l_長さ));
            }
        }

        /// <summary>
        /// 品質の文字列の最小の文字と、今までの最小値の小さい方
        /// </summary>
        /// <param name="p_クオリティ">品質の文字列</param>
        /// <param name="p_今の最小値">今までの最小値</param>
        /// <returns></returns>
        private static int Get_最小値(ReadOnlySpan<char> p_クオリティ, int p_今の最小値)
        {
            while (p_今の最小値 > 0 && p_クオリティ.IndexOfAnyInRange('\0', (char)(p_今の最小値 - 1)) is var l_位置 and >= 0)
            {
                p_今の最小値 = p_クオリティ[l_位置];
                p_クオリティ = p_クオリティ[(l_位置 + 1)..];
            }

            return p_今の最小値;
        }

        /// <summary>
        /// 1 本の ID と塩基列を控えに書く
        /// </summary>
        /// <param name="p_書き込み">書き込み先</param>
        /// <param name="p_ID">ID</param>
        /// <param name="p_配列">塩基列</param>
        private static void V_書込_1本(Stream p_書き込み, string p_ID, string p_配列)
        {
            var l_IDバイト列 = Encoding.UTF8.GetBytes(p_ID);
            V_書込_可変長整数(p_書き込み, (ulong)l_IDバイト列.Length);
            p_書き込み.Write(l_IDバイト列);
            if (!Is詰められる(p_配列))
            {
                var l_バイト列 = Encoding.UTF8.GetBytes(p_配列);
                V_書込_可変長整数(p_書き込み, ((ulong)l_バイト列.Length << 1) | C_そのままの目印);
                p_書き込み.Write(l_バイト列);
                return;
            }

            V_書込_可変長整数(p_書き込み, (ulong)p_配列.Length << 1);
            var l_バイト数 = (p_配列.Length + C_バイトあたりの塩基数 - 1) / C_バイトあたりの塩基数;
            var l_詰め = l_バイト数 <= C_スタックに置くバイト数の上限 ? stackalloc byte[l_バイト数] : new byte[l_バイト数];
            l_詰め.Clear();
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_ずらし = 2 * (C_バイトあたりの塩基数 - 1 - (l_配列の位置 % C_バイトあたりの塩基数));
                l_詰め[l_配列の位置 / C_バイトあたりの塩基数] |= (byte)(Get_2bit値(p_配列[l_配列の位置]) << l_ずらし);
            }

            p_書き込み.Write(l_詰め);
        }

        /// <summary>
        /// 大文字の ACGT だけでできているか
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <returns></returns>
        private static bool Is詰められる(string p_配列)
        {
            return !p_配列.AsSpan().ContainsAnyExcept(C_塩基の並び);
        }

        /// <summary>
        /// 塩基 1 文字の 2 bit の値
        /// </summary>
        /// <param name="p_塩基">A・C・G・T のどれか</param>
        /// <returns></returns>
        private static int Get_2bit値(char p_塩基)
        {
            return p_塩基 switch
            {
                'A' => 0,
                'C' => 1,
                'G' => 2,
                _ => 3,
            };
        }

        /// <summary>
        /// 詰めたバイト列を塩基列に戻す
        /// </summary>
        /// <param name="p_詰め">詰めたバイト列</param>
        /// <param name="p_長さ">塩基数</param>
        /// <returns></returns>
        private static string Get_展開済み(byte[] p_詰め, int p_長さ)
        {
            return string.Create(p_長さ, p_詰め, static (l_文字列, l_詰め) =>
            {
                var l_四文字群 = MemoryMarshal.Cast<char, ulong>(l_文字列);
                for (var l_四文字の番号 = 0; l_四文字の番号 < l_四文字群.Length; l_四文字の番号++)
                {
                    l_四文字群[l_四文字の番号] = C_展開表[l_詰め[l_四文字の番号]];
                }

                var l_端数 = l_文字列[(l_四文字群.Length * C_バイトあたりの塩基数)..];
                if (l_端数.Length > 0)
                {
                    MemoryMarshal.Cast<ulong, char>(C_展開表.AsSpan(l_詰め[l_四文字群.Length], 1))[..l_端数.Length].CopyTo(l_端数);
                }
            });
        }

        /// <summary>
        /// 1 バイトの 256 通りそれぞれを 4 文字に戻した表
        /// </summary>
        /// <returns></returns>
        private static ulong[] Get_展開表()
        {
            var l_表 = new char[256 * C_バイトあたりの塩基数];
            for (var l_値 = 0; l_値 < 256; l_値++)
            {
                for (var l_バイトあたりの塩基 = 0; l_バイトあたりの塩基 < C_バイトあたりの塩基数; l_バイトあたりの塩基++)
                {
                    l_表[(l_値 * C_バイトあたりの塩基数) + l_バイトあたりの塩基] = C_塩基の並び[(l_値 >> (2 * (C_バイトあたりの塩基数 - 1 - l_バイトあたりの塩基))) & 3];
                }
            }

            return MemoryMarshal.Cast<char, ulong>(l_表.AsSpan()).ToArray();
        }

        /// <summary>
        /// 可変長の整数を書く
        /// </summary>
        /// <param name="p_書き込み">書き込み先</param>
        /// <param name="p_値">値</param>
        private static void V_書込_可変長整数(Stream p_書き込み, ulong p_値)
        {
            while (p_値 >= 0x80UL)
            {
                p_書き込み.WriteByte((byte)(p_値 | 0x80UL));
                p_値 >>= 7;
            }

            p_書き込み.WriteByte((byte)p_値);
        }

        /// <summary>
        /// 可変長の整数を読む
        /// </summary>
        /// <param name="p_読み込み">読み込み元</param>
        /// <returns>読んだ値、末尾に達していれば null</returns>
        private static ulong? Get_可変長整数(Stream p_読み込み)
        {
            var l_値 = 0UL;
            for (var l_ずらし = 0; ; l_ずらし += 7)
            {
                var l_バイト = p_読み込み.ReadByte();
                if (l_バイト < 0)
                {
                    return l_ずらし == 0 ? null : throw new InvalidDataException(C_項目_塩基列の控えが途中で切れている);
                }

                l_値 |= (ulong)(l_バイト & 0x7F) << l_ずらし;
                if (l_バイト < 0x80)
                {
                    return l_値;
                }
            }
        }

        /// <summary>
        /// 元ファイルの版 (ディスクに無ければ固定値)
        /// </summary>
        /// <param name="p_パス">元のパス</param>
        /// <returns></returns>
        private static (long A_長さ, DateTime A_更新時刻) Get_版(string p_パス)
        {
            var l_情報 = new FileInfo(p_パス);
            return l_情報.Exists ? (l_情報.Length, l_情報.LastWriteTimeUtc) : (-1L, default);
        }

        #endregion
    }
}
