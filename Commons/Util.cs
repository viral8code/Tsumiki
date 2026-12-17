using System.Globalization;

namespace Tsumiki.Commons
{
    /// <summary>
    /// 塩基の変換など、どこからでも使う小さな処理
    /// </summary>
    internal class Util
    {
        #region 定数

        /// <summary>
        /// メモリサイズの単位 G
        /// </summary>
        private const string C_メモリ単位_G = "G";

        /// <summary>
        /// メモリサイズの単位 T
        /// </summary>
        private const string C_メモリ単位_T = "T";

        /// <summary>
        /// メモリサイズ未指定メッセージ
        /// </summary>
        private const string C_メモリサイズ未指定メッセージ = "Memory size must not be empty (e.g. 2G, 512M, 1024)";

        /// <summary>
        /// メモリサイズの単位 K
        /// </summary>
        private const string C_メモリ単位_K = "K";

        /// <summary>
        /// メモリサイズの単位 M
        /// </summary>
        private const string C_メモリ単位_M = "M";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// Tsumiki の版 (csproj の Version の先頭 3 つ)
        /// </summary>
        /// <returns>版</returns>
        public static string Get_バージョン()
        {
            return typeof(Util).Assembly.GetName().Version?.ToString(3) ?? string.Empty;
        }

        /// <summary>
        /// 塩基 ID の相補を返す
        /// </summary>
        /// <param name="p_塩基ID">元の塩基 ID</param>
        /// <returns>相補の塩基 ID、塩基でなければそのまま</returns>
        public static byte Get_相補塩基ID(byte p_塩基ID)
        {
            return p_塩基ID switch
            {
                Consts.塩基ID.A => Consts.塩基ID.T,
                Consts.塩基ID.C => Consts.塩基ID.G,
                Consts.塩基ID.G => Consts.塩基ID.C,
                Consts.塩基ID.T => Consts.塩基ID.A,
                _ => p_塩基ID,
            };
        }

        /// <summary>
        /// 塩基文字の相補を返す
        /// </summary>
        /// <param name="p_塩基">元の塩基文字</param>
        /// <returns>相補の塩基文字、塩基でなければそのまま</returns>
        public static char Get_相補塩基(char p_塩基)
        {
            return p_塩基 switch
            {
                Consts.塩基コード.A => Consts.塩基コード.T,
                Consts.塩基コード.C => Consts.塩基コード.G,
                Consts.塩基コード.G => Consts.塩基コード.C,
                Consts.塩基コード.T => Consts.塩基コード.A,
                Consts.塩基コード.R => Consts.塩基コード.Y,
                Consts.塩基コード.Y => Consts.塩基コード.R,
                Consts.塩基コード.K => Consts.塩基コード.M,
                Consts.塩基コード.M => Consts.塩基コード.K,
                Consts.塩基コード.B => Consts.塩基コード.V,
                Consts.塩基コード.V => Consts.塩基コード.B,
                Consts.塩基コード.D => Consts.塩基コード.H,
                Consts.塩基コード.H => Consts.塩基コード.D,
                var l_文字 => l_文字,
            };
        }

        /// <summary>
        /// 環状配列の開始位置を、辞書式順序で最小になる回転へ正規化する (Booth のアルゴリズム、O (n) )
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        public static string Get_最小回転(string p_配列)
        {
            if (p_配列.Length <= 1)
            {
                return p_配列;
            }

            var l_開始位置 = Get_最小回転開始位置(p_配列);
            return l_開始位置 == 0 ? p_配列 : p_配列[l_開始位置..] + p_配列[..l_開始位置];
        }

        /// <summary>
        /// 曖昧塩基が混入しうる文字列向けの逆相補
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        public static string V_逆相補_曖昧塩基あり(string p_配列)
        {
            var l_結果 = new char[p_配列.Length];
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                l_結果[p_配列.Length - 1 - l_配列の位置] = Get_相補塩基(p_配列[l_配列の位置]);
            }

            return new string(l_結果);
        }

        /// <summary>
        /// 塩基文字が曖昧 (A/C/G/T のいずれでもない IUPAC コード) かどうか
        /// </summary>
        /// <param name="p_塩基文字"></param>
        /// <returns></returns>
        public static bool Is曖昧塩基(char p_塩基文字)
        {
            return p_塩基文字 switch
            {
                Consts.塩基コード.A or Consts.塩基コード.C or Consts.塩基コード.G or Consts.塩基コード.T => false,
                Consts.塩基コード.M or Consts.塩基コード.V or Consts.塩基コード.N or Consts.塩基コード.H or Consts.塩基コード.R or Consts.塩基コード.D or Consts.塩基コード.W or Consts.塩基コード.S or Consts.塩基コード.B or Consts.塩基コード.Y or Consts.塩基コード.K or Consts.未確認の繋ぎ目 => true,
                _ => throw new ArgumentException($"{p_塩基文字} is not nucleotide base code"),
            };
        }

        /// <summary>
        /// k-mer カウント時のメモリ予算の既定値 (GC のヒープの上限の割合で割り戻したメモリから求める)
        /// </summary>
        /// <returns>メモリ予算 (バイト)</returns>
        public static long Get_既定のメモリ予算()
        {
            var l_上限の割合 = GC.GetConfigurationVariables().TryGetValue(Consts.GCヒープ上限の割合の設定名, out var l_値) ? Convert.ToInt64(l_値, CultureInfo.InvariantCulture) : 0L;
            return Get_メモリ予算(GC.GetGCMemoryInfo().TotalAvailableMemoryBytes, l_上限の割合);
        }

        /// <summary>
        /// GC のヒープの上限を実行中に設定し直す (AppContext の GCHeapHardLimit を書き、GC.RefreshMemoryLimit で読み直させる)<br/>
        /// 掛かったかは、そのあとの GC で GC が使えるメモリが上限以下になったかで見る
        /// </summary>
        /// <param name="p_バイト数">上限 (バイト)</param>
        /// <returns>上限が掛かれば真</returns>
        public static bool Is成功_適用_ヒープ上限(long p_バイト数)
        {
            try
            {
                AppContext.SetData(Consts.GCヒープ上限の設定名, (ulong)p_バイト数);
                GC.RefreshMemoryLimit();
                GC.Collect();
            }
            catch (InvalidOperationException)
            {
                return false;
            }

            return GC.GetGCMemoryInfo().TotalAvailableMemoryBytes <= p_バイト数;
        }

        /// <summary>
        /// 使えるメモリをヒープの上限の割合で割り戻し、その 1/4 を下限と上限の間に収めたメモリ予算
        /// </summary>
        /// <param name="p_使えるメモリ">GC が使えるメモリ (バイト)</param>
        /// <param name="p_上限の割合">GC のヒープの上限の百分率 (1〜99 以外は割り戻さない)</param>
        /// <returns>メモリ予算 (バイト)</returns>
        public static long Get_メモリ予算(long p_使えるメモリ, long p_上限の割合)
        {
            var l_元のメモリ = p_上限の割合 is > 0L and < Consts.百分率の分母 ? p_使えるメモリ * Consts.百分率の分母 / p_上限の割合 : p_使えるメモリ;
            return Math.Clamp(l_元のメモリ / Consts.メモリ予算の分母, Consts.メモリ予算の下限, Consts.メモリ予算の上限);
        }

        /// <summary>
        /// scaffold のギャップを表す文字 (N か、未確認の繋ぎ目の印) か
        /// </summary>
        /// <param name="p_文字">調べる文字</param>
        /// <returns>ギャップの文字なら true</returns>
        public static bool Isギャップ文字(char p_文字)
        {
            return p_文字 is Consts.塩基コード.N or Consts.未確認の繋ぎ目;
        }

        /// <summary>
        /// 位置から始まるギャップの終わり (未確認の繋ぎ目の印は 1 文字で 1 つ、N は続く限り 1 つ)
        /// </summary>
        /// <param name="p_配列">scaffold 配列</param>
        /// <param name="p_開始">ギャップの文字がある位置</param>
        /// <returns>ギャップの直後の位置</returns>
        public static int Get_ギャップの終わり(string p_配列, int p_開始)
        {
            if (p_配列[p_開始] == Consts.未確認の繋ぎ目)
            {
                return p_開始 + 1;
            }

            var l_位置 = p_開始;
            while (l_位置 < p_配列.Length && p_配列[l_位置] == Consts.塩基コード.N)
            {
                l_位置++;
            }

            return l_位置;
        }

        /// <summary>
        /// 単一の塩基文字を ID に変換する軽量版
        /// </summary>
        /// <param name="p_塩基文字"></param>
        /// <returns></returns>
        public static byte Get_塩基ID(char p_塩基文字)
        {
            return p_塩基文字 switch
            {
                Consts.塩基コード.A => Consts.塩基ID.A,
                Consts.塩基コード.C => Consts.塩基ID.C,
                Consts.塩基コード.G => Consts.塩基ID.G,
                Consts.塩基コード.T => Consts.塩基ID.T,
                _ => Consts.無効な塩基,
            };
        }

        /// <summary>
        /// 塩基 ID を塩基文字へ変換する
        /// </summary>
        /// <param name="p_塩基ID">塩基 ID</param>
        /// <returns>塩基文字</returns>
        public static string V_変換_塩基文字(byte p_塩基ID)
        {
            return Get_塩基文字(p_塩基ID).ToString();
        }

        /// <summary>
        /// 塩基 ID を 1 文字へ変換する
        /// </summary>
        /// <param name="p_塩基ID"></param>
        /// <returns></returns>
        public static char Get_塩基文字(byte p_塩基ID)
        {
            return p_塩基ID switch
            {
                Consts.塩基ID.A => Consts.塩基コード.A,
                Consts.塩基ID.C => Consts.塩基コード.C,
                Consts.塩基ID.G => Consts.塩基コード.G,
                Consts.塩基ID.T => Consts.塩基コード.T,
                _ => Consts.塩基コード.N,
            };
        }

        /// <summary>
        /// リードを位置ごとの塩基候補列へ変換する
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns>位置ごとの塩基候補列</returns>
        public static List<byte[]> V_変換_塩基候補列(string p_リード)
        {
            return [..p_リード.Select<char, byte[]>(x => x switch
            {
                Consts.塩基コード.A => [Consts.塩基ID.A],
                Consts.塩基コード.M => [Consts.塩基ID.A, Consts.塩基ID.C],
                Consts.塩基コード.V => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.G],
                Consts.塩基コード.N => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.H => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.T],
                Consts.塩基コード.R => [Consts.塩基ID.A, Consts.塩基ID.G],
                Consts.塩基コード.D => [Consts.塩基ID.A, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.W => [Consts.塩基ID.A, Consts.塩基ID.T],
                Consts.塩基コード.C => [Consts.塩基ID.C],
                Consts.塩基コード.S => [Consts.塩基ID.C, Consts.塩基ID.G],
                Consts.塩基コード.B => [Consts.塩基ID.C, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.Y => [Consts.塩基ID.C, Consts.塩基ID.T],
                Consts.塩基コード.G => [Consts.塩基ID.G],
                Consts.塩基コード.K => [Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.T => [Consts.塩基ID.T],
                _ => throw new ArgumentException($"{x} is not nucleotide base code")})];
        }

        /// <summary>
        /// ストリームにまだ読める中身があるか
        /// </summary>
        /// <param name="p_ストリーム">読み込み中のストリーム</param>
        /// <returns>続きがあれば true</returns>
        public static bool Has続き(BinaryReader p_ストリーム)
        {
            return p_ストリーム.BaseStream.Position < p_ストリーム.BaseStream.Length;
        }

        /// <summary>
        /// "2G" / "512M" / "2048" のようなサイズ指定をバイト数に変換する
        /// </summary>
        /// <param name="p_表記"></param>
        /// <returns></returns>
        public static long V_変換_メモリサイズ(string p_表記)
        {
            if (string.IsNullOrWhiteSpace(p_表記))
            {
                throw new ArgumentException(C_メモリサイズ未指定メッセージ);
            }

            var l_本体 = p_表記.Trim();
            if (l_本体.Length >= 2 && (l_本体[^1] is 'B' or 'b') && !char.IsDigit(l_本体[^2]))
            {
                l_本体 = l_本体[..^1];
            }

            var l_倍率 = 1_024L * 1_024L;
            switch (l_本体[^1])
            {
                case 'K' or 'k':
                    l_倍率 = 1_024L;
                    l_本体 = l_本体[..^1];
                    break;
                case 'M' or 'm':
                    l_倍率 = 1_024L * 1_024L;
                    l_本体 = l_本体[..^1];
                    break;
                case 'G' or 'g':
                    l_倍率 = 1_024L * 1_024L * 1_024L;
                    l_本体 = l_本体[..^1];
                    break;
                case 'T' or 't':
                    l_倍率 = 1_024L * 1_024L * 1_024L * 1_024L;
                    l_本体 = l_本体[..^1];
                    break;
                default:
                    break;
            }

            if (!double.TryParse(l_本体, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var l_数値) || l_数値 <= 0D)
            {
                throw new ArgumentException($"Could not read '{p_表記}' as a memory size (e.g. 2G, 512M, 1024)");
            }

            var l_バイト数 = (long)(l_数値 * l_倍率);
            return l_バイト数 <= 0L ? throw new ArgumentException($"Memory size '{p_表記}' is too small") : l_バイト数;
        }

        /// <summary>
        /// バイト数を "2 GB" のような読みやすい形に戻す (パラメータ表示用)
        /// </summary>
        /// <param name="p_バイト数"></param>
        /// <returns></returns>
        public static string Get_表示用メモリサイズ(long p_バイト数)
        {
            string[] l_単位 = [string.Empty, C_メモリ単位_K, C_メモリ単位_M, C_メモリ単位_G, C_メモリ単位_T];
            double l_サイズ = p_バイト数;
            var l_単位位置 = 0;
            while (l_サイズ >= 1_024D && l_単位位置 < l_単位.Length - 1)
            {
                l_サイズ /= 1_024D;
                l_単位位置++;
            }

            return $"{l_サイズ:0.#} {l_単位[l_単位位置]}B";
        }

        /// <summary>
        /// FASTQ のリード ID から、ペア判定に使うための「ベース部分」を取り出す
        /// </summary>
        /// <param name="p_ID"></param>
        /// <returns></returns>
        public static string Get_ペア共通ID(string p_ID)
        {
            var l_空白位置 = p_ID.IndexOf(' ');
            if (l_空白位置 >= 0 && l_空白位置 + 1 < p_ID.Length)
            {
                var l_後半 = p_ID[(l_空白位置 + 1)..];
                if (l_後半.Length > 1 && l_後半[1] == ':' && (l_後半[0] == '1' || l_後半[0] == '2'))
                {
                    return p_ID[..l_空白位置];
                }
            }

            return p_ID.Length > 2 && p_ID[^2] == '/' && (p_ID[^1] == '1' || p_ID[^1] == '2') ? p_ID[..^2] : p_ID.Length > 2 && p_ID[^2] == '/' && (p_ID[^1] == 'A' || p_ID[^1] == 'B') ? p_ID[..^2] : p_ID;
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 塩基 ID 列の逆相補を返す
        /// </summary>
        /// <param name="p_塩基列">元の塩基 ID 列</param>
        /// <returns>逆相補の塩基 ID 列</returns>
        public static Span<byte> V_逆相補(Span<byte> p_塩基列)
        {
            var l_結果 = new byte[p_塩基列.Length];
            for (var l_塩基列の位置 = 0; l_塩基列の位置 < p_塩基列.Length; l_塩基列の位置++)
            {
                l_結果[p_塩基列.Length - 1 - l_塩基列の位置] = Get_相補塩基ID(p_塩基列[l_塩基列の位置]);
            }

            return l_結果.AsSpan();
        }

        /// <summary>
        /// 配列の逆相補を返す
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <returns>逆相補の配列</returns>
        public static string V_逆相補(string p_配列)
        {
            var l_結果 = new char[p_配列.Length];
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_塩基 = Get_相補塩基(p_配列[l_配列の位置]);
                l_結果[p_配列.Length - 1 - l_配列の位置] = l_塩基 == p_配列[l_配列の位置] && p_配列[l_配列の位置] is not (Consts.塩基コード.A or Consts.塩基コード.C or Consts.塩基コード.G or Consts.塩基コード.T) ? throw new ArgumentException($"{p_配列[l_配列の位置]} is not the expected value for a base") : l_塩基;
            }

            return new string(l_結果);
        }

        /// <summary>
        /// 曖昧塩基を無視する経路向けの軽量版
        /// </summary>
        /// <param name="p_リード"></param>
        /// <returns></returns>
        public static byte[] V_変換_塩基列(string p_リード)
        {
            var l_結果 = new byte[p_リード.Length];
            for (var l_リードの位置 = 0; l_リードの位置 < p_リード.Length; l_リードの位置++)
            {
                l_結果[l_リードの位置] = Get_塩基ID(p_リード[l_リードの位置]);
            }

            return l_結果;
        }

        /// <summary>
        /// 位置ごとの塩基候補列の逆相補を返す
        /// </summary>
        /// <param name="p_塩基候補列">元の塩基候補列</param>
        /// <returns>逆相補の塩基候補列</returns>
        public static Span<byte[]> V_逆相補(Span<byte[]> p_塩基候補列)
        {
            var l_結果 = new byte[p_塩基候補列.Length][];
            for (var l_塩基候補列の番号 = 0; l_塩基候補列の番号 < p_塩基候補列.Length; l_塩基候補列の番号++)
            {
                var l_候補 = p_塩基候補列[p_塩基候補列.Length - 1 - l_塩基候補列の番号];
                var l_変換後 = new byte[l_候補.Length];
                for (var l_候補の位置 = 0; l_候補の位置 < l_候補.Length; l_候補の位置++)
                {
                    l_変換後[l_候補の位置] = Get_相補塩基ID(l_候補[l_候補の位置]);
                }

                l_結果[l_塩基候補列の番号] = l_変換後;
            }

            return l_結果.AsSpan();
        }

        /// <summary>
        /// 塩基文字が表しうる塩基 ID を返す
        /// </summary>
        /// <param name="p_塩基文字">塩基文字</param>
        /// <returns>その文字が表しうる塩基 ID、曖昧塩基なら複数返る</returns>
        public static List<int> Get_塩基ID候補(char p_塩基文字)
        {
            return p_塩基文字 switch
            {
                Consts.塩基コード.A => [Consts.塩基ID.A],
                Consts.塩基コード.M => [Consts.塩基ID.A, Consts.塩基ID.C],
                Consts.塩基コード.V => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.G],
                Consts.塩基コード.N => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.H => [Consts.塩基ID.A, Consts.塩基ID.C, Consts.塩基ID.T],
                Consts.塩基コード.R => [Consts.塩基ID.A, Consts.塩基ID.G],
                Consts.塩基コード.D => [Consts.塩基ID.A, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.W => [Consts.塩基ID.A, Consts.塩基ID.T],
                Consts.塩基コード.C => [Consts.塩基ID.C],
                Consts.塩基コード.S => [Consts.塩基ID.C, Consts.塩基ID.G],
                Consts.塩基コード.B => [Consts.塩基ID.C, Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.Y => [Consts.塩基ID.C, Consts.塩基ID.T],
                Consts.塩基コード.G => [Consts.塩基ID.G],
                Consts.塩基コード.K => [Consts.塩基ID.G, Consts.塩基ID.T],
                Consts.塩基コード.T => [Consts.塩基ID.T],
                _ => throw new ArgumentException($"{p_塩基文字} is not nucleotide base code")
            };
        }

        /// <summary>
        /// パック済みの 1 バイトを 4 塩基の ID 列へ戻す
        /// </summary>
        /// <param name="p_パック済みバイト">2 bit ずつ 4 塩基を詰めたバイト</param>
        /// <returns>塩基 ID 列</returns>
        public static byte[] V_変換_塩基列(byte p_パック済みバイト)
        {
            return [..new[]
            {
                (p_パック済みバイト >>> 6) & 3,
                (p_パック済みバイト >>> 4) & 3,
                (p_パック済みバイト >>> 2) & 3,
                p_パック済みバイト & 3
            }.Select(x => (x + 1) switch
            {
                Consts.塩基ID.A => Consts.塩基ID.A,
                Consts.塩基ID.C => Consts.塩基ID.C,
                Consts.塩基ID.G => Consts.塩基ID.G,
                Consts.塩基ID.T => Consts.塩基ID.T,
                _ => throw new ArgumentException($"{x + 1} is not the expected value for a base")})];
        }

        /// <summary>
        /// 累乗を返す
        /// </summary>
        /// <param name="p_底">底</param>
        /// <param name="p_指数">指数</param>
        /// <returns>累乗した値</returns>
        public static ulong V_累乗(ulong p_底, long p_指数)
        {
            var l_結果 = 1UL;
            while (p_指数 > 0L)
            {
                if ((p_指数 & 1L) > 0L)
                {
                    l_結果 *= p_底;
                }

                p_底 *= p_底;
                p_指数 >>= 1;
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// Booth のアルゴリズム
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static int Get_最小回転開始位置(string p_配列)
        {
            var l_長さ = p_配列.Length;
            var l_二重化 = p_配列 + p_配列;
            var l_失敗関数 = new int[l_二重化.Length];
            Array.Fill(l_失敗関数, -1);
            var l_k長 = 0;
            for (var l_二重化の位置 = 1; l_二重化の位置 < l_二重化.Length; l_二重化の位置++)
            {
                var l_文字 = l_二重化[l_二重化の位置];
                var l_i = l_失敗関数[l_二重化の位置 - l_k長 - 1];
                while (l_i != -1 && l_文字 != l_二重化[l_k長 + l_i + 1])
                {
                    if (l_文字 < l_二重化[l_k長 + l_i + 1])
                    {
                        l_k長 = l_二重化の位置 - l_i - 1;
                    }

                    l_i = l_失敗関数[l_i];
                }

                if (l_文字 != l_二重化[l_k長 + l_i + 1])
                {
                    if (l_文字 < l_二重化[l_k長])
                    {
                        l_k長 = l_二重化の位置;
                    }

                    l_失敗関数[l_二重化の位置 - l_k長] = -1;
                }
                else
                {
                    l_失敗関数[l_二重化の位置 - l_k長] = l_i + 1;
                }
            }

            return l_k長 % l_長さ;
        }

        #endregion
    }
}
