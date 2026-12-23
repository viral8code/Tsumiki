using Tsumiki.Commons;
using Tsumiki.Cores.Evaluation;
using Tsumiki.Models.Correction;
using Tsumiki.Models.Evaluation;
using Tsumiki.Models.UnitigBuilding;

namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// 実行時引数
    /// </summary>
    internal class Parameters
    {
        #region 定数

        /// <summary>
        /// k 長の正数制約メッセージ
        /// </summary>
        private const string C_k長の正数制約メッセージ = "Please make the value of kmer a positive integer";

        /// <summary>
        /// 訂正 k 長の正数制約メッセージ
        /// </summary>
        private const string C_訂正k長の正数制約メッセージ = "Please make the value of error correction kmer a positive integer";

        /// <summary>
        /// 設定の表示に出す、継ぎ目モデルの SHA-256 の桁数
        /// </summary>
        private const int C_表示するハッシュの桁 = 12;

        /// <summary>
        /// k 長の奇数制約メッセージ
        /// </summary>
        private const string C_k長の奇数制約メッセージ = "Please make each value of kmer an odd number: an even k-mer can equal its own reverse complement, which breaks the canonical form";

        /// <summary>
        /// 訂正 k 長の奇数制約メッセージ
        /// </summary>
        private const string C_訂正k長の奇数制約メッセージ = "Please make the value of error correction kmer an odd number: an even k-mer can equal its own reverse complement, which breaks the canonical form";

        /// <summary>
        /// kmer 閾値の正数制約メッセージ
        /// </summary>
        private const string C_kmer閾値の正数制約メッセージ = "Please make the value of kmer cut off a positive integer";

        /// <summary>
        /// 選択肢区切り
        /// </summary>
        private const string C_選択肢区切り = " or ";

        /// <summary>
        /// スレッド数の正数制約メッセージ
        /// </summary>
        private const string C_スレッド数の正数制約メッセージ = "Please make the value of thread count a positive integer";

        /// <summary>
        /// ペア結合閾値の範囲制約メッセージ
        /// </summary>
        private const string C_ペア結合閾値の範囲制約メッセージ = "Please make the value of pair unite threshold a ratio between 0 (exclusive) and 1";

        /// <summary>
        /// ペア支持数の正数制約メッセージ
        /// </summary>
        private const string C_ペア支持数の正数制約メッセージ = "Please make the value of pair count threshold a positive integer";

        /// <summary>
        /// 目標深度の正数制約メッセージ
        /// </summary>
        private const string C_目標深度の正数制約メッセージ = "Please make the value of target depth 0 or a positive integer";

        /// <summary>
        /// k 長未指定メッセージ
        /// </summary>
        private const string C_k長未指定メッセージ = "Please set at least one kmer length";

        /// <summary>
        /// 項目区切り
        /// </summary>
        private const string C_項目区切り = ", ";

        /// <summary>
        /// インサートサイズ未指定表示
        /// </summary>
        private const string C_インサートサイズ未指定表示 = "unspecified";

        /// <summary>
        /// k-mer 計数のメモリ予算の見出し
        /// </summary>
        private const string C_メモリ予算の見出し = "counting memory budget";

        /// <summary>
        /// オンメモリのときの k-mer 計数のメモリ予算の見出し (吐き出した途中結果もメモリに残るので、1 回分のバッファの大きさにすぎない)
        /// </summary>
        private const string C_オンメモリのメモリ予算の見出し = "k-mer counting buffer per pass (runs stay in memory, not a total cap)";

        /// <summary>
        /// メモリの上限 (GC のヒープ) の見出し
        /// </summary>
        private const string C_メモリ上限の見出し = "memory limit (GC heap)";

        /// <summary>
        /// フォルダの指定が無いときの表示
        /// </summary>
        private const string C_指定なしの表示 = "(none)";

        /// <summary>
        /// メモリの上限を指定しなかったときの表示
        /// </summary>
        private const string C_メモリ上限なしの表示 = "none";

        /// <summary>
        /// パス一覧の区切り
        /// </summary>
        private const string C_パス一覧の区切り = ",";

        /// <summary>
        /// リード 2 が無いライブラリの表示
        /// </summary>
        private const string C_逆リード未指定表示 = "-";

        /// <summary>
        /// k-mer カットオフの既定値
        /// </summary>
        private const int C_kmerカットオフの既定値 = 2;

        /// <summary>
        /// k 長の既定値
        /// </summary>
        private const int C_k長の既定値 = 31;

        #endregion

        #region 内部変数

        /// <summary>
        /// リード 1 のパス
        /// </summary>
        private List<string> _順リードのパス群 = [];

        /// <summary>
        /// リード 2 のパス
        /// </summary>
        private List<string> _逆リードのパス群 = [];

        /// <summary>
        /// シングルエンドのライブラリのパス
        /// </summary>
        private List<string> _シングルのパス群 = [];

        /// <summary>
        /// ロングリードのパス
        /// </summary>
        private List<string> _ロングリードのパス群 = [];

        /// <summary>
        /// 前処理などで差し替えたライブラリ、未差し替えなら null
        /// </summary>
        private List<(string A_順リード, string A_逆リード)>? _差し替えたライブラリ群;

        /// <summary>
        /// k 長
        /// </summary>
        private int _k長 = C_k長の既定値;

        /// <summary>
        /// -k に指定された k の一覧
        /// </summary>
        private List<int> _k長一覧 = [];

        /// <summary>
        /// エラー訂正の k 長
        /// </summary>
        private int _エラー訂正k長 = C_k長の既定値;

        /// <summary>
        /// k-mer カットオフ
        /// </summary>
        private ulong _kmerカットオフ = C_kmerカットオフの既定値;

        /// <summary>
        /// Phred オフセット
        /// </summary>
        private int _Phredオフセット = Consts.Phredオフセットの既定値;

        /// <summary>
        /// ライブラリごとの Phred オフセット
        /// </summary>
        private List<int> _Phredオフセット群 = [];

        /// <summary>
        /// ライブラリごとの代表リード長
        /// </summary>
        private List<int> _ライブラリのリード長 = [];

        /// <summary>
        /// 並列に使うスレッド数
        /// </summary>
        private int _スレッド数 = Environment.ProcessorCount;

        /// <summary>
        /// ペアの支持で結合を確定させる優勢の閾値
        /// </summary>
        private decimal _ペア結合閾値 = Consts.ペア結合閾値の既定値;

        /// <summary>
        /// 結合を確定させるために要求するペアの支持数
        /// </summary>
        private ulong _ペア支持数閾値 = Consts.ペア支持数閾値の既定値;

        /// <summary>
        /// 間引きの目標深度 (x)。0 なら間引かない
        /// </summary>
        private int _目標深度 = Consts.目標深度の既定値;

        #endregion

        #region プロパティ

        /// <summary>
        /// リード 1 のパス (複数ライブラリならカンマ区切り)
        /// </summary>
        public string A_順リードのパス
        {
            get => string.Join(C_パス一覧の区切り, this.A_ライブラリ群.Select(x => x.A_順リード));
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Read1's path {l_パス} is not found");
                    }
                }

                this._順リードのパス群 = l_群;
                this._差し替えたライブラリ群 = null;
            }
        }

        /// <summary>
        /// リード 2 のパス (複数ライブラリならカンマ区切り)
        /// </summary>
        public string A_逆リードのパス
        {
            get => string.Join(C_パス一覧の区切り, this.A_ライブラリ群.Select(x => string.IsNullOrWhiteSpace(x.A_逆リード) ? C_逆リード未指定表示 : x.A_逆リード));
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Read2's path {l_パス} is not found");
                    }
                }

                this._逆リードのパス群 = l_群;
                this._差し替えたライブラリ群 = null;
            }
        }

        /// <summary>
        /// ロングリードのパス (カンマ区切り)
        /// </summary>
        public string A_ロングリードのパス
        {
            get => string.Join(C_パス一覧の区切り, this._ロングリードのパス群);
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Long read's path {l_パス} is not found");
                    }
                }

                this._ロングリードのパス群 = l_群;
            }
        }

        /// <summary>
        /// ロングリードのパスの一覧
        /// </summary>
        public IReadOnlyList<string> A_ロングリードのパス群 => this._ロングリードのパス群;

        /// <summary>
        /// シングルエンドのライブラリのパス (カンマ区切り)
        /// </summary>
        public string A_シングルのパス
        {
            get => string.Join(C_パス一覧の区切り, this._シングルのパス群);
            set
            {
                var l_群 = Get_パス群(value);
                foreach (var l_パス in l_群)
                {
                    if (!File.Exists(l_パス))
                    {
                        throw new ArgumentException($"Single-end read's path {l_パス} is not found");
                    }
                }

                this._シングルのパス群 = l_群;
                this._差し替えたライブラリ群 = null;
            }
        }

        /// <summary>
        /// ライブラリごとのリードの組
        /// </summary>
        public IReadOnlyList<(string A_順リード, string A_逆リード)> A_ライブラリ群 => this._差し替えたライブラリ群 ?? this.Get_入力からのライブラリ群();

        /// <summary>
        /// ライブラリの数 (-1・-2 の組と、-s のシングルエンドを合わせた数。A_ライブラリ群 の件数)
        /// </summary>
        public int A_ライブラリ数 => this.A_ライブラリ群.Count;

        /// <summary>
        /// -1 で指定したリードのファイルの数
        /// </summary>
        public int A_順リードの指定数 => this._順リードのパス群.Count;

        /// <summary>
        /// ペアを持つライブラリがあるか
        /// </summary>
        public bool A_Hasペア => this.A_ライブラリ群.Any(x => !string.IsNullOrWhiteSpace(x.A_逆リード));

        /// <summary>
        /// リード 1 と 2 でライブラリの数が揃っているか
        /// </summary>
        public bool A_Isライブラリ数が一致 => this._逆リードのパス群.Count is 0 || this._逆リードのパス群.Count == this._順リードのパス群.Count;

        /// <summary>
        /// ライブラリごとの代表リード長 (観測値)
        /// </summary>
        public IReadOnlyList<int> A_ライブラリのリード長 => this._ライブラリのリード長;

        /// <summary>
        /// -k が明示的に指定されたかどうか
        /// </summary>
        public bool A_Isk長明示指定 { get; private set; }

        /// <summary>
        /// k 長
        /// </summary>
        public int A_k長
        {
            get => this._k長;
            set
            {
                if (value <= 0)
                {
                    throw new ArgumentException(C_k長の正数制約メッセージ);
                }

                this._k長 = value;
                this.A_Isk長明示指定 = true;
            }
        }

        /// <summary>
        /// -k にカンマ区切りで指定された k の一覧 (昇順・重複なし)
        /// </summary>
        public IReadOnlyList<int> A_k長一覧 => this._k長一覧;

        /// <summary>
        /// -eck が明示的に指定されたかどうか
        /// </summary>
        public bool A_Isエラー訂正k長明示指定 { get; private set; }

        /// <summary>
        /// エラー訂正の k 長 (組み立ての k とは別に決める)
        /// </summary>
        public int A_エラー訂正k長
        {
            get => this._エラー訂正k長;
            set
            {
                if (value <= 0)
                {
                    throw new ArgumentException(C_訂正k長の正数制約メッセージ);
                }

                if (value % 2 == 0)
                {
                    throw new ArgumentException(C_訂正k長の奇数制約メッセージ);
                }

                this._エラー訂正k長 = value;
                this.A_Isエラー訂正k長明示指定 = true;
            }
        }

        /// <summary>
        /// エラー訂正で数えたライブラリごとの誤りの無い区間 (組み立ての k の上限を見積もるのに使う)
        /// </summary>
        public List<無誤り区間の度数> A_無誤り区間の度数群 { get; private set; } = [];

        /// <summary>
        /// -kc が明示的に指定されたかどうか
        /// </summary>
        public bool A_Iskmerカットオフ明示指定 { get; private set; }

        /// <summary>
        /// k-mer カットオフ
        /// </summary>
        public ulong A_kmerカットオフ
        {
            get => this._kmerカットオフ;
            set
            {
                if (value <= 0UL)
                {
                    throw new ArgumentException(C_kmer閾値の正数制約メッセージ);
                }

                this._kmerカットオフ = value;
                this.A_Iskmerカットオフ明示指定 = true;
            }
        }

        /// <summary>
        /// -p が明示的に指定されたかどうか
        /// </summary>
        public bool A_IsPhred明示指定 { get; private set; }

        /// <summary>
        /// Phred オフセット
        /// </summary>
        public int A_Phredオフセット
        {
            get => this._Phredオフセット;
            set
            {
                if (!Consts.許容Phredオフセット.Contains(value))
                {
                    throw new ArgumentException($"Phred value is must {string.Join(C_選択肢区切り, Consts.許容Phredオフセット)}");
                }

                this._Phredオフセット = value;
                this._Phredオフセット群 = [];
                this.A_IsPhred明示指定 = true;
            }
        }

        /// <summary>
        /// クオリティカットオフ
        /// </summary>
        public int A_クオリティカットオフ { get; set; } = Consts.クオリティカットオフの既定値;

        /// <summary>
        /// 3' 末端の品質トリムの閾値 (0 なら切らない)
        /// </summary>
        public int A_品質トリム閾値 { get; set; } = 0;

        /// <summary>
        /// k-mer カウント時にメモリ上へ保持するカウントの総量 (バイト)
        /// </summary>
        public long A_メモリ予算バイト数 { get; private set; } = Util.Get_既定のメモリ予算();

        /// <summary>
        /// メモリ量の指定
        /// </summary>
        public string A_メモリ予算 { get => Util.Get_表示用メモリサイズ(this.A_メモリ予算バイト数); set => this.A_メモリ予算バイト数 = Util.V_変換_メモリサイズ(value); }

        /// <summary>
        /// 実行全体の GC のヒープの上限 (バイト)、指定しなければ null
        /// </summary>
        public long? A_メモリ上限バイト数 { get; private set; }

        /// <summary>
        /// メモリの上限の指定
        /// </summary>
        public string? A_メモリ上限 { get => this.A_メモリ上限バイト数 is { } l_バイト数 ? Util.Get_表示用メモリサイズ(l_バイト数) : null; set => this.A_メモリ上限バイト数 = value is null ? null : Util.V_変換_メモリサイズ(value); }

        /// <summary>
        /// 期待インサートサイズ
        /// </summary>
        public int? A_インサートサイズ { get; set; } = null;

        /// <summary>
        /// ヘルプモードか
        /// </summary>
        public bool A_Isヘルプモード { get; set; } = false;

        /// <summary>
        /// バージョンだけ表示して終わるか
        /// </summary>
        public bool A_Isバージョンモード { get; set; } = false;

        /// <summary>
        /// 進行状況メッセージの言語
        /// </summary>
        public 言語 A_言語 { get; set; } = 言語.日本語;

        /// <summary>
        /// 画面へ出す量
        /// </summary>
        public ログ水準 A_ログ水準 { get; set; } = ログ水準.標準;

        /// <summary>
        /// 継ぎ目の誤り確率モデル (既定は組み込みのモデル)
        /// </summary>
        public 継ぎ目モデル A_継ぎ目モデル { get; set; } = JunctionRiskModel.A_既定;

        /// <summary>
        /// エラー訂正するか
        /// </summary>
        public bool A_Isエラー訂正 { get; set; } = false;

        /// <summary>
        /// ペアエンドのオーバーラップ解析 (アダプタ除去 + 相互訂正) をエラー訂正・アセンブリの前に行うか
        /// </summary>
        public bool A_Is前処理 { get; set; } = false;

        /// <summary>
        /// 複数の k でアセンブリし、リファレンス無しの評価で最良のものを選ぶか
        /// </summary>
        public bool A_Isマルチk { get; set; } = false;

        /// <summary>
        /// multi-k で、前段の k の配列を次の k へ引き継ぐか
        /// </summary>
        public bool A_Is引き継ぎ { get; set; } = true;

        /// <summary>
        /// multi-k で、各 k の信頼できる k-mer 集合の中でペアを橋渡しして合成リード (SuperRead) を作り、次の k への引き継ぎに加えるか
        /// </summary>
        public bool A_IsSuperRead作成 { get; set; } = false;

        /// <summary>
        /// 短い反復の解決 (V_解決_短い反復) で、対応付けを確定させる前に r-mer (アセンブリの k とは独立の短い長さ) による接合点の検証を課すか
        /// </summary>
        public bool A_Is反復rMer検証 { get; set; } = false;

        /// <summary>
        /// GapFiller が埋められなかった scaffold のギャップを、その両端に実際にマップされた局所リードだけを使う局所アセンブリ (LocalAssembler) で埋めるか
        /// </summary>
        public bool A_Is局所アセンブリ { get; set; } = false;

        /// <summary>
        /// バブル除去・反復解決後の unitig グラフを GFA1 形式でも出力するか
        /// </summary>
        public bool A_IsGFA出力 { get; set; } = false;

        /// <summary>
        /// multi-k の結果を統合するか
        /// </summary>
        public bool A_Isマージ { get; set; } = false;

        /// <summary>
        /// 最終成果物に元リードを貼り直し、多数決で置換を直すか
        /// </summary>
        public bool A_Isポリッシュ { get; set; } = false;

        /// <summary>
        /// 環状に閉じたと判定した配列について、その閉じ目を跨ぐリードが実在するかを確かめるか
        /// </summary>
        public bool A_Is環状閉鎖検証 { get; set; } = false;

        /// <summary>
        /// カットオフで落ちた k-mer のうち、リードの中で信頼できる k-mer に挟まれているものを救い上げるか
        /// </summary>
        public bool A_Is救済kmer使用 { get; set; } = false;

        /// <summary>
        /// コピー数推定に使う単一コピー深度基準
        /// </summary>
        public コピー数基準の出所 A_コピー数基準の出所 { get; set; } = コピー数基準の出所.Spectrum;

        /// <summary>
        /// 低カバレッジ unitig 端をトリミングするか
        /// </summary>
        public bool A_Is低カバレッジ端トリミング { get; set; } = true;

        /// <summary>
        /// 一時ディレクトリに残っている前回の成果を再利用して途中から続けるか
        /// </summary>
        public bool A_Is再開 { get; set; } = false;

        /// <summary>
        /// 中間データ (前処理・訂正済みリード、断片、k-mer 計数の途中結果) をディスクではなくメモリに置くか
        /// </summary>
        public bool A_Isオンメモリ { get; set; } = false;

        /// <summary>
        /// 前処理とエラー訂正だけ済ませ、組み立てずに終えるか (あとで -rs で組み立てる)
        /// </summary>
        public bool A_Is準備のみ { get; set; } = false;

        /// <summary>
        /// 最終段に渡すものを書き出すフォルダ、書き出さなければ null
        /// </summary>
        public string? A_最終段の入力の書き出し先 { get; set; }

        /// <summary>
        /// 最終段だけを流すときの、書き出した最終段の入力のフォルダ、初めから流すなら null
        /// </summary>
        public string? A_最終段の入力元 { get; set; }

        /// <summary>
        /// 一時ディレクトリ
        /// </summary>
        public string A_一時ディレクトリ { get; set; } = Consts.一時ディレクトリの既定値;

        /// <summary>
        /// 実行後に一時ディレクトリを消すか
        /// </summary>
        public bool A_Is一時ディレクトリ削除 { get; set; } = false;

        /// <summary>
        /// 並列に使うスレッド数
        /// </summary>
        public int A_スレッド数
        {
            get => this._スレッド数;
            set
            {
                if (value <= 0)
                {
                    throw new ArgumentException(C_スレッド数の正数制約メッセージ);
                }

                this._スレッド数 = value;
            }
        }

        /// <summary>
        /// ペアの支持で結合を確定させる優勢の閾値
        /// </summary>
        public decimal A_ペア結合閾値
        {
            get => this._ペア結合閾値;
            set
            {
                if (value is <= 0M or > 1M)
                {
                    throw new ArgumentException(C_ペア結合閾値の範囲制約メッセージ);
                }

                this._ペア結合閾値 = value;
            }
        }

        /// <summary>
        /// 結合を確定させるために要求するペアの支持数
        /// </summary>
        public ulong A_ペア支持数閾値
        {
            get => this._ペア支持数閾値;
            set
            {
                if (value <= 0UL)
                {
                    throw new ArgumentException(C_ペア支持数の正数制約メッセージ);
                }

                this._ペア支持数閾値 = value;
            }
        }

        /// <summary>
        /// 間引きの目標深度 (x)。0 なら間引かない
        /// </summary>
        public int A_目標深度
        {
            get => this._目標深度;
            set
            {
                if (value < 0)
                {
                    throw new ArgumentException(C_目標深度の正数制約メッセージ);
                }

                this._目標深度 = value;
            }
        }

        /// <summary>
        /// 間引く前のライブラリ群 (間引いたときだけ入る、間引かなければ空)
        /// </summary>
        public IReadOnlyList<(string A_順リード, string A_逆リード)> A_間引き前ライブラリ群 { get; set; } = [];

        /// <summary>
        /// 間引きの採用割合 (0 から 1、間引かなければ 1.0)
        /// </summary>
        public double A_間引きの採用割合 { get; set; } = 1.0;

        /// <summary>
        /// v0.2 仕上げ経路の設定
        /// </summary>
        public 仕上げ設定 A_仕上げ設定 { get; set; } = new();

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ライブラリごとの代表リード長を置く
        /// </summary>
        /// <param name="p_長さ群">ライブラリ順のリード長</param>
        public void Set_ライブラリのリード長(IEnumerable<int> p_長さ群)
        {
            this._ライブラリのリード長 = [.. p_長さ群];
        }

        /// <summary>
        /// そのライブラリの Phred オフセット
        /// </summary>
        /// <param name="p_ライブラリ番号">0 起点のライブラリ番号</param>
        /// <returns></returns>
        public int Get_Phredオフセット(int p_ライブラリ番号)
        {
            return this.A_IsPhred明示指定 || p_ライブラリ番号 >= this._Phredオフセット群.Count ? this._Phredオフセット : this._Phredオフセット群[p_ライブラリ番号];
        }

        /// <summary>
        /// そのライブラリの Phred オフセットを推定値として置く
        /// </summary>
        /// <param name="p_ライブラリ番号">0 起点のライブラリ番号</param>
        /// <param name="p_オフセット">置くオフセット</param>
        public void Set_推定Phredオフセット(int p_ライブラリ番号, int p_オフセット)
        {
            while (this._Phredオフセット群.Count <= p_ライブラリ番号)
            {
                this._Phredオフセット群.Add(this._Phredオフセット);
            }

            this._Phredオフセット群[p_ライブラリ番号] = p_オフセット;
            if (p_ライブラリ番号 == 0)
            {
                this.Set_推定Phredオフセット(p_オフセット);
            }
        }

        /// <summary>
        /// 明示指定の状態を保って作業用設定を複製する
        /// </summary>
        /// <param name="p_群">ライブラリごとのリードの組</param>
        public void Set_ライブラリ群(IEnumerable<(string A_順リード, string A_逆リード)> p_群)
        {
            this._差し替えたライブラリ群 = [.. p_群];
        }

        /// <summary>
        /// 独立して変更できる実行時引数の複製を作る
        /// </summary>
        /// <returns></returns>
        public Parameters Get_複製()
        {
            var l_複製 = (Parameters)this.MemberwiseClone();
            l_複製._k長一覧 = [.. this._k長一覧];
            l_複製.A_無誤り区間の度数群 = [.. this.A_無誤り区間の度数群];
            l_複製._順リードのパス群 = [.. this._順リードのパス群];
            l_複製._Phredオフセット群 = [.. this._Phredオフセット群];
            l_複製._ライブラリのリード長 = [.. this._ライブラリのリード長];
            l_複製._逆リードのパス群 = [.. this._逆リードのパス群];
            l_複製._シングルのパス群 = [.. this._シングルのパス群];
            l_複製._ロングリードのパス群 = [.. this._ロングリードのパス群];
            l_複製._差し替えたライブラリ群 = this._差し替えたライブラリ群 is null ? null : [.. this._差し替えたライブラリ群];
            l_複製.A_間引き前ライブラリ群 = [.. this.A_間引き前ライブラリ群];
            l_複製.A_間引きの採用割合 = this.A_間引きの採用割合;
            l_複製.A_仕上げ設定 = new()
            {
                A_Is有効 = this.A_仕上げ設定.A_Is有効,
                A_schemaバージョン = this.A_仕上げ設定.A_schemaバージョン,
                A_設定revision = this.A_仕上げ設定.A_設定revision,
            };
            return l_複製;
        }

        /// <summary>
        /// k の一覧を設定する
        /// </summary>
        /// <param name="p_k長一覧">設定する k の一覧</param>
        public void Set_k長一覧(IEnumerable<int> p_k長一覧)
        {
            var l_一覧 = p_k長一覧.Distinct().OrderBy(x => x).ToList();
            if (l_一覧.Count == 0)
            {
                throw new ArgumentException(C_k長未指定メッセージ);
            }

            foreach (var l_k長 in l_一覧)
            {
                if (l_k長 <= 0)
                {
                    throw new ArgumentException(C_k長の正数制約メッセージ);
                }

                if (l_k長 % 2 == 0)
                {
                    throw new ArgumentException(C_k長の奇数制約メッセージ);
                }
            }

            this._k長一覧 = l_一覧;
            this.A_k長 = l_一覧[^1];
        }

        /// <summary>
        /// CLI の既定で有効な処理を有効にする
        /// </summary>
        public void V_適用_既定の機能()
        {
            this.A_Is前処理 = true;
            this.A_品質トリム閾値 = Consts.品質トリム閾値の既定値;
            this.A_Isエラー訂正 = true;
            this.A_Isマルチk = true;
            this.A_Is引き継ぎ = true;
            this.A_IsSuperRead作成 = true;
            this.A_Is反復rMer検証 = true;
            this.A_Is局所アセンブリ = true;
            this.A_IsGFA出力 = true;
            this.A_Isポリッシュ = true;
            this.A_Is環状閉鎖検証 = true;
            this.A_Is救済kmer使用 = true;
            this.A_Isマージ = false;
            this.A_コピー数基準の出所 = コピー数基準の出所.Weighted;
            this.A_Is低カバレッジ端トリミング = true;
        }

        /// <summary>
        /// k-mer カウント時のメモリ予算を、メモリの上限から決め直す (-mem を指定せず -maxmem を指定したとき)<br/>
        /// 上限を使えるメモリとみて、その 1/4 を下限と上限の間に収める (Util.Get_メモリ予算)
        /// </summary>
        public void Set_メモリ上限からのメモリ予算()
        {
            if (this.A_メモリ上限バイト数 is { } l_上限)
            {
                this.A_メモリ予算バイト数 = Util.Get_メモリ予算(l_上限, 0L);
            }
        }

        /// <summary>
        /// 推定結果から k 長を設定する
        /// </summary>
        /// <param name="p_k長">推定して得られた k 長</param>
        public void Set_推定k長(int p_k長)
        {
            var l_Is明示指定済み = this.A_Isk長明示指定;
            this.A_k長 = p_k長;
            this.A_Isk長明示指定 = l_Is明示指定済み;
        }

        /// <summary>
        /// 推定結果からエラー訂正の k 長を設定する
        /// </summary>
        /// <param name="p_k長">推定して得られた k 長</param>
        public void Set_推定エラー訂正k長(int p_k長)
        {
            var l_Is明示指定済み = this.A_Isエラー訂正k長明示指定;
            this.A_エラー訂正k長 = p_k長;
            this.A_Isエラー訂正k長明示指定 = l_Is明示指定済み;
        }

        /// <summary>
        /// 推定結果から k-mer カットオフを設定する
        /// </summary>
        /// <param name="p_カットオフ">推定して得られたカットオフ</param>
        public void Set_推定kmerカットオフ(ulong p_カットオフ)
        {
            var l_Is明示指定済み = this.A_Iskmerカットオフ明示指定;
            this.A_kmerカットオフ = p_カットオフ;
            this.A_Iskmerカットオフ明示指定 = l_Is明示指定済み;
        }

        /// <summary>
        /// 推定結果から Phred オフセットを設定する
        /// </summary>
        /// <param name="p_オフセット">推定して得られた Phred オフセット</param>
        public void Set_推定Phredオフセット(int p_オフセット)
        {
            var l_Is明示指定済み = this.A_IsPhred明示指定;
            this.A_Phredオフセット = p_オフセット;
            this.A_IsPhred明示指定 = l_Is明示指定済み;
        }

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) 実行時引数を表す文字列を返す
        /// </summary>
        /// <returns></returns>
        public override string ToString()
        {
            return $"""

                ============= Parameters =============

                {this.Get_ライブラリ表示()}
                kmer: {(this.A_k長一覧.Count > 1 ? string.Join(C_項目区切り, this.A_k長一覧) : this.A_k長.ToString())}
                kmer cutoff: {this.A_kmerカットオフ}
                phred: {(this._Phredオフセット群.Count > 1 ? string.Join(C_項目区切り, this._Phredオフセット群) : this.A_Phredオフセット.ToString())}
                quality cutoff: {this.A_クオリティカットオフ}
                3' quality trimming threshold: {this.A_品質トリム閾値}
                {(this.A_Isオンメモリ ? C_オンメモリのメモリ予算の見出し : C_メモリ予算の見出し)}: {this.A_メモリ予算}
                {C_メモリ上限の見出し}: {this.A_メモリ上限 ?? C_メモリ上限なしの表示}
                insert size: {this.A_インサートサイズ?.ToString() ?? C_インサートサイズ未指定表示}
                error correction : {this.A_Isエラー訂正}
                error correction kmer : {this.A_エラー訂正k長}
                preprocess (adapter trim + pair correction) : {this.A_Is前処理}
                multi-k : {this.A_Isマルチk}
                carry sequence between k : {this.A_Is引き継ぎ}
                build SuperReads : {this.A_IsSuperRead作成}
                verify repeat resolution with r-mers : {this.A_Is反復rMer検証}
                local assembly for remaining gaps : {this.A_Is局所アセンブリ}
                write GFA of the unitig graph : {this.A_IsGFA出力}
                merge multi-k results : {this.A_Isマージ}
                rescue mercy k-mers : {this.A_Is救済kmer使用}
                copy-number baseline requested : {this.A_コピー数基準の出所}
                trim low-coverage graph ends : {this.A_Is低カバレッジ端トリミング}
                polish final assembly with reads : {this.A_Isポリッシュ}
                verify circular closure with reads : {this.A_Is環状閉鎖検証}
                junction risk model : {this.A_継ぎ目モデル.A_名前} ({this.A_継ぎ目モデル.A_出所}, sha256 {this.A_継ぎ目モデル.A_SHA256[..C_表示するハッシュの桁]})
                resume from temp directory : {this.A_Is再開}
                keep intermediate data in memory : {this.A_Isオンメモリ}
                prepare reads only : {this.A_Is準備のみ}
                write final-stage input to : {this.A_最終段の入力の書き出し先 ?? C_指定なしの表示}
                run only the final stage from : {this.A_最終段の入力元 ?? C_指定なしの表示}
                temp directory : {this.A_一時ディレクトリ}
                delete temp directory when finished : {this.A_Is一時ディレクトリ削除}
                thread count : {this.A_スレッド数}
                message language : {Get_言語名(this.A_言語)}
                console log level : {Get_ログ水準名(this.A_ログ水準)}
                pair unite threshold : {this.A_ペア結合閾値}
                pair count threshold : {this.A_ペア支持数閾値}
                target depth (0 = keep all) : {this.A_目標深度}

                ======================================

                """;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 実行時引数からライブラリの一覧を組み立てる
        /// </summary>
        /// <returns></returns>
        private List<(string A_順リード, string A_逆リード)> Get_入力からのライブラリ群()
        {
            List<(string A_順リード, string A_逆リード)> l_群 = this._逆リードのパス群.Count > 0 ? [.. this._順リードのパス群.Select((x, i) => (x, i < this._逆リードのパス群.Count ? this._逆リードのパス群[i] : string.Empty))] : [.. this._順リードのパス群.Select(x => (x, string.Empty))];
            l_群.AddRange(this._シングルのパス群.Select(x => (x, string.Empty)));
            return l_群;
        }

        /// <summary>
        /// -log に書く綴り
        /// </summary>
        /// <param name="p_水準">綴りへ変換するログ水準</param>
        /// <returns>-log に書く綴り</returns>
        private static string Get_ログ水準名(ログ水準 p_水準)
        {
            return p_水準 switch
            {
                ログ水準.最小 => Consts.ログ水準名.最小,
                ログ水準.詳細 => Consts.ログ水準名.詳細,
                _ => Consts.ログ水準名.標準,
            };
        }

        /// <summary>
        /// -lang に書く綴り
        /// </summary>
        /// <param name="p_言語">綴りへ変換する言語</param>
        /// <returns>-lang に書く綴り</returns>
        private static string Get_言語名(言語 p_言語)
        {
            return p_言語 switch
            {
                言語.日本語 => Consts.言語名.日本語,
                言語.中国語 => Consts.言語名.中国語,
                _ => Consts.言語名.英語,
            };
        }

        /// <summary>
        /// カンマ区切りのパス指定を 1 本ずつに分ける
        /// </summary>
        /// <param name="p_指定">カンマ区切りのパス</param>
        /// <returns></returns>
        private static List<string> Get_パス群(string? p_指定)
        {
            return string.IsNullOrWhiteSpace(p_指定) ? [] : [.. p_指定.Split(',').Select(x => x.Trim()).Where(x => x.Length > 0)];
        }

        /// <summary>
        /// ライブラリごとに行を分けた入力の一覧
        /// </summary>
        /// <returns></returns>
        private string Get_ライブラリ表示()
        {
            List<string> l_行群 = [];
            for (var l_ライブラリ群の番号 = 0; l_ライブラリ群の番号 < this.A_ライブラリ群.Count; l_ライブラリ群の番号++)
            {
                var (l_順リード, l_逆リード) = this.A_ライブラリ群[l_ライブラリ群の番号];
                if (string.IsNullOrWhiteSpace(l_逆リード))
                {
                    l_行群.Add(FormattableString.Invariant($"lib{l_ライブラリ群の番号 + 1} single: {l_順リード}"));
                    continue;
                }

                l_行群.Add(FormattableString.Invariant($"lib{l_ライブラリ群の番号 + 1} read1: {l_順リード}"));
                l_行群.Add(FormattableString.Invariant($"lib{l_ライブラリ群の番号 + 1} read2: {l_逆リード}"));
            }

            return string.Join(Environment.NewLine, l_行群);
        }

        #endregion
    }
}
