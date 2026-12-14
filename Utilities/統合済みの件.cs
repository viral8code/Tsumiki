namespace Tsumiki.Utilities
{
    /// <summary>
    /// k-mer と出現回数を並べた件 (<see cref="エントリ書式"/>) の置き場所 (ファイルか、メモリのバイト列)
    /// </summary>
    internal sealed class 統合済みの件
    {
        #region 定数

        /// <summary>
        /// 件の無い置き場所
        /// </summary>
        public static readonly 統合済みの件 C_空 = new(null, [], 0);

        #endregion

        #region 内部変数

        /// <summary>
        /// ファイルのパス (メモリに置くときは null)
        /// </summary>
        private readonly string? _パス;

        /// <summary>
        /// メモリに置いた件のバイト列 (ファイルのときは null)
        /// </summary>
        private readonly byte[]? _バイト列;

        /// <summary>
        /// バイト列の中の有効な長さ
        /// </summary>
        private readonly int _長さ;

        #endregion

        #region プロパティ

        /// <summary>
        /// ファイルのパス (メモリに置くときは null)
        /// </summary>
        public string? A_パス => this._パス;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 置き場所を決める
        /// </summary>
        /// <param name="p_パス">ファイルのパス</param>
        /// <param name="p_バイト列">メモリに置いた件のバイト列</param>
        /// <param name="p_長さ">バイト列の中の有効な長さ</param>
        private 統合済みの件(string? p_パス, byte[]? p_バイト列, int p_長さ)
        {
            this._パス = p_パス;
            this._バイト列 = p_バイト列;
            this._長さ = p_長さ;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ファイルに置いた件
        /// </summary>
        /// <param name="p_パス">ファイルのパス</param>
        /// <returns>置き場所</returns>
        public static 統合済みの件 Get_ファイル(string p_パス)
        {
            return new(p_パス, null, 0);
        }

        /// <summary>
        /// メモリに置いた件
        /// </summary>
        /// <param name="p_バイト列">件のバイト列 (先頭から有効な長さだけ使う)</param>
        /// <param name="p_長さ">有効な長さ</param>
        /// <returns>置き場所</returns>
        public static 統合済みの件 Get_メモリ(byte[] p_バイト列, int p_長さ)
        {
            return new(null, p_バイト列, p_長さ);
        }

        /// <summary>
        /// 件を先頭から読む流れを開く
        /// </summary>
        /// <returns>読み込み用の流れ</returns>
        public Stream Get_読込ストリーム()
        {
            return this._パス is { } l_パス ? 中間データ置き場.Get_読込ストリーム(l_パス) : new MemoryStream(this._バイト列!, 0, this._長さ, writable: false);
        }

        /// <summary>
        /// ファイルなら消す (メモリなら何もしない)
        /// </summary>
        public void V_削除()
        {
            if (this._パス is { } l_パス)
            {
                中間データ置き場.V_削除(l_パス);
            }
        }

        #endregion
    }
}
