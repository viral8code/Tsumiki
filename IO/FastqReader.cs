using Tsumiki.Commons;
using Tsumiki.Models.Foundation;
using Tsumiki.Utilities;

namespace Tsumiki.IO
{
    /// <summary>
    /// FASTQ を 1 リードずつ読み込む
    /// </summary>
    /// <param name="p_パス"></param>
    internal class FastqReader(string p_パス) : SequenceFileReaderBase(p_パス)
    {
        #region 公開メソッド

        /// <summary>
        /// 指定したファイル群のリードを、塩基列だけを取り出して順に流す
        /// </summary>
        /// <param name="p_パス群"></param>
        /// <returns></returns>
        public static IEnumerable<string> Get_生リード列(params string?[] p_パス群)
        {
            foreach (var l_パス in p_パス群)
            {
                if (string.IsNullOrWhiteSpace(l_パス))
                {
                    continue;
                }

                foreach (var l_配列 in 塩基列控え.Get_塩基列(l_パス))
                {
                    yield return l_配列;
                }
            }
        }

        /// <summary>
        /// ペアの 2 ファイルを同時に読み進め、塩基列の組を順に流す
        /// </summary>
        /// <param name="p_順リードのパス"></param>
        /// <param name="p_逆リードのパス"></param>
        /// <returns>(リード 1, リード 2) の組、片方のファイルが先に尽きた残りは相方を空文字にして流す</returns>
        public static IEnumerable<(string A_順リード, string A_逆リード)> Get_ペア塩基列(string p_順リードのパス, string p_逆リードのパス)
        {
            using var l_列1 = 塩基列控え.Get_塩基列(p_順リードのパス).GetEnumerator();
            using var l_列2 = 塩基列控え.Get_塩基列(p_逆リードのパス).GetEnumerator();
            var l_Has1 = l_列1.MoveNext();
            var l_Has2 = l_列2.MoveNext();
            while (l_Has1 || l_Has2)
            {
                yield return (l_Has1 ? l_列1.Current : string.Empty, l_Has2 ? l_列2.Current : string.Empty);
                l_Has1 = l_Has1 && l_列1.MoveNext();
                l_Has2 = l_Has2 && l_列2.MoveNext();
            }
        }

        /// <summary>
        /// ライブラリごとに、ペアの塩基列の組を順に流す
        /// </summary>
        /// <param name="p_ライブラリ群">順リードと逆リードのパス (シングルエンドは逆リードが空)</param>
        /// <returns>(リード 1, リード 2) の組、シングルエンドは相方を空文字にして流す</returns>
        public static IEnumerable<(string A_順リード, string A_逆リード)> Get_全ペア塩基列(IEnumerable<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            return p_ライブラリ群.SelectMany(x => string.IsNullOrWhiteSpace(x.A_逆リード) ? Get_生リード列(x.A_順リード).Select(y => (y, string.Empty)) : Get_ペア塩基列(x.A_順リード, x.A_逆リード));
        }

        /// <summary>
        /// 次の 1 リードを読み込んで、塩基 ID の列にして返す
        /// </summary>
        /// <returns></returns>
        public リードデータ Get_次のリード_軽量()
        {
            var (l_ID, l_配列, l_クオリティ) = this.Get_次のレコード();
            return new リードデータ()
            {
                A_ID = l_ID,
                A_塩基列 = 塩基の変換.Get_塩基ID列(l_配列),
                A_生リード = l_配列,
                A_クオリティ = l_クオリティ,
            };
        }

        /// <summary>
        /// ID ・配列・クオリティの 1 レコードを読み込んで返す<br/>
        /// 配列は大文字にそろえ、長さ 0 のリードは空文字で返す
        /// </summary>
        /// <returns></returns>
        public (string A_ID, string A_配列, string A_クオリティ) Get_次のレコード()
        {
            var l_ID = this.Get_次の行();
            var l_配列 = this.Get_レコードの行().ToUpperInvariant();
            _ = this.Get_レコードの行();
            var l_クオリティ = l_配列.Length == 0 ? this.Get_次の行_生() ?? string.Empty : this.Get_レコードの行();
            this.V_検査(l_ID, l_配列, l_クオリティ);
            return (l_ID, l_配列, l_クオリティ);
        }

        /// <summary>
        /// 最初の 1 行 (前にある空行は読み飛ばす) を読み込んで返す
        /// </summary>
        /// <returns>最初の行、中身が無ければ null</returns>
        public string? Get_最初の行()
        {
            var l_行 = this.Get_次の行_生();
            while (l_行 is not null && string.IsNullOrWhiteSpace(l_行))
            {
                l_行 = this.Get_次の行_生();
            }

            return l_行;
        }

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) まだ読めるレコードがあるか (レコードの前の空行は読み飛ばす)
        /// </summary>
        /// <returns>続きがあれば true</returns>
        public override bool Has続き()
        {
            while (this.Is空行の前())
            {
                _ = this.Get_次の行_生();
            }

            return base.Has続き();
        }

        /// <summary>
        /// (オーバーライド) 次の 1 行を読み込んで返す
        /// </summary>
        /// <returns></returns>
        protected override string Get_次の行()
        {
            var l_行 = this.Get_次の行_生();
            while (string.IsNullOrWhiteSpace(l_行))
            {
                if (l_行 is null && !this.Has続き())
                {
                    throw new InvalidDataException($"{this.A_ファイルパス}: FASTQ が4行の途中で終わっている。");
                }

                l_行 = this.Get_次の行_生();
            }

            return l_行;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// レコードの途中の 1 行を、空行もそのまま読み込んで返す
        /// </summary>
        /// <returns>読み込んだ行</returns>
        private string Get_レコードの行()
        {
            return this.Get_次の行_生() ?? throw new InvalidDataException($"{this.A_ファイルパス}: FASTQ が4行の途中で終わっている。");
        }

        /// <summary>
        /// 配列とクオリティの長さを確かめる
        /// </summary>
        /// <param name="p_ID"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_クオリティ"></param>
        private void V_検査(string p_ID, string p_配列, string p_クオリティ)
        {
            if (p_配列.Length != p_クオリティ.Length)
            {
                throw new InvalidDataException($"{this.A_ファイルパス}: リード {p_ID} の塩基列({p_配列.Length}文字)とクオリティ({p_クオリティ.Length}文字)の長さが一致しない。");
            }
        }

        #endregion
    }
}
