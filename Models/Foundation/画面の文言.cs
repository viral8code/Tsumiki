namespace Tsumiki.Models.Foundation
{
    /// <summary>
    /// 標準の画面へ出す、短くした文言の作り
    /// </summary>
    /// <param name="A_見出し">1 行目の書式、引数の番号は元の文言と同じ</param>
    /// <param name="A_主な引数群">どれも 0 なら行ごと出さない引数の番号、空なら必ず出す</param>
    /// <param name="A_内訳群">2 行目に並べる項目、引数が 0 の項目は出さない</param>
    internal sealed record 画面の文言(string A_見出し, int[] A_主な引数群, (int A_引数, string A_書式)[] A_内訳群);
}
