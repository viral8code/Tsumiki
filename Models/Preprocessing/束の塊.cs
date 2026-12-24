namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 束に入れた並びを書いた、大きいバイト列の一部
    /// </summary>
    /// <param name="A_バイト列"></param>
    /// <param name="A_開始"></param>
    /// <param name="A_長さ">書いたバイト数</param>
    internal readonly record struct 束の塊(byte[] A_バイト列, int A_開始, int A_長さ);
}
