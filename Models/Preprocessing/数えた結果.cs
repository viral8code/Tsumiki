using Tsumiki.Utilities;

namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// k-mer を数え終えた結果
    /// </summary>
    /// <param name="A_シャード別">シャードごとの、鍵の順に並んだ k-mer と出現回数、度数分布だけを求めたときは null</param>
    /// <param name="A_度数分布">出現回数ごとの k-mer の種類数 (残さなかったものも含む)</param>
    /// <param name="A_残さなかった数">1 回しか出ないので残さなかった k-mer の種類数</param>
    /// <param name="A_通しの数">リードを読んだ回数</param>
    internal sealed record 数えた結果(IReadOnlyList<統合済みの件>? A_シャード別, Dictionary<ulong, long> A_度数分布, long A_残さなかった数, int A_通しの数);
}
