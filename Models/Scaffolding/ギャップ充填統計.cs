namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// scaffold のギャップ充填の集計
    /// </summary>
    /// <param name="A_総ギャップ数"></param>
    /// <param name="A_埋めたギャップ数"></param>
    /// <param name="A_埋めた塩基数"></param>
    /// <param name="A_一意に定まらなかった数"></param>
    /// <param name="A_到達できなかった数">探した結果、両端を繋ぐ経路が無かった数</param>
    /// <param name="A_探索を打ち切った数">探索状態数が上限に達して打ち切った数</param>
    /// <param name="A_足場が集合に無い数">両端の k-mer のどちらかが信頼できる k-mer 集合に無く、探せなかった数</param>
    /// <param name="A_支持が薄い数">経路は一意に見つかったが、経路上のカバレッジが薄く採らなかった数</param>
    /// <param name="A_探さなかった数">ギャップが長すぎるか、両側の配列が k に届かないか、端に ACGT 以外を含み、探さなかった数</param>
    internal readonly record struct ギャップ充填統計(int A_総ギャップ数, int A_埋めたギャップ数, int A_埋めた塩基数, int A_一意に定まらなかった数, int A_到達できなかった数, int A_探索を打ち切った数 = 0, int A_足場が集合に無い数 = 0, int A_支持が薄い数 = 0, int A_探さなかった数 = 0);
}
