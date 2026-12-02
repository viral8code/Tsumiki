namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 配列の端から、リードの k-mer を辿って、ほかの端に着かなかったか繋がなかった理由 (ReadWalkJoiner)
    /// </summary>
    internal enum リードを辿って繋がない理由
    {
        /// <summary>
        /// 端から削る長さの上限まで内へずらしても、端の k-mer がリードに 2 本以上ない
        /// </summary>
        端がリードに無い,

        /// <summary>
        /// どの枝も、ほかの端に着く前に止まった
        /// </summary>
        道が無い,

        /// <summary>
        /// ほかの端に着く道が 2 本以上ある
        /// </summary>
        道が2本以上,

        /// <summary>
        /// 辿った k-mer が、自身の削った末尾でも着き先の手前でもない所で、配列群に出た
        /// </summary>
        ある配列に入った,

        /// <summary>
        /// 同じ塩基が長く続く k-mer (読み取りの作り物) に入った
        /// </summary>
        作り物の連なり,

        /// <summary>
        /// 進めた回数が上限を超えた
        /// </summary>
        打ち切り,

        /// <summary>
        /// 着いた端から逆に辿ると、同じ形で戻らない
        /// </summary>
        戻らない,
    }
}
