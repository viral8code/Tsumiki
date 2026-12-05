namespace Tsumiki.Models.Scaffolding
{
    /// <summary>
    /// 2 コピーの反復のうち、残った入口と出口を消去法で繋ぐ候補 (EliminationJoiner)<br/>
    /// 入口と出口は、型の順向きに合わせた向き付きの片 (片 i の順向きが 2i、逆相補が 2i+1)
    /// </summary>
    /// <param name="A_型">反復そのものの片の番号</param>
    /// <param name="A_入口">残った入口</param>
    /// <param name="A_出口">残った出口</param>
    /// <param name="A_繋がった入口">すでにギャップで繋がっている組の入口</param>
    /// <param name="A_繋がった出口">すでにギャップで繋がっている組の出口</param>
    internal readonly record struct 消去法の候補(int A_型, int A_入口, int A_出口, int A_繋がった入口, int A_繋がった出口);
}
