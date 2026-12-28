namespace Tsumiki.Models.Preprocessing
{
    /// <summary>
    /// 全長で完全に一致するリードを置いた、片の上の範囲 (向きは問わない)
    /// </summary>
    /// <param name="A_片番号"></param>
    /// <param name="A_開始">リードが覆う範囲の、片の上の開始位置</param>
    /// <param name="A_長さ">リードの長さ</param>
    internal readonly record struct リードの置き場所(int A_片番号, int A_開始, int A_長さ);
}
