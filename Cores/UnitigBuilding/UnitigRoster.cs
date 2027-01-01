using Tsumiki.Commons;
using Tsumiki.Models.UnitigBuilding;
using Tsumiki.Utilities;

namespace Tsumiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 信頼できる k-mer 集合のいまの unitig の一覧。k-mer を外すたびに呼び直すと、変わった所だけを walk し直す
    /// </summary>
    /// <param name="p_kmerインデックス">信頼できる k-mer 集合 (一覧を作り始めたあとは、外すことだけができる)</param>
    internal sealed class UnitigRoster(TrustedKmerIndex p_kmerインデックス)
    {
        #region 内部変数

        /// <summary>
        /// k が奇数か (自分の逆相補と同じ k-mer が無いので、両端の開始点が 1 対 1 に決まる)
        /// </summary>
        private readonly bool _Is奇数k = (p_kmerインデックス.A_k長 & 1) == 1;

        /// <summary>
        /// 前に一覧を作ったときの開始点 (小さい順)
        /// </summary>
        private List<int> _開始点群 = [];

        /// <summary>
        /// 開始点ごとの unitig
        /// </summary>
        private 走査済みUnitig?[] _unitig群 = [];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// いまの集合の unitig を、開始点の順に、逆相補どうしは先に出る方だけ返す
        /// </summary>
        /// <returns></returns>
        public 走査済みUnitig[] Get_いまの一覧()
        {
            var l_前の開始点群 = this._開始点群;
            var l_前のunitig群 = this._unitig群;
            this._開始点群 = p_kmerインデックス.Get_開始点一覧();
            this._unitig群 = new 走査済みUnitig?[this._開始点群.Count];
            if (this._Is奇数k)
            {
                this.V_引き継ぐ(l_前の開始点群, l_前のunitig群);
            }

            this.V_走査_残り();
            return this._Is奇数k ? this.Get_先に出る方() : this.Get_異なる配列();
        }

        /// <summary>
        /// 最後に一覧を作ったときの開始点を、塩基 ID 列で返す
        /// </summary>
        /// <returns></returns>
        public List<byte[]> Get_開始kmer一覧()
        {
            return [.. this._開始点群.Select(p_kmerインデックス.Get_塩基列_向き)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 前の一覧のうち、k-mer を外しておらず、両端が今も開始点の unitig を引き継ぐ<br/>
        /// 途中の k-mer の続きは中の k-mer だけで決まるので、両端が開始点のままなら walk し直しても同じになる
        /// </summary>
        /// <param name="p_前の開始点群">前の一覧の開始点 (小さい順)</param>
        /// <param name="p_前のunitig群">開始点ごとの unitig</param>
        private void V_引き継ぐ(List<int> p_前の開始点群, 走査済みUnitig?[] p_前のunitig群)
        {
            var l_前の番号 = 0;
            for (var l_番号 = 0; l_番号 < this._開始点群.Count; l_番号++)
            {
                var l_開始点 = this._開始点群[l_番号];
                while (l_前の番号 < p_前の開始点群.Count && p_前の開始点群[l_前の番号] < l_開始点)
                {
                    l_前の番号++;
                }

                if (l_前の番号 == p_前の開始点群.Count)
                {
                    return;
                }

                if (p_前の開始点群[l_前の番号] == l_開始点 && p_前のunitig群[l_前の番号] is { A_Is外した: false, A_反対の開始点: not 走査済みUnitig.C_無し } l_unitig && this._開始点群.BinarySearch(l_開始点 == l_unitig.A_開始点 ? l_unitig.A_反対の開始点 : l_unitig.A_開始点) >= 0)
                {
                    this._unitig群[l_番号] = l_unitig;
                }
            }
        }

        /// <summary>
        /// まだ unitig の決まっていない開始点から並列に walk する (k が奇数なら、反対の開始点の分も 1 度で済ませる)
        /// </summary>
        private void V_走査_残り()
        {
            p_kmerインデックス.V_用意_隣の印();
            var l_着手済み = new int[this._開始点群.Count];
            _ = Parallel.For(0, this._開始点群.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) }, () => new UnitigWalk(p_kmerインデックス), (i, _, l_walk) =>
            {
                if (this._unitig群[i] is not null || Interlocked.Exchange(ref l_着手済み[i], 1) != 0)
                {
                    return l_walk;
                }

                var l_開始点 = this._開始点群[i];
                var (l_塩基列, l_平均カバレッジ, l_反対の開始点) = l_walk.Get_塩基列(l_開始点);
                var l_反対の番号 = this._Is奇数k ? this._開始点群.BinarySearch(l_反対の開始点) : -1;
                if (l_反対の番号 < 0)
                {
                    this._unitig群[i] = new 走査済みUnitig(l_塩基列, l_平均カバレッジ, l_開始点, 走査済みUnitig.C_無し);
                    return l_walk;
                }

                var l_unitig = l_開始点 <= l_反対の開始点 ? new 走査済みUnitig(l_塩基列, l_平均カバレッジ, l_開始点, l_反対の開始点) : new 走査済みUnitig([.. Util.V_逆相補(l_塩基列)], l_平均カバレッジ, l_反対の開始点, l_開始点);
                this._unitig群[i] = l_unitig;
                if (Interlocked.Exchange(ref l_着手済み[l_反対の番号], 1) == 0)
                {
                    this._unitig群[l_反対の番号] = l_unitig;
                }

                return l_walk;
            }, static _ => { });
        }

        /// <summary>
        /// 両端の開始点のうち、先に出る方の向きの unitig だけを並べる (両端から同時に walk したときは、1 つにそろえる)
        /// </summary>
        /// <returns></returns>
        private 走査済みUnitig[] Get_先に出る方()
        {
            List<走査済みUnitig> l_結果 = new((this._開始点群.Count / 2) + 1);
            for (var l_番号 = 0; l_番号 < this._開始点群.Count; l_番号++)
            {
                var l_unitig = this._unitig群[l_番号]!;
                if (l_unitig.A_開始点 != this._開始点群[l_番号])
                {
                    continue;
                }

                l_結果.Add(l_unitig);
                if (l_unitig.A_反対の開始点 != 走査済みUnitig.C_無し)
                {
                    this._unitig群[this._開始点群.BinarySearch(l_unitig.A_反対の開始点)] = l_unitig;
                }
            }

            return [.. l_結果];
        }

        /// <summary>
        /// 配列もその逆相補も、まだ出ていない unitig だけを並べる
        /// </summary>
        /// <returns></returns>
        private 走査済みUnitig[] Get_異なる配列()
        {
            List<走査済みUnitig> l_結果 = [];
            HashSet<string> l_既出 = [];
            foreach (var l_unitig in this._unitig群)
            {
                var l_配列 = UnitigWalk.Get_文字列(l_unitig!.A_塩基列);
                if (l_既出.Add(l_配列))
                {
                    _ = l_既出.Add(Util.V_逆相補(l_配列));
                    l_結果.Add(l_unitig);
                }
            }

            return [.. l_結果];
        }

        #endregion
    }
}
