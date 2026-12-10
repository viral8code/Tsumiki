# 出力

`-t` で指定したディレクトリに出力されます。

| ファイル | 内容 |
|---|---|
| `assembly.fasta` | **最終的なアセンブリ結果。通常はこれを使います** |
| `scaffolds.fasta` | scaffold 配列 (ポリッシュ前) |
| `contigs.fasta` | contig 配列 (scaffolding 前) |
| `unitigs.fasta` | unitig 配列 |
| `assembly.agp` | `assembly.fasta` の構成 (AGP v2.1)。推定した長さのギャップは種類 `N`、リードのペアで繋がるが重なりを確かめられなかった箇所は `N` を 100 個並べて種類 `U` (長さ不明) と記します |
| `assembly.gfa` | アセンブリグラフ (GFA1)。[Bandage](https://rrwick.github.io/Bandage/) などで可視化できます |
| `assembly.report.json` | 配列統計と各種検証結果 |
| `assembly.ambiguous.tsv` | 曖昧さが残った箇所の一覧 |
| `assembly.unsupported.tsv` | リードによる裏付けが得られなかった区間の一覧 |
| `assembly.junctions.tsv` | 継ぎ目ごとの、繋ぐ相手を誤っている確率 ([継ぎ目の誤り確率](junctions.md)) |
| `assembly.safe.fasta` | `assembly.fasta` を、誤りの確率が 0.5 以上の継ぎ目で切ったもの |
| `assembly.provenance.json` | 実行時の設定・入力ファイルのハッシュなどの記録 |
| `Tsumiki.log` | 実行ログ (`-log` の設定に関係なく全ログを保存) |

このほか、k ごとの途中結果 (`k31/` など) や検証用のファイルが作られます。不要であれば `-rt` で自動削除できます。

## 途中から再実行する

出力先にすでにディレクトリがある場合、結果が混ざるのを防ぐため実行を中止します。
途中で止まった実行を再開する場合は、同じ入力とオプションに `-rs` を付けて実行します。前処理・エラー訂正の結果と、最後まで終わっている k のアセンブリを再利用し、止まった k から続けます。

```bash
Tsumiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out -rs
```

入力ファイル・設定・Tsumiki の版が変わっている場合、該当する処理は自動的にやり直されます。
k のアセンブリは前から順に再利用し、1 つでもやり直した k があれば、それより後の k もやり直します (後の k は前の k の結果を引き継いでいるため)。
