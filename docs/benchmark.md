# ベンチマークの詳細

[README のベンチマーク](../README.md#ベンチマーク) の表について、データの出どころ、数字の読み方、再現方法を書きます。

## データの出どころ

MiSeq の 7 株は BioProject PRJNA929966 のリードで、深度は元のままです。参照は同じ BioSample から組まれた完全長のアセンブリなので、読んだ株と参照の株の違いが入りません。参照との食い違いはそのまま組み立ての誤りとして数えられます。

NextSeq の 12 株は Hall et al. (2024, eLife) のデータ (BioProject PRJNA1042815・PRJNA1087001) で、リードのペアを乱数を使わずに等間隔で選び、100x に間引いて使っています。100x に届かない L. welshimeri だけは全リードです。参照は同じ DNA の抽出から読んだ ONT と Illumina のリードを Trycycler で組み、Polypolish と Pypolca で磨いて手で確かめた完全長のアセンブリで、こちらも読んだ株と参照の株の違いが入りません。

リードの run と参照のアセンブリの番号は次のとおりです。

| データセット | 機器 | リード (SRA) | 参照 |
|---|---|---|---|
| E. coli ATCC 25922 | MiSeq | SRR23290089 | GCA_028596225.1 |
| K. pneumoniae ATCC BAA-2146 | MiSeq | SRR23290086 | GCA_028596205.1 |
| L. innocua ATCC 33090 | MiSeq | SRR23290087 | GCA_028596125.1 |
| S. Typhimurium ATCC 14028 | MiSeq | SRR23290092 | GCA_028596185.1 |
| S. aureus ATCC 14458 | MiSeq | SRR23290091 | GCA_028596165.1 |
| S. aureus ATCC 23235 | MiSeq | SRR23290090 | GCA_028596145.1 |
| S. aureus ATCC 25923 | MiSeq | SRR23290088 | GCA_028596245.1 |
| C. jejuni ATCC 33560 | NextSeq 2000 | SRR26899120 | GCA_045689445.1 |
| C. lari ATCC 35221 | NextSeq 2000 | SRR26899115 | GCA_045689455.1 |
| E. coli ATCC 25922 | NextSeq 2000 | SRR26899128 | GCA_045288035.1 |
| K. pneumoniae KPC2 | NextSeq 2000 | SRR28370701 | GCA_045345375.1 |
| K. variicola AJ292 | NextSeq 2000 | SRR28370702 | GCA_045345325.1 |
| L. monocytogenes ATCC BAA-679 | NextSeq 2000 | SRR26899101 | GCA_045288145.1 |
| L. welshimeri ATCC 35897 | NextSeq 2000 | SRR26899109 | GCA_045689465.1 |
| S. enterica ATCC 10708 | NextSeq 2000 | SRR26899135 | GCA_045287905.1 |
| V. parahaemolyticus ATCC 17802 | NextSeq 2000 | SRR26899141 | GCA_045287955.1 |
| M. tuberculosis mc26030 | NextSeq 500 | SRR28370698 | GCA_045345655.1 |
| S. dysgalactiae STG643 | NextSeq 500 | SRR28370699 | GCA_045345565.1 |
| S. pyogenes EMM113 | NextSeq 500 | SRR28370700 | GCA_045345455.1 |

## 数字の読み方

参照の配列本数は染色体とプラスミドを合わせた本数です。どれも完成ゲノムで、参照の側に切れ目はありません。

NA50 は参照と食い違う場所で配列を切ってから数えた N50 です。N の列では切らないので、N を挟んで繋いだ配列も 1 本として数えます。局所誤結合は、離れた所どうしを繋ぐ誤りより小さい、近い所での配列の抜けや重複です。

## 再現方法

```powershell
.\Tsumiki.exe -1 <reads_1.fastq> -2 <reads_2.fastq> -th 8 -maxmem 8G -t <出力先>
```

```bash
quast.py -o <出力先> -r <参照.fna> --min-contig 500 <出力先>/assembly.fasta
```
