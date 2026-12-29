# ベンチマーク

完成ゲノムを参照に使える 19 データセット (生リード、トリミングなし) を、既定の設定で組んだ結果です。評価は [QUAST](https://quast.sourceforge.net/) 5.3.0 (`--min-contig 500`)、実行は 8 スレッド・`-maxmem 8G` です。

## 結果

| データセット | 機器 | 誤結合 | 局所誤結合 | ゲノム被覆率 | NA50 | N50 | contig 数 | 総延長 | 深度 | GC% | 参照の配列本数 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli ATCC 25922 | MiSeq | 0 | 3 | 99.21% | 533,275 | 533,275 | 60 | 5,176,141 | 86x | 50.4 | 5 |
| K. pneumoniae ATCC BAA-2146 | MiSeq | 0 | 0 | 98.51% | 288,322 | 288,322 | 79 | 5,700,357 | 113x | 57.0 | 5 |
| L. innocua ATCC 33090 | MiSeq | 0 | 1 | 99.14% | 541,141 | 541,141 | 14 | 2,863,607 | 87x | 37.5 | 2 |
| S. Typhimurium ATCC 14028 | MiSeq | 0 | 0 | 98.70% | 458,870 | 458,870 | 45 | 4,904,643 | 61x | 52.2 | 2 |
| S. aureus ATCC 14458 | MiSeq | 0 | 0 | 98.53% | 876,130 | 876,230 | 33 | 2,880,485 | 43x | 32.8 | 5 |
| S. aureus ATCC 23235 | MiSeq | 0 | 3 | 98.93% | 415,556 | 415,556 | 18 | 2,761,353 | 52x | 32.9 | 2 |
| S. aureus ATCC 25923 | MiSeq | 0 | 0 | 98.95% | 330,410 | 330,410 | 27 | 2,773,129 | 71x | 32.8 | 2 |
| C. jejuni ATCC 33560 | NextSeq 2000 | 0 | 0 | 98.39% | 269,997 | 269,997 | 32 | 1,744,973 | 100x | 30.2 | 1 |
| C. lari ATCC 35221 | NextSeq 2000 | 0 | 1 | 98.76% | 212,164 | 212,164 | 25 | 1,495,858 | 100x | 29.8 | 1 |
| E. coli ATCC 25922 | NextSeq 2000 | 0 | 0 | 98.99% | 349,092 | 349,092 | 72 | 5,162,513 | 100x | 50.4 | 5 |
| K. pneumoniae KPC2 | NextSeq 2000 | 0 | 0 | 98.69% | 299,426 | 299,426 | 68 | 5,591,867 | 100x | 57.1 | 4 |
| K. variicola AJ292 | NextSeq 2000 | 0 | 0 | 99.27% | 1,464,707 | 1,464,815 | 25 | 5,410,862 | 100x | 57.6 | 1 |
| L. monocytogenes ATCC BAA-679 | NextSeq 2000 | 0 | 0 | 99.05% | 584,068 | 584,068 | 12 | 2,917,738 | 100x | 38.0 | 1 |
| L. welshimeri ATCC 35897 | NextSeq 2000 | 0 | 0 | 98.97% | 1,417,931 | 1,417,931 | 10 | 2,785,421 | 55x | 36.4 | 1 |
| S. enterica ATCC 10708 | NextSeq 2000 | 0 | 0 | 98.66% | 224,511 | 224,511 | 52 | 4,739,765 | 100x | 52.2 | 2 |
| V. parahaemolyticus ATCC 17802 | NextSeq 2000 | 0 | 0 | 98.59% | 521,268 | 521,268 | 46 | 5,076,605 | 100x | 45.3 | 2 |
| M. tuberculosis mc26030 | NextSeq 500 | 2 | 0 | 97.75% | 74,695 | 74,929 | 141 | 4,310,085 | 100x | 65.6 | 1 |
| S. dysgalactiae STG643 | NextSeq 500 | 1 | 0 | 94.47% | 44,156 | 44,156 | 139 | 2,084,735 | 100x | 39.5 | 1 |
| S. pyogenes EMM113 | NextSeq 500 | 0 | 0 | 97.51% | 102,113 | 102,113 | 46 | 1,749,779 | 100x | 38.3 | 1 |

リード長は、MiSeq が 2×251 bp、NextSeq 2000 と NextSeq 500 が 2×151 bp です。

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

参照の配列本数は染色体とプラスミドを合わせた本数です。どれも完成ゲノムで、参照の側に切れ目はありません。表のデータセットは Tsumiki の調整にも使ったので、ほかのデータでは結果が悪くなることがあります。

NA50 は参照と食い違う場所で配列を切ってから数えた N50 です。N の列では切らないので、N を挟んで繋いだ配列も 1 本として数えます。局所誤結合は、離れた所どうしを繋ぐ誤りより小さい、近い所での配列の抜けや重複です。

## 再現方法

```powershell
.\Tsumiki.exe -1 <reads_1.fastq> -2 <reads_2.fastq> -th 8 -maxmem 8G -t <出力先>
```

```bash
quast.py -o <出力先> -r <参照.fna> --min-contig 500 <出力先>/assembly.fasta
```
