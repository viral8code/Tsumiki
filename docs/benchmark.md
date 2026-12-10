# ベンチマークの詳細

[README のベンチマーク](../README.md#ベンチマーク) の表について、データの出どころ、数字の読み方、再現方法を書きます。

## データの出どころ

MiSeq の 7 株は BioProject PRJNA929966 のリードで、深度は元のままです。参照は同じ BioSample から組まれた完全長のアセンブリなので、読んだ株と参照の株の違いが入りません。参照との食い違いはそのまま組み立ての誤りとして数えられます。

NextSeq の 12 株は Hall et al. (2024, eLife) のデータ (BioProject PRJNA1042815・PRJNA1087001) で、リードのペアを乱数を使わずに等間隔で選び、100x に間引いて使っています。100x に届かない L. welshimeri だけは全リードです。参照は同じ DNA の抽出から読んだ ONT と Illumina のリードを Trycycler で組み、Polypolish と Pypolca で磨いて手で確かめた完全長のアセンブリで、こちらも読んだ株と参照の株の違いが入りません。

## 数字の読み方

参照の配列本数は染色体とプラスミドを合わせた本数です。どれも完成ゲノムで、参照の側に切れ目はありません。

NA50 は参照と食い違う場所で配列を切ってから数えた N50 です。

## 再現方法

```bash
Tsumiki.exe -1 <reads_1.fastq> -2 <reads_2.fastq> -mg -th 8 -maxmem 8G -t <出力先>
```

```bash
quast.py -o <出力先> -r <参照.fna> --min-contig 500 <出力先>/assembly.fasta
```
