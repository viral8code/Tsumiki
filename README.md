# Tsumiki

**Tsumiki** は細菌のショートリード (シングルエンド / ペアエンド) 向けの de novo ゲノムアセンブラです。
信頼できる k-mer から de Bruijn グラフを組み、複数の k とペアの情報を使って contig・scaffold を作ります。

> [!CAUTION]
> Tsumiki は開発中の実験的なソフトウェアです。検証は細菌のショートリードに限られており、
> それ以外の条件 (真核生物、メタゲノムなど) での挙動は分かっていません。
> 結果を解析に使う場合は、QUAST などによる参照ゲノムとの比較で正しさを確認してください。

## 目次

- [動作環境](#動作環境)
- [インストール](#インストール)
- [クイックスタート](#クイックスタート)
- [結果の見方](#結果の見方)
- [ベンチマーク](#ベンチマーク)
- [入力](#入力)
- [よく使うオプション](#よく使うオプション)
- [主な出力](#主な出力)
- [ヒント](#ヒント)
- [詳しい説明](#詳しい説明)
- [ライセンス](#ライセンス)

## 動作環境

- Windows (x64)
- Linux (x64)：Ubuntu 24.04 で動作を確認しています。Release で配っている実行ファイルは glibc 2.34 以上が必要です (Ubuntu 22.04・Debian 12・RHEL 9 以降)
- Linux (arm64) / macOS：Release で実行ファイルを配っていますが、動作は確認していません

時間とメモリの目安として、2.8 Mb の細菌のペアエンド (深度 53 倍) を 4 コアの Linux で組むと、約 4 分、メモリは最大 1.4 GiB でした。下のベンチマークで最も大きい 5.7 Mb の細菌 (深度 113 倍) も、`-maxmem 8G` で組めています。

## インストール

### 実行ファイルを使う

1. [Releases](https://github.com/viral8code/Tsumiki/releases/latest) から、OS に合うファイルをダウンロードします (Windows は `win-x64.zip`、Linux は `linux-x64.tar.gz` で終わるもの)
2. 展開します。中身は実行ファイル 1 つで、.NET のインストールは要りません
3. 展開したフォルダで、次のコマンドを実行します。ヘルプが表示されれば準備完了です

Windows (PowerShell):

```powershell
.\Tsumiki.exe -h
```

Linux / macOS:

```bash
./Tsumiki -h
```

このあとの例は Windows の書き方です。Linux と macOS では、`.\Tsumiki.exe` を `./Tsumiki` に読み替えてください。

### ソースからビルドする

[.NET 11 SDK](https://dotnet.microsoft.com/download) と、C++ のツールチェーンが必要です。Windows では Visual Studio の「C++ によるデスクトップ開発」ワークロード、Ubuntu / Debian では `clang` と `zlib1g-dev` を入れてください。

```bash
git clone https://github.com/viral8code/Tsumiki.git
```

```bash
cd Tsumiki
```

`-r` には OS に合わせて `win-x64` か `linux-x64` を指定します。

```bash
dotnet publish Tsumiki.csproj -c Release -r win-x64 -o publish
```

C++ のツールチェーンがない場合は、`-p:PublishAot=false` を付けるとビルドできます。この場合は、実行に .NET 11 ランタイムが必要です。

```bash
dotnet publish Tsumiki.csproj -c Release -p:PublishAot=false -o publish
```

## クイックスタート

ペアエンドリード:

```powershell
.\Tsumiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out
```

シングルエンドリード:

```powershell
.\Tsumiki.exe -1 reads.fastq.gz -t out
```

スレッド数・メモリ・k を指定する例:

```powershell
.\Tsumiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -k 31,51,71 -th 16 -mem 4G -t out
```

完了すると `out/assembly.fasta` が最終的なアセンブリです。
出力先の `out` がすでにあると、結果が混ざらないように実行を中止します。別の名前を指定するか、`-rs` で[途中から再実行](docs/outputs.md#途中から再実行する)してください。

既定では前処理・エラー訂正・multi-k・局所ギャップ充填・ポリッシュなど主要な処理がすべて有効になっているため、通常は入力と出力先を指定するだけで十分です。

## 結果の見方

終わると、画面の最後にまとめが出ます。まず次の点を確かめてください。

- **合計の長さ**: 近い種のゲノムの大きさに近いか。大きく外れるときは、別の菌の混入か、リードの不足が考えられます
- **本数と N50**: N50 は、長い順に足していって全体の半分に届いたときの配列の長さです。ショートリードだけでは、同じ配列が何度も出てくる所で切れるので、染色体が 1 本に繋がらないのがふつうです
- **繋ぎ間違いの見込み**: 離れた所どうしを誤って繋いだ箇所の数の推定です。どこが疑わしいかは `assembly.junctions.tsv` にあり、誤りの方が起きやすい所で切った配列が `assembly.safe.fasta` です。切る所が無く、`assembly.fasta` と同じになるのがふつうです
- **「未達」や「完全長ではない」**: 染色体とプラスミドがどれも 1 本で閉じたかを調べた結果で、組み立ての失敗ではありません ([段階の意味](docs/outputs.md#完全長までの段階))

## ベンチマーク

完成ゲノムを参照に使える 19 データセット (生リード、トリミングなし) を、既定の設定で組んだ結果です。評価は [QUAST](https://quast.sourceforge.net/) 5.3.0 (`--min-contig 500`)、実行は 8 スレッド・`-maxmem 8G` です。

| データセット | 機器 | 誤結合 | 局所誤結合 | ゲノム被覆率 | NA50 | N50 | contig 数 | 総延長 | 深度 | GC% | 参照の配列本数 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli ATCC 25922 | MiSeq | 0 | 3 | 99.21% | 533,275 | 533,275 | 60 | 5,176,625 | 86x | 50.4 | 5 |
| K. pneumoniae ATCC BAA-2146 | MiSeq | 0 | 0 | 98.51% | 288,322 | 288,322 | 79 | 5,700,357 | 113x | 57.0 | 5 |
| L. innocua ATCC 33090 | MiSeq | 0 | 1 | 99.14% | 541,141 | 541,141 | 14 | 2,863,607 | 87x | 37.5 | 2 |
| S. Typhimurium ATCC 14028 | MiSeq | 0 | 0 | 98.70% | 458,870 | 458,870 | 45 | 4,906,094 | 61x | 52.2 | 2 |
| S. aureus ATCC 14458 | MiSeq | 0 | 0 | 98.56% | 876,130 | 876,230 | 34 | 2,881,308 | 43x | 32.8 | 5 |
| S. aureus ATCC 23235 | MiSeq | 0 | 3 | 98.92% | 415,556 | 415,556 | 18 | 2,761,353 | 52x | 32.9 | 2 |
| S. aureus ATCC 25923 | MiSeq | 0 | 0 | 98.95% | 330,410 | 330,410 | 27 | 2,773,129 | 71x | 32.8 | 2 |
| C. jejuni ATCC 33560 | NextSeq 2000 | 0 | 0 | 98.39% | 269,997 | 269,997 | 32 | 1,744,973 | 100x | 30.2 | 1 |
| C. lari ATCC 35221 | NextSeq 2000 | 0 | 1 | 98.76% | 212,164 | 212,164 | 25 | 1,495,858 | 100x | 29.8 | 1 |
| E. coli ATCC 25922 | NextSeq 2000 | 0 | 0 | 98.99% | 349,092 | 349,092 | 72 | 5,162,513 | 100x | 50.4 | 5 |
| K. pneumoniae KPC2 | NextSeq 2000 | 0 | 0 | 98.69% | 299,426 | 299,426 | 68 | 5,591,868 | 100x | 57.1 | 4 |
| K. variicola AJ292 | NextSeq 2000 | 0 | 0 | 99.27% | 1,464,707 | 1,464,815 | 25 | 5,410,862 | 100x | 57.6 | 1 |
| L. monocytogenes ATCC BAA-679 | NextSeq 2000 | 0 | 0 | 99.05% | 584,068 | 584,068 | 12 | 2,917,738 | 100x | 38.0 | 1 |
| L. welshimeri ATCC 35897 | NextSeq 2000 | 0 | 0 | 98.97% | 1,417,931 | 1,417,931 | 10 | 2,785,421 | 55x | 36.4 | 1 |
| S. enterica ATCC 10708 | NextSeq 2000 | 0 | 0 | 98.66% | 224,511 | 224,511 | 52 | 4,739,765 | 100x | 52.2 | 2 |
| V. parahaemolyticus ATCC 17802 | NextSeq 2000 | 0 | 0 | 98.59% | 521,268 | 521,268 | 46 | 5,076,605 | 100x | 45.3 | 2 |
| M. tuberculosis mc26030 | NextSeq 500 | 2 | 0 | 97.76% | 74,695 | 74,929 | 141 | 4,310,164 | 100x | 65.6 | 1 |
| S. dysgalactiae STG643 | NextSeq 500 | 1 | 0 | 94.47% | 44,156 | 44,156 | 139 | 2,084,735 | 100x | 39.5 | 1 |
| S. pyogenes EMM113 | NextSeq 500 | 0 | 0 | 97.51% | 102,113 | 102,113 | 46 | 1,749,779 | 100x | 38.3 | 1 |

リード長は、MiSeq が 2×251 bp、NextSeq 2000 と NextSeq 500 が 2×151 bp です。

データの出どころ、数字の読み方、再現方法は [docs/benchmark.md](docs/benchmark.md) にあります。

## 入力

- FASTQ 形式 (`.gz` 圧縮にも対応)
- ペアエンドの場合は R1 と R2 を別ファイルで渡し、両ファイルのリード順を揃えてください (インターリーブ形式には未対応)
- クオリティのオフセット (Phred+33 / +64) は自動判定します
- `N` などの曖昧塩基を含む領域は、k-mer カウントから除外されます

## よく使うオプション

全オプションと、同時に指定できない組み合わせは [docs/options.md](docs/options.md) にあります。`-h` でも確認できます。

| オプション | 説明 | 既定値 |
|---|---|---|
| `-1 <path>` | R1 (シングルエンドの場合はそのリード) の FASTQ。カンマ区切りで複数ライブラリを渡せます | **必須** |
| `-2 <path>` | R2 の FASTQ。`-1` と同じ順でカンマ区切り | なし |
| `-t <path>` | 出力ディレクトリ | `temp` |
| `-th <int>` | スレッド数 | 論理プロセッサ数 |
| `-mem <size>` | k-mer カウントに使うメモリの上限 (例: `512M`, `4G`) | 使えるメモリの 1/4 (`768M`〜`4G` の範囲) |
| `-maxmem <size>` | 実行全体のマネージドメモリ (GC のヒープ) の上限 (例: `16G`) | 上限なし |
| `-k <int[,int...]>` | k-mer 長 (奇数で、リード長より短く)。カンマ区切りで複数指定すると各 k で組んで最良の結果を選びます | リード長から自動選択 |
| `-mode <conservative\|normal\|bold>` | contig 同士をつなぐ積極性のプリセット。`conservative` は誤結合を減らし、`bold` はより長くつなぎます | `normal` |
| `-rs` | 既存の出力ディレクトリから再開する ([途中から再実行する](docs/outputs.md#途中から再実行する)) | 無効 |

## 主な出力

`-t` で指定したディレクトリに出力されます。通常は `assembly.fasta` を使います。

| ファイル | 内容 |
|---|---|
| `assembly.fasta` | 最終的なアセンブリ結果 |
| `assembly.short.fasta` | `assembly.fasta` から分けた配列。200 bp 未満のものと、500 bp 以上の配列に丸ごと含まれるもの ([短い配列](docs/outputs.md#短い配列)) |
| `assembly.control.fasta` | `assembly.fasta` から分けた、Illumina の対照の PhiX174 の配列。無ければ作られません ([対照の配列](docs/outputs.md#対照の配列-phix174)) |
| `assembly.safe.fasta` | `assembly.fasta` を、誤りの確率が 0.5 以上の継ぎ目で切ったもの。切る継ぎ目が無ければ `assembly.fasta` と同じ配列です |
| `assembly.junctions.tsv` | 継ぎ目ごとの、繋ぐ相手を誤っている確率 ([継ぎ目の誤り確率](docs/junctions.md)) |
| `assembly.final.gfa` | `assembly.fasta` と `assembly.short.fasta` の配列を、端どうしの重なりで結んだグラフ (GFA1)。[Bandage](https://rrwick.github.io/Bandage/) などで可視化できます |
| `Tsumiki.log` | 実行ログ (`-log` の設定に関係なく全ログを保存) |

ほかの出力ファイルは [docs/outputs.md](docs/outputs.md) にあります。

## ヒント

- **メモリ**: `-mem` は k-mer カウントのみの上限です。グラフ構築などで別途メモリを使うため、実際の使用量はこれより大きくなります。
- **実行時間**: multi-k は複数の k でアセンブリを繰り返すため時間がかかります。急ぐ場合は `-k 55` のように k を 1 つだけ指定してください。
- **k の選び方**: `-k` を指定する場合は、リード長より小さい値にしてください。
- **正しさの確認**: N50 が大きいことや、配列が環状と判定されたことだけでは、正しく組めた保証にはなりません。

## 詳しい説明

- [オプション](docs/options.md): 全オプション、処理の有効・無効、同時に指定できない組み合わせ
- [出力](docs/outputs.md): 出力ファイルの一覧と、途中から再実行する方法
- [継ぎ目の誤り確率](docs/junctions.md): `assembly.junctions.tsv` と `assembly.safe.fasta` の求め方、モデルの差し替え
- [ベンチマークの詳細](docs/benchmark.md): データの出どころ、数字の読み方、再現方法

## ライセンス

MIT License。詳細は [LICENSE.txt](LICENSE.txt) を参照してください。
