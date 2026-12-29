# Tsumiki

**Tsumiki** は細菌向けの de novo ゲノムアセンブラです。Illumina のショートリード (シングルエンド / ペアエンド) を渡すと、参照ゲノムなしで細菌のゲノムを組み立てます。

- k やカットオフなどの設定はリードから自動で決めます
- 前処理から仕上げの塩基の修正まで、1 つのコマンドで済みます
- 配列の継ぎ目ごとに、繋ぐ相手を誤っている確率を書き出します

> [!CAUTION]
> Tsumiki は開発中の実験的なソフトウェアです。検証は細菌のショートリードに限られており、真核生物やメタゲノムなどでの挙動は分かっていません。
> 結果を解析に使う場合は、QUAST などによる参照ゲノムとの比較で正しさを確認してください。

## 動作環境

- Windows (x64)
- Linux (x64)：Ubuntu 24.04 で動作を確認しています。Releases で配っている実行ファイルは glibc 2.34 以上が必要です (Ubuntu 22.04・Debian 12・RHEL 9 以降)
- Linux (arm64) / macOS：Releases で実行ファイルを配っていますが、動作は確認していません

2.8 Mb の細菌のペアエンド (深度 53 倍) を 4 コアの Linux で組むと、約 4 分、メモリは最大 1.4 GiB でした。5.7 Mb の細菌 (深度 113 倍) も、`-maxmem 8G` で組めています。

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

### ソースからビルドする

[.NET 11 SDK](https://dotnet.microsoft.com/download) が必要です。

```bash
git clone https://github.com/viral8code/Tsumiki.git
```

```bash
cd Tsumiki
```

```bash
dotnet publish Tsumiki.csproj -c Release -p:PublishAot=false -o publish
```

`publish` フォルダに実行ファイルができます。次のコマンドでヘルプが表示されれば準備完了です。

```powershell
.\publish\Tsumiki.exe -h
```

.NET なしで動く実行ファイルを作るには、`-p:PublishAot=false` の代わりに `-r win-x64` か `-r linux-x64` を付けます。この場合は C++ のツールチェーンも要ります (Windows は Visual Studio の「C++ によるデスクトップ開発」、Ubuntu / Debian は `clang` と `zlib1g-dev`)。

## 使い方

このあとの例は Windows の書き方で、`Tsumiki.exe` のあるフォルダで実行します。Linux と macOS では `.\Tsumiki.exe` を `./Tsumiki` に読み替えてください。

ペアエンド:

```powershell
.\Tsumiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out
```

シングルエンド:

```powershell
.\Tsumiki.exe -1 reads.fastq.gz -t out
```

スレッド数とメモリの上限を決める:

```powershell
.\Tsumiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -th 8 -maxmem 8G -t out
```

`-t` は出力先です。同じ名前のディレクトリがすでにあると、実行を中止します。途中で止まった実行は、`-rs` を付けると[続きから再開](docs/outputs.md#途中から再実行する)できます。

## 結果の見方

組み上がった配列は `out/assembly.fasta` にあります。終わると、画面の最後に結果のまとめが出ます。

```text
[Result] 終わりました。最終アセンブリ: out/assembly.fasta
[Result]   500 bp 以上の配列: 18 本、合計 2,761,353 bp、N50 415,556 bp、最長 1,022,799 bp
[Result]   繋ぎ間違いの見込み: 0.2 か所 (内訳は assembly.junctions.tsv)
[Result]   環に閉じた配列: 1 本 (ショートリードだけでは、染色体が 1 本に繋がらないのがふつうです)
```

まず次の点を見てください。

- 合計の長さ: 近い種のゲノムの大きさに近いか。大きく外れるときは、別の菌の混入か、リードの不足が考えられます
- 本数と N50: N50 は、長い順に足していって全体の半分に届いたときの配列の長さです。同じ配列が何度も出てくる所で切れるので、染色体は複数の配列に分かれるのがふつうです
- 繋ぎ間違いの見込み: 離れた所どうしを誤って繋いだ箇所の数の推定です。誤りの方が起きやすい継ぎ目で切った配列は `assembly.safe.fasta` にあります

ほかの出力ファイルと、完全長かどうかの判定は [出力](docs/outputs.md) にあります。

## 精度

完成ゲノムと比べられる 19 データセットを既定の設定で組むと、17 データセットで誤結合が 0 か所でした。ゲノム被覆率は 94.47〜99.27% です。この 19 データセットは Tsumiki の調整にも使ったので、ほかのデータでは結果が悪くなることがあります。データセットごとの結果は [ベンチマーク](docs/benchmark.md) にあります。

## 詳しい説明

- [オプション](docs/options.md)：入力の形式、全オプションと既定値
- [出力](docs/outputs.md)：出力ファイルの一覧、完全長までの段階、途中からの再実行
- [継ぎ目の誤り確率](docs/junctions.md)：確率の求め方と、モデルの差し替え
- [ベンチマーク](docs/benchmark.md)：データセットごとの結果、データの出どころ、再現方法

## ライセンス

[MIT](LICENSE.txt)
