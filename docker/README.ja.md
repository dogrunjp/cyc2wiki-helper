# cyc2wiki パイプラインイメージ

Docker が動くマシンなら、以下の一連の処理を 1 つのコンテナで実行できます。

```
PGDB フラットファイル (.dat) ──build──▶ GPML2021 ──layout──▶ <PWY>.layered.gpml (GPML2013a) ──validate──▶ PASS/FAIL
        (マウント)             Cyc_to_wiki          poc/layered_layout                            libGPML XSD
```

| 段 | ツール | イメージ内の場所 |
|---|---|---|
| build | 上流 `Cyc_to_wiki` @ `729a6d1` (AGPL-3.0)。無改変。`regulation.dat` が空でも落ちないガード経由で起動 | `/opt/cyc2wiki/Cyc_to_wiki`, `/opt/cyc2wiki/poc/tools` |
| layout | 本プロジェクトの階層・環状レイアウトエンジン | `/opt/cyc2wiki/poc/layered_layout` |
| validate | libGPML 4.0.3 上の `ValidateGpmlDir` | `/opt/cyc2wiki/java` |
| downgrade (任意) | `Convert2013a`。PathVisio 3.x 向けに GPML2021 → GPML2013a | `/opt/cyc2wiki/java` |

実行環境は Python 3.12 + JRE 17 + git + librsvg です。PMN のデータはイメージに含まれません。

**PGDB** (Pathway/Genome Database) は、Pathway Tools というソフトウェアが作る生物種
ごとのデータベースです。AraCyc (シロイヌナズナ)、OryzaCyc (イネ)、PlantCyc (複数種)
など PMN が配布するデータベースは、それぞれが 1 つの PGDB です。`data/` ディレクトリに
入ったフラットファイル群 (`pathways.dat`、`reactions.dat`、`compounds.dat` など) として
配布され、そのディレクトリが本ツールの入力になります。

## ビルド

リポジトリ直下で実行します (ビルドコンテキストに `poc/` を含める必要があるため)。

```bash
docker build -f docker/Dockerfile -t cyc2wiki-helper .
```

ビルド時引数 (既定値を表示):

```bash
docker build -f docker/Dockerfile -t cyc2wiki-helper \
  --build-arg UPSTREAM_SHA=729a6d113689a7a236eb4c4bb7ff391516e75b87 \
  --build-arg LIBGPML_VERSION=4.0.3 .
```

ビルドにはネットワーク接続が必要です (上流 clone のため GitHub、libGPML のため Maven Central、パッケージのため Debian と PyPI)。実行時には何も取得しません。

## 実行

PGDB の `data/` ディレクトリを読み取り専用で、出力先ディレクトリを書き込み可能でマウントします。出力ファイルの所有者を自分にするため、自分の UID で実行してください。

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro \
  -v "$PWD/out:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

これは OryzaCyc 9.0.0 の例です。**`--db-version` と `--organism` は、マウントする PGDB に
合わせて必ず書き換えてください** ([引数の説明](#引数の説明) を参照)。データと矛盾する
ラベルを指定すると実行は停止します。

`run` の出力:

```
out/
├── gpml2021/individual_pathways/*.gpml   段1 の出力 (段3 の注釈継承元でもある)
├── layout/<PWY>.layered.gpml             成果物 (GPML2013a)
├── layout/SUMMARY.tsv                    経路ごとの状態、ノード数、相互作用数
├── layout/NOTICE.txt                     派生データに対する PMN の出所表示
├── logs/01-build.log 02-layout.log 03-validate.log
└── RUN_INFO.txt                          入力 PGDB の素性 (ヘッダ由来)、適用したラベル、所要時間、イメージの来歴、検証結果
```

Windows (PowerShell や cmd) では `--user "$(id -u):$(id -g)"` の部分を省いてください。これは bash の構文で、Docker Desktop for Windows ではバインドマウントに UID の対応付けは不要です。イメージはアーキテクチャに依存せず、同じ Dockerfile が amd64 でも arm64 でもビルドできます。

いずれかの段が失敗した場合、または生成ファイルのどれかが XSD 検証に失敗した場合、終了コードは非ゼロになります。

## 引数の説明

### `docker run` の行に書くもの

| 部分 | 意味 |
|---|---|
| `--rm` | 実行終了時にコンテナを削除する (出力はマウントしたディレクトリに残り、コンテナ内には残らない) |
| `--user "$(id -u):$(id -g)"` | 自分のユーザーで実行し、出力ファイルの所有者を自分にする (Windows では省く) |
| `-v <ホスト側の PGDB data ディレクトリ>:/data:ro` | 入力。PGDB の `data/` ディレクトリ、つまり `pathways.dat`、`reactions.dat`、`compounds.dat`、`genes.dat`、`proteins.dat`、`pubs.dat`、`regulation.dat` が直下にあるディレクトリを、読み取り専用で `/data` にマウントする |
| `-v <ホスト側の出力ディレクトリ>:/out` | 結果の書き出し先。生物種ごとに別のディレクトリを使うこと。経路 ID は PGDB 間で重複するため、同じ場所に出すと上書きされる |
| `cyc2wiki-helper` | ビルド時に `-t` で付けたイメージ名 |
| `run /data /out …` | サブコマンドとその引数 (下記)。`/data` と `/out` は 2 つのマウントの*コンテナ側*のパス |

### `run <data_dir> <out_root> [オプション]`

| 引数 | 必須 | 指定するもの | 省略時 |
|---|---|---|---|
| `<data_dir>` | 必須 | マウントした PGDB `data/` ディレクトリのコンテナ側パス (例では `/data`) | — |
| `<out_root>` | 必須 | マウントした出力ディレクトリのコンテナ側パス (`/out`) | — |
| `--db-version V` | 任意 | **マウントした PGDB のリリースバージョン**。AraCyc 18.0.2 なら `18.0.2`、OryzaCyc 9.0.0 なら `9.0.0`。段1 の各 GPML、`run.metadata.txt`、`layout/NOTICE.txt` の出所表示に書き込まれる | `pathways.dat` のヘッダにある `Version:` の値 |
| `--organism "名前"` | 任意 | **その PGDB が対象とする生物種の学名**。例: `"Arabidopsis thaliana"`、`"Oryza sativa"`。再レイアウトした全 GPML の `Organism` 属性 (PathVisio や WikiPathways で生物種として表示される値) に書き込まれる。空白を含むので引用符で囲む | 元データの値をそのまま使う (多くは `Viridiplantae`) |
| `--include-reactions` | 任意 | フラグ。段1 で、どの経路にも属さない反応ごとの GPML2021 も出力する (`gpml2021/individual_reactions/`)。経路図の作成には不要 | 出力しない |
| `--limit N` | 任意 | 整数。先頭 N 経路だけを再レイアウトする (動作確認用)。段1 は全経路をビルドする | 全経路 |
| `--png` | 任意 | フラグ。再レイアウトした各 GPML の隣に `<経路ID>.png` も出力する (時間がかかる) | 出力しない |
| `--allow-mismatch` | 任意 | フラグ。`--db-version` や `--organism` が `pathways.dat` のヘッダと食い違っていても実行する (下記参照) | 指定なしでは段1 の前に停止する |

**2 つのラベルは、マウントしたデータを正しく表す値にしてください。** パイプラインは
何かを書き出す前に `pathways.dat` のヘッダ (`# Organism:`、`# Version:`) を読み、
`--db-version` または `--organism` がそれと矛盾する場合はエラーで停止します。たとえば
AraCyc のデータに `--db-version 9.0.0 --organism "Oryza sativa"` を付けた場合です。
PGDB が自分自身をどう記述しているかは次のコマンドで確認できます。

```bash
docker run --rm -v /path/to/pgdb/data:/data:ro cyc2wiki-helper dbinfo /data
# db=aracyc
# version=18.0.2
# organism=Arabidopsis thaliana col
# filename=/pgdbs/aracyc/18.0.2/data/pathways.dat
```

系統名などの接尾辞は問題になりません (`"Arabidopsis thaliana"` はヘッダの
`Arabidopsis thaliana col` と一致扱い)。`--allow-mismatch` は食い違いが意図的な場合
だけ使ってください。リリースによってはファイルのヘッダに古いバージョンが残っています
(PlantCyc 17.0.0 のファイルは `Version: 16.1.1`)。その場合は
`--db-version 17.0.0 --allow-mismatch` が正しい指定です。ヘッダの Organism が学名では
ない複数種の PGDB (`PlantCyc`) では、`--organism` にどの値を指定しても照合対象になりません。

### 段ごとのサブコマンド

| サブコマンド | 引数 |
|---|---|
| `build <data_dir> <out_dir> [フラグ]` | 段1 のみ。`<out_dir>` の直下に `individual_pathways/` ができる。フラグは上流の `build_pathways.py` に渡される: `--db-version V`、`--include-reactions`、`--pathway-id ID` (1 経路のみ)、`--reaction-id ID`。加えて `--allow-mismatch` |
| `layout <data_dir> <donor_dir> <out_dir> [オプション]` | 段3 のみ。`<donor_dir>` は注釈の継承元となる段1 の `individual_pathways/` ディレクトリ (GPML2021 または GPML2013a)。オプション: `--organism`、`--db-version`、`--limit`、`--png`、`--allow-mismatch` |
| `validate <dir>` | `<dir>` 以下の全 `*.gpml` を XSD 検証する。全件合格のときだけ終了コード 0 |
| `downgrade <in> <out>` | 任意。`<in>` と `<out>` は両方ファイルか両方ディレクトリ。GPML2021 を GPML2013a に変換する |
| `dbinfo <data_dir>` | `pathways.dat` のヘッダから読んだ PGDB 名、バージョン、生物種を表示する |
| `info` | イメージの来歴 (上流コミット、libGPML、Python、Java のバージョン) を表示する |

実行例 (それぞれ先頭に `docker run --rm --user "$(id -u):$(id -g)" -v … cyc2wiki-helper` を付けます):

```bash
cyc2wiki build     /data /out/gpml2021 --db-version 9.0.0 [--include-reactions]
cyc2wiki layout    /data /out/gpml2021/individual_pathways /out/layout [--organism X] [--limit N]
cyc2wiki validate  /out/layout
cyc2wiki downgrade /out/gpml2021/individual_pathways /out/gpml2013a   # 任意
cyc2wiki dbinfo    /data
cyc2wiki info
```

## 補足

- 段1 の出力 (GPML2021) は、上流ツールが集合型を使っているため、ノードや引用文献の並び順が実行ごとに変わることがあります。段3 が生成するレイアウト座標と注釈は決定的で、同じ入力からは同じ結果が得られます。
- 段2 (downgrade) は通常の運用では不要です。段3 は GPML2021 を直接読み、GPML2013a を出力します。上流の格子レイアウト図を PathVisio 3.x で開きたい場合にだけ使ってください。
