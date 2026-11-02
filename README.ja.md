# cyc2wiki-helper

PlantCyc / BioCyc の経路フラットファイル (`.dat`) から、レイアウトを組み直した経路図を
GPML 形式 (WikiPathways / PathVisio の形式) で生成するツールです。処理は 1 つの Docker
イメージで完結します。

```
PGDB .dat ──build──▶ GPML2021 ──layout──▶ <PWY>.layered.gpml (GPML2013a) ──validate──▶ PASS/FAIL
           Cyc_to_wiki (上流)          レイアウトエンジン (本リポジトリ)              libGPML XSD
```

**PGDB** (Pathway/Genome Database) は、Pathway Tools というソフトウェアが作る生物種
ごとのデータベースです。AraCyc (シロイヌナズナ)、OryzaCyc (イネ)、PlantCyc (複数種)
など PMN が配布するデータベースは、それぞれが 1 つの PGDB です。`data/` ディレクトリに
入ったフラットファイル群 (`pathways.dat`、`reactions.dat`、`compounds.dat` など) として
配布され、**そのディレクトリが本ツールの入力になります**。

## クイックスタート

**現在の安定版のPathVision 3.3.0はGPML2013a形式に対応していますが、Cyc_to_wiki
および本レポジトリのCyc2wiki-helperが出力するGPML2021形式のファイルを読むことができません。**


Cyc_to_wikiが出力したGPML2021形式のファイルは```out/<organism_name>/gpml2021/individual_pathways```に出力されますが現在最新のPathVisio3.3.0では読むことができません。GPML2021を直接表示したい場合は、java11のインストール、antのインストール、開発版のPathViso4のインストールなどが必要です。

本リポジトリでレイアウトを与えてGPML2013a形式に変換したファイルは、レポジトリ内の
**```out/<organism_name>/gpml2021/layout```に出力され**こちらのファイルはPathVision3.3.0で表示することができます。


```bash
# 0. 準備
git clone https://github.com/dogrunjp/cyc2wiki-helper.git
cd cyc2wiki-helper

# 1. イメージ を 1 回ビルド (ネットワークが必要: GitHub, Maven Central, Debian, PyPI)
docker build -f docker/Dockerfile -t cyc2wiki-helper .
## この段階ではコンテナは上がっていません

# 2. 生物種 1 つの PGDB で実行 (フラットファイルは PMN https://plantcyc.org/ から入手)
#    OryzaCyc 9.0.0 の例。--db-version と --organism は自分のデータに合わせて書き換える
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro -v "$PWD/out/oryzacyc:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

`--db-version` はマウントした PGDB のリリースバージョン、`--organism` はその PGDB が対象と
する生物種です。どちらも `pathways.dat` のヘッダと照合され、矛盾があると実行は停止します。
データ自身の記述は `cyc2wiki-helper dbinfo /data` で確認できます。全引数の説明は
[docker/README.ja.md](docker/README.ja.md#引数の説明) にあります。

出力は `out/layout/*.layered.gpml` と `SUMMARY.tsv`、`NOTICE.txt`、ログ、`RUN_INFO.txt`
です。オプション、段ごとの実行方法、出力構成の詳細は
[docker/README.ja.md](docker/README.ja.md) を参照してください。

## リポジトリ構成

| パス | 内容 |
|---|---|
| `docker/Dockerfile`, `docker/cyc2wiki` | イメージ定義とコンテナのエントリポイント (`run`, `build`, `layout`, `validate`, `downgrade`, `info`) |
| `docker/pom.xml`, `docker/java/` | libGPML の依存定義と、GPML2021→2013a 版下げツール |
| `docker/NOTICE.md`, `docker/licenses/` | 第三者ライセンスの表示。同梱する上流変換ツールの AGPL-3.0 本文 |
| `poc/layered_layout/` | レイアウトエンジン (`layered_layout_cofarc_poc.py`)、一括実行、SVG プレビュー、XSD 検証。`README.md` にアルゴリズムの説明 |
| `poc/tools/build_pathways_guarded.py` | 空の `regulation.dat` でも落ちないようにした上流変換ツールの起動ランチャー |
| `.dockerignore`, `.gitattributes`, `.gitignore` | ビルドコンテキストのホワイトリスト。エントリポイントの改行を LF に固定。PGDB データ (`data/`) と出力 (`out/`) を git の対象外にする |

上流の変換ツール `Cyc_to_wiki` はこのリポジトリに**含まれません**。イメージのビルド時に
GitHub から固定コミットで clone します。PMN のデータも含まれないので、PGDB のフラット
ファイルは PMN のライセンスに従って各自で入手してください。

## ライセンス

本プロジェクトのコードは [MIT ライセンス](LICENSE) で提供します。
Copyright (c) 2026 Naoya Oec。第三者ソフトウェアおよび PMN データにはそれぞれの
ライセンスが適用されます。詳細は [docker/NOTICE.md](docker/NOTICE.md) を参照してください。
