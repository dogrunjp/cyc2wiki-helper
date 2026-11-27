# cyc2wiki-helper

PlantCyc や BioCyc などで配布されている代謝パスウェイデータベース (PGDB) から、**QPX や PathVisio 3 でそのまま開ける
レイアウト済みのパスウェイダイアグラム (GPML 2013a)** を、**Docker コマンド 1 つ**で生成するツールです。

## このツールがすること

1. **GPML への変換** — 上流ツール Cyc_to_wiki をコンテナ内で実行し、
   PGDB のフラットファイル (`.dat`) を GPML 2021 形式のパスウェイダイアグラムに変換します。
2. **レイアウトの付与** — 本リポジトリのレイアウトエンジンが、パスウェイダイアグラムのノードと矢印を
   読みやすく配置し直します。
3. **GPML 2013a への版下げ** — QPX と PathVisio 3.3.0 (現行の安定版) が読める
   GPML 2013a 形式に変換し、XSD スキーマで検証します。
4. **環境構築は不要** — 上の処理には Java、Maven、Python などの環境が必要ですが、すべて
   Docker イメージに入っています。利用者が用意するのは Docker と PGDB データだけです。

```
PGDB .dat ──変換──▶ GPML 2021 ──レイアウト付与・版下げ──▶ <PWY>.layered.gpml (GPML 2013a) ──検証──▶ PASS/FAIL
          Cyc_to_wiki (上流)          レイアウトエンジン (本リポジトリ)                       libGPML XSD
```

> **なぜ版下げが必要か:** Cyc_to_wiki が出力する GPML 2021 は、QPX や PathVisio 3.3.0 では
> 読めません。GPML 2021 を直接表示するには開発版の PathVisio 4 (Java 11、ant が必要) を
> ビルドする必要があります。本ツールの出力 (GPML 2013a) ならその必要はありません。

## 入力: PGDB とは

**PGDB** (Pathway/Genome Database) は、Pathway Tools というソフトウェアが作る生物種ごとの
データベースです。AraCyc (シロイヌナズナ)、OryzaCyc (イネ)、PlantCyc (複数種) など、
PMN が配布するデータベースはそれぞれが 1 つの PGDB です。`data/` ディレクトリに入った
フラットファイル群 (`pathways.dat`、`reactions.dat`、`compounds.dat` など) として配布され、
**そのディレクトリが本ツールの入力になります**。データは
[PMN の Download ページ](https://plantcyc.org/downloads/) から入手してください
(ライセンス同意フォームの送信が必要です。無料で、商用利用も可能です)。

## クイックスタート

```bash
# 0. 準備
git clone https://github.com/dogrunjp/cyc2wiki-helper.git
cd cyc2wiki-helper

# 1. イメージを 1 回ビルド (ネットワークが必要: GitHub, Maven Central, Debian, PyPI)
docker build -f docker/Dockerfile -t cyc2wiki-helper .

# 2. PGDB を指定して実行 (例: OryzaCyc 9.0.0 を変換する場合)
#    /path/to/... と --db-version、--organism は自分のデータに合わせて書き換える
#    --user "$(id -u):$(id -g)" は書き換え不要 (実行時に自分のユーザー ID とグループ ID が自動で入る)
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro -v "$PWD/out/oryzacyc:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

`--user "$(id -u):$(id -g)"` は、コンテナ内の処理を自分のユーザー ID (UID) とグループ ID (GID)
で実行するための指定です。これにより、`out/` に書き出されるファイルの所有者が自分になります。
macOS でも Linux でも、この行は書き換えずにそのまま使えます。

- **Linux:** 指定しないとファイルが root の所有になり、削除や編集に `sudo` が必要になります。
- **macOS (Docker Desktop):** `id -u` は通常 `501`、`id -g` は `staff` グループの `20` になります
  (ユーザー ID と同じ番号ではありません)。Docker Desktop はマウントしたファイルを Mac の
  ユーザーの所有として扱うので、この指定がなくても所有権の問題は起きにくくなります。ただし、
  付けたままで問題はありません。

`--db-version` はマウントした PGDB のリリースバージョン、`--organism` はその PGDB が対象と
する生物種です。どちらも `pathways.dat` のヘッダと照合され、矛盾があると実行は停止します。
データ自身の記述は `cyc2wiki-helper dbinfo /data` で確認できます。全引数の説明は
[docker/README.ja.md](docker/README.ja.md#引数の説明) にあります。

## 出力

`/out` にマウントしたディレクトリ (上の例では `out/oryzacyc/`) に次のファイルが出力されます。

| パス | 内容 |
|---|---|
| `layout/<PWY>.layered.gpml` | **最終成果物。** レイアウト済みの GPML 2013a。QPX と PathVisio 3.3.0 で開けます |
| `gpml2021/individual_pathways/` | Cyc_to_wiki が出力した中間ファイル (GPML 2021) |
| `SUMMARY.tsv` | パスウェイごとの処理結果と検証結果 (PASS/FAIL) |
| `NOTICE.txt`, `RUN_INFO.txt`, ログ | ライセンス表示、実行条件の記録、実行ログ |

オプション、段ごとの実行方法 (`build`、`layout`、`validate` を個別に実行する方法)、出力構成の
詳細は [docker/README.ja.md](docker/README.ja.md) を参照してください。

## リポジトリ構成

| パス | 内容 |
|---|---|
| `docker/Dockerfile`, `docker/cyc2wiki` | イメージ定義とコンテナのエントリポイント (`run`, `build`, `layout`, `validate`, `downgrade`, `info`) |
| `docker/pom.xml`, `docker/java/` | libGPML の依存定義と、GPML 2021→2013a 版下げツール |
| `docker/NOTICE.md`, `docker/licenses/` | 第三者ライセンスの表示。同梱する上流変換ツールの AGPL-3.0 本文 |
| `poc/layered_layout/` | レイアウトエンジン (`layered_layout_cofarc_poc.py`)、一括実行、SVG プレビュー、XSD 検証。`README.md` にアルゴリズムの説明 |
| `poc/tools/build_pathways_guarded.py` | 空の `regulation.dat` でも落ちないようにした上流変換ツールの起動ランチャー |
| `.dockerignore`, `.gitattributes`, `.gitignore` | ビルドコンテキストのホワイトリスト。エントリポイントの改行を LF に固定。PGDB データ (`data/`) と出力 (`out/`) を git の対象外にする |

上流の変換ツール `Cyc_to_wiki` はこのリポジトリに**含まれません**。イメージのビルド時に
GitHub から固定コミットで clone します。PMN のデータも含まれないので、PGDB のフラット
ファイルは PMN のライセンスに従って各自で入手してください。

## ライセンス

本プロジェクトのコードは [MIT ライセンス](LICENSE) で提供します。第三者ソフトウェアおよび PMN データにはそれぞれの
ライセンスが適用されます。詳細は [docker/NOTICE.md](docker/NOTICE.md) を参照してください。
