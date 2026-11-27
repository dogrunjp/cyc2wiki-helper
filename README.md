# cyc2wiki-helper

日本語版: [README.ja.md](README.ja.md)

A tool that turns metabolic pathway databases (PGDBs), such as those distributed
by PlantCyc and BioCyc, into **laid-out pathway diagrams in GPML 2013a that open
directly in QPX and PathVisio 3**, with **a single Docker command**.

## What it does

1. **Converts to GPML** — runs the upstream tool Cyc_to_wiki inside the container
   to turn PGDB flat files (`.dat`) into pathway diagrams in GPML 2021.
2. **Adds a layout** — the layout engine in this repository rearranges the
   diagram's nodes and arrows so they are easy to read.
3. **Downgrades to GPML 2013a** — converts the result to GPML 2013a, which QPX and
   PathVisio 3.3.0 (the current stable release) can read, and validates it
   against the XSD schema.
4. **No environment setup** — these steps need Java, Maven, Python and more, but
   all of it is inside the Docker image. You only need Docker and your PGDB data.

```
PGDB .dat ──convert──▶ GPML 2021 ──layout + downgrade──▶ <PWY>.layered.gpml (GPML 2013a) ──validate──▶ PASS/FAIL
          Cyc_to_wiki (upstream)     layout engine (this repo)                            libGPML XSD
```

> **Why downgrade?** The GPML 2021 files that Cyc_to_wiki writes cannot be read by
> QPX or PathVisio 3.3.0. Viewing GPML 2021 directly means building the
> development version of PathVisio 4 (which needs Java 11 and Ant). This tool's
> output (GPML 2013a) avoids that.

## Input: what is a PGDB?

A **PGDB** (Pathway/Genome Database) is a per-organism database produced by the
Pathway Tools software. AraCyc (Arabidopsis), OryzaCyc (rice), PlantCyc
(multi-species) and the other databases distributed by PMN are each one PGDB.
A PGDB is distributed as a set of flat files (`pathways.dat`, `reactions.dat`,
`compounds.dat`, …) in a `data/` directory; **that directory is this tool's
input**. Get the data from the
[PMN Download page](https://plantcyc.org/downloads/) (you need to submit a
licence agreement form; the licence is free, including for commercial use).

## Quick start

```bash
# 0. Preparation
git clone https://github.com/dogrunjp/cyc2wiki-helper.git
cd cyc2wiki-helper

# 1. Build the image once (needs network: GitHub, Maven Central, Debian, PyPI)
docker build -f docker/Dockerfile -t cyc2wiki-helper .

# 2. Run on a PGDB (example: converting OryzaCyc 9.0.0)
#    Change /path/to/..., --db-version and --organism to match your data
#    Leave --user "$(id -u):$(id -g)" as is (your user ID and group ID are filled in at run time)
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro -v "$PWD/out/oryzacyc:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

`--user "$(id -u):$(id -g)"` runs the processing inside the container as your own
user ID (UID) and group ID (GID), so the files written to `out/` are owned by you.
The line works unchanged on both macOS and Linux.

- **Linux:** without it, the files are owned by root and you need `sudo` to
  delete or edit them.
- **macOS (Docker Desktop):** `id -u` is usually `501` and `id -g` is `20`, the
  `staff` group (not the same number as your user ID). Docker Desktop treats
  mounted files as owned by your Mac user, so ownership problems are unlikely
  even without this option, but keeping it does no harm.

`--db-version` is the release version of the mounted PGDB and `--organism` the
species it describes; both are checked against the `pathways.dat` header, and a
contradiction stops the run. `cyc2wiki-helper dbinfo /data` shows what the data
says about itself. Every argument is explained in
[docker/README.md](docker/README.md#arguments).

## Output

The following are written to the directory mounted at `/out` (`out/oryzacyc/` in
the example above).

| Path | What |
|---|---|
| `layout/<PWY>.layered.gpml` | **The final output.** Laid-out GPML 2013a that opens in QPX and PathVisio 3.3.0 |
| `gpml2021/individual_pathways/` | Intermediate files (GPML 2021) written by Cyc_to_wiki |
| `SUMMARY.tsv` | Per-pathway processing and validation results (PASS/FAIL) |
| `NOTICE.txt`, `RUN_INFO.txt`, logs | Licence notice, record of the run conditions, run logs |

Options, per-stage commands (running `build`, `layout` and `validate`
separately) and the full output layout are in [docker/README.md](docker/README.md).

## Repository layout

| Path | What |
|---|---|
| `docker/Dockerfile`, `docker/cyc2wiki` | image definition and the container entrypoint (`run`, `build`, `layout`, `validate`, `downgrade`, `info`) |
| `docker/pom.xml`, `docker/java/` | libGPML dependency manifest and the GPML 2021→2013a downgrade tool |
| `docker/NOTICE.md`, `docker/licenses/` | third-party licence notice; AGPL-3.0 text for the bundled upstream converter |
| `poc/layered_layout/` | the layout engine (`layered_layout_cofarc_poc.py`), batch driver, SVG previewer, XSD validator; `README.md` explains the algorithm |
| `poc/tools/build_pathways_guarded.py` | launcher for the upstream converter that survives an empty `regulation.dat` |
| `.dockerignore`, `.gitattributes`, `.gitignore` | build-context whitelist; LF line endings for the entrypoint; keeps PGDB data (`data/`) and outputs (`out/`) out of git |

The upstream converter `Cyc_to_wiki` is **not** in this repository: the Dockerfile
clones it from GitHub at a pinned commit during the image build. No PMN data is
included either; obtain PGDB flat files from PMN under their licence.

## License

This project's code is licensed under the [MIT License](LICENSE).
Third-party software and PMN data retain their respective licences; see [docker/NOTICE.md](docker/NOTICE.md).
