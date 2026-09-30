# cyc2wiki-helper

日本語版: [README.ja.md](README.ja.md)

Turns PlantCyc / BioCyc pathway flat files (`.dat`) into re-laid-out pathway
diagrams in GPML (WikiPathways / PathVisio format), inside one Docker image:

```
PGDB .dat ──build──▶ GPML2021 ──layout──▶ <PWY>.layered.gpml (GPML2013a) ──validate──▶ PASS/FAIL
           Cyc_to_wiki (upstream)     layout engine (this repo)          libGPML XSD
```

A **PGDB** (Pathway/Genome Database) is the per-organism database produced by the
Pathway Tools software — AraCyc (Arabidopsis), OryzaCyc (rice), PlantCyc
(multi-species) and the other PMN databases are each one PGDB. It is distributed
as a set of flat files (`pathways.dat`, `reactions.dat`, `compounds.dat`, …) in a
`data/` directory; that directory is this tool's input.

## Quick start

```bash
# 1. build the image once (needs network: GitHub, Maven Central, Debian, PyPI)
docker build -f docker/Dockerfile -t cyc2wiki-helper .

# 2. run on one organism's PGDB (flat files obtained from PMN, https://plantcyc.org/)
#    example: OryzaCyc 9.0.0 — set --db-version / --organism to match YOUR data
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro -v "$PWD/out/oryzacyc:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

`--db-version` is the release version of the mounted PGDB and `--organism` the
species it describes; both are checked against the `pathways.dat` header and a
contradiction stops the run. `cyc2wiki-helper dbinfo /data` shows what the data
says about itself. Every argument is explained in
[docker/README.md](docker/README.md#arguments).

Outputs land in `out/layout/*.layered.gpml` with `SUMMARY.tsv`, `NOTICE.txt`,
logs and `RUN_INFO.txt`. Full usage, options, per-stage commands and the output
layout are in [docker/README.md](docker/README.md).

## Repository layout

| Path | What |
|---|---|
| `docker/Dockerfile`, `docker/cyc2wiki` | image definition and the container entrypoint (`run`, `build`, `layout`, `validate`, `downgrade`, `info`) |
| `docker/pom.xml`, `docker/java/` | libGPML dependency manifest and the GPML2021→2013a downgrade tool |
| `docker/NOTICE.md`, `docker/licenses/` | third-party licence notice; AGPL-3.0 text for the bundled upstream converter |
| `poc/layered_layout/` | the layout engine (`layered_layout_cofarc_poc.py`), batch driver, SVG previewer, XSD validator; `README.md` explains the algorithm |
| `poc/tools/build_pathways_guarded.py` | launcher for the upstream converter that survives an empty `regulation.dat` |
| `.dockerignore`, `.gitattributes`, `.gitignore` | build-context whitelist; LF line endings for the entrypoint; keeps PGDB data (`data/`) and outputs (`out/`) out of git |

The upstream converter `Cyc_to_wiki` is **not** in this repository: the Dockerfile
clones it from GitHub at a pinned commit during the image build. No PMN data is
included either; obtain PGDB flat files from PMN under their licence.
