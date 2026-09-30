# cyc2wiki pipeline image

日本語版: [README.ja.md](README.ja.md)

One container that runs the whole chain on any machine with Docker:

```
PGDB flat files (.dat)  ──build──▶  GPML2021  ──layout──▶  <PWY>.layered.gpml (GPML2013a)  ──validate──▶  PASS/FAIL
      (mounted)          Cyc_to_wiki          poc/layered_layout                       libGPML XSD
```

| Stage | Tool | Where it lives in the image |
|---|---|---|
| build | upstream `Cyc_to_wiki` @ `729a6d1` (AGPL-3.0), unmodified, launched through the empty-`regulation.dat` guard | `/opt/cyc2wiki/Cyc_to_wiki`, `/opt/cyc2wiki/poc/tools` |
| layout | this project's layered/ring layout engine | `/opt/cyc2wiki/poc/layered_layout` |
| validate | `ValidateGpmlDir` on libGPML 4.0.3 | `/opt/cyc2wiki/java` |
| downgrade (optional) | `Convert2013a`, GPML2021 → GPML2013a for PathVisio 3.x | `/opt/cyc2wiki/java` |

Runtime: Python 3.12 + JRE 17 + git + librsvg. No PMN data is inside the image.

A **PGDB** (Pathway/Genome Database) is the per-organism database produced by the
Pathway Tools software — AraCyc (Arabidopsis), OryzaCyc (rice), PlantCyc
(multi-species) and the other PMN databases are each one PGDB. It is distributed
as a set of flat files (`pathways.dat`, `reactions.dat`, `compounds.dat`, …) in a
`data/` directory; that directory is this tool's input.

## Build

From the repository root (the build context must include `poc/`):

```bash
docker build -f docker/Dockerfile -t cyc2wiki-helper .
```

Build-time arguments (defaults shown):

```bash
docker build -f docker/Dockerfile -t cyc2wiki-helper \
  --build-arg UPSTREAM_SHA=729a6d113689a7a236eb4c4bb7ff391516e75b87 \
  --build-arg LIBGPML_VERSION=4.0.3 .
```

The build needs network access (GitHub for the upstream clone, Maven Central for
libGPML, Debian/PyPI for packages). Nothing is fetched at run time.

## Run

Mount the PGDB `data/` directory read-only and an output directory, and run as your
own UID so the outputs are owned by you:

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v /path/to/oryzacyc/9.0.0/data:/data:ro \
  -v "$PWD/out:/out" \
  cyc2wiki-helper run /data /out --db-version 9.0.0 --organism "Oryza sativa"
```

The example is for OryzaCyc 9.0.0. **Change `--db-version` and `--organism` to match
the PGDB you mount** (see [Arguments](#arguments)); the run refuses labels that
contradict the data.

`run` produces:

```
out/
├── gpml2021/individual_pathways/*.gpml   stage-1 output (also the annotation donor)
├── layout/<PWY>.layered.gpml             deliverable, GPML2013a
├── layout/SUMMARY.tsv                    per-pathway status / node / interaction counts
├── layout/NOTICE.txt                     PMN attribution for the derived data
├── logs/01-build.log 02-layout.log 03-validate.log
└── RUN_INFO.txt                          source PGDB (from the header), labels applied, elapsed time, image provenance, validation result
```

On Windows (PowerShell / cmd) drop the `--user "$(id -u):$(id -g)"` part — it is
bash syntax, and Docker Desktop for Windows needs no UID mapping for bind mounts.
The image is architecture-neutral: the same Dockerfile builds on amd64 and arm64.

The exit status is non-zero if any stage fails or any emitted file fails XSD validation.

## Arguments

### What goes on the `docker run` line

| Part | Meaning |
|---|---|
| `--rm` | delete the container when the run ends (outputs live in the mounted directory, not in the container) |
| `--user "$(id -u):$(id -g)"` | run as your own user so output files belong to you (omit on Windows) |
| `-v <host PGDB data dir>:/data:ro` | the input. Mount the PGDB's `data/` directory — the one that directly contains `pathways.dat`, `reactions.dat`, `compounds.dat`, `genes.dat`, `proteins.dat`, `pubs.dat`, `regulation.dat` — read-only at `/data` |
| `-v <host output dir>:/out` | where results are written. Use a separate directory per organism: pathway IDs repeat across PGDBs and would overwrite each other |
| `cyc2wiki-helper` | the image name given at build time (`-t`) |
| `run /data /out …` | the sub-command and its arguments, described below. `/data` and `/out` are the *container-side* paths of the two mounts |

### `run <data_dir> <out_root> [options]`

| Argument | Required | What to give | Default when omitted |
|---|---|---|---|
| `<data_dir>` | yes | container path of the mounted PGDB `data/` directory (`/data` in the examples) | — |
| `<out_root>` | yes | container path of the mounted output directory (`/out`) | — |
| `--db-version V` | no | the **release version of the PGDB you mounted**, e.g. `18.0.2` for AraCyc 18.0.2, `9.0.0` for OryzaCyc 9.0.0. Written into each stage-1 GPML, `run.metadata.txt`, and the source attribution in `layout/NOTICE.txt` | the `Version:` in the `pathways.dat` header |
| `--organism "Name"` | no | the **scientific name of the species this PGDB describes**, e.g. `"Arabidopsis thaliana"`, `"Oryza sativa"`. Written as the `Organism` attribute of every re-laid-out GPML (what PathVisio / WikiPathways show as the species). Quote it: it contains a space | the value from the source data is kept, typically `Viridiplantae` |
| `--include-reactions` | no | flag. Stage 1 additionally writes one GPML2021 per reaction that belongs to no pathway (`gpml2021/individual_reactions/`). Not needed for the pathway diagrams | off |
| `--limit N` | no | integer. Re-lay out only the first N pathways — for a quick smoke test. Stage 1 still builds everything | all pathways |
| `--png` | no | flag. Also write `<PWY>.png` next to each re-laid-out GPML (slower) | off |
| `--allow-mismatch` | no | flag. Proceed even though `--db-version` / `--organism` contradict the `pathways.dat` header (see below) | off: the run stops before stage 1 |

**The two labels must describe the data you mounted.** Before anything is written,
the pipeline reads the header of `pathways.dat` (`# Organism:`, `# Version:`) and
stops with an error if `--db-version` or `--organism` contradicts it — for example
AraCyc data labelled `--db-version 9.0.0 --organism "Oryza sativa"`. To see what a
PGDB says about itself:

```bash
docker run --rm -v /path/to/pgdb/data:/data:ro cyc2wiki-helper dbinfo /data
# db=aracyc
# version=18.0.2
# organism=Arabidopsis thaliana col
# filename=/pgdbs/aracyc/18.0.2/data/pathways.dat
```

A strain suffix is fine (`"Arabidopsis thaliana"` matches header
`Arabidopsis thaliana col`). Use `--allow-mismatch` only when the difference is
intended: some releases ship files whose header carries an older version (PlantCyc
17.0.0 files say `Version: 16.1.1`), so `--db-version 17.0.0 --allow-mismatch` is
correct there. A multi-species PGDB whose header organism is a bare name
(`PlantCyc`) accepts any `--organism`.

### Per-stage sub-commands

| Sub-command | Arguments |
|---|---|
| `build <data_dir> <out_dir> [flags]` | stage 1 only. `<out_dir>` receives `individual_pathways/` directly. Flags are passed to the upstream `build_pathways.py`: `--db-version V`, `--include-reactions`, `--pathway-id ID` (one pathway), `--reaction-id ID`; plus `--allow-mismatch` |
| `layout <data_dir> <donor_dir> <out_dir> [opts]` | stage 3 only. `<donor_dir>` is a stage-1 `individual_pathways/` directory whose annotations are inherited (GPML2021, or GPML2013a). Options: `--organism`, `--db-version`, `--limit`, `--png`, `--allow-mismatch` |
| `validate <dir>` | XSD-validate every `*.gpml` under `<dir>`; exit 0 only if all pass |
| `downgrade <in> <out>` | optional. `<in>`/`<out>` are both files or both directories; converts GPML2021 to GPML2013a |
| `dbinfo <data_dir>` | print the PGDB name, version and organism read from the `pathways.dat` header |
| `info` | print image provenance (upstream commit, libGPML, Python, Java versions) |

Examples (prefix each with `docker run --rm --user "$(id -u):$(id -g)" -v … cyc2wiki-helper`):

```bash
cyc2wiki build     /data /out/gpml2021 --db-version 9.0.0 [--include-reactions]
cyc2wiki layout    /data /out/gpml2021/individual_pathways /out/layout [--organism X] [--limit N]
cyc2wiki validate  /out/layout
cyc2wiki downgrade /out/gpml2021/individual_pathways /out/gpml2013a   # optional
cyc2wiki dbinfo    /data
cyc2wiki info
```
