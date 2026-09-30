# Third-party and licensing notice for the `cyc2wiki-helper` image

This image bundles code under several licences. It contains **no PMN/PlantCyc
data**; the PGDB flat files are mounted at run time and the GPML the image emits
is a *derived* database that stays under the PMN data licence (see below).

## 1. Upstream converter — `Cyc_to_wiki` (stage 1)

- Source: https://github.com/pathway-lod/Cyc_to_wiki
- Pinned commit: `729a6d113689a7a236eb4c4bb7ff391516e75b87` (`/opt/cyc2wiki/UPSTREAM_SHA`)
- Licence: **GNU AGPL-3.0** for the code (full text: `/opt/cyc2wiki/licenses/AGPL-3.0.txt`);
  the upstream `LICENSE.txt` in the clone is the PMN *data* licence that applies to
  its sample outputs.
- Modification: **none**. The clone at `/opt/cyc2wiki/Cyc_to_wiki` is byte-for-byte
  the pinned commit (its `.git` is retained so `run.metadata.txt` records the SHA).
  The sample `output_gpml/` tree is sparse-excluded from the checkout; nothing else
  is removed or changed.
- Corresponding source: the converter is pure Python, so the complete source is the
  copy shipped in the image, plus the public repository above.

## 2. External guard — `poc/tools/build_pathways_guarded.py` (stage 1 launcher)

Imports the upstream modules and replaces one function at run time so a PGDB with
an empty `regulation.dat` does not abort the build. It executes in the same
process as the AGPL-3.0 converter, so the *combination* (this launcher + the
converter) is an AGPL-3.0 work whenever it is distributed; the launcher's own
licence is the project licence (section 3), which must be AGPL-compatible
(permissive licences such as MIT/Apache-2.0 are).

## 3. Layout engine and project tools — `poc/`, `docker/` (stage 3, glue)

`batch_layout.py`, `layered_layout_cofarc_poc.py`, `gpml2svg.py`,
`ValidateGpmlDir.java`, `Convert2013a.java`, the `cyc2wiki` entrypoint and the
Dockerfile. The layout engine is standalone: it reads `.dat` and GPML *files*
only and imports nothing from `Cyc_to_wiki`, so it is not a derivative of the
AGPL code.
Licence: **not yet declared** — the project owners will assign one (see the
repository `README.md`). Until a `LICENSE` file is added, treat this code as
all-rights-reserved: use within the receiving project is intended, redistribution
is not yet granted.

## 4. Java libraries (validation and optional downgrade)

Resolved from Maven Central at image build time (`docker/pom.xml`), stored under
`/opt/cyc2wiki/java/libs/`. Licences as declared in each artefact’s POM:

| Artefact | Version | Licence |
|---|---|---|
| org.pathvisio:org.pathvisio.libgpml | 4.0.3 | Apache-2.0 |
| org.bridgedb:org.bridgedb, .bio, .rdb | 3.0.20 | Apache-2.0 |
| org.apache.servicemix.bundles:org.apache.servicemix.bundles.jdom | 2.0.6.1_1 | Apache-2.0 bundle of JDOM (JDOM licence, BSD-style) |
| org.apache.derby:derby, derbyclient, derbyshared, derbytools | 10.15.2.0 | Apache-2.0 |
| org.apache.commons:commons-collections4 / commons-lang | 4.4 / 2.6 | Apache-2.0 |

Deliberately **excluded**: `com.mysql:mysql-connector-j` (GPL-2.0, unused JDBC
driver pulled transitively by BridgeDb; its own dependency `protobuf-java` drops
out with it) and `junit`/`hamcrest` (test scope). The exact jar set is listed by
`ls /opt/cyc2wiki/java/libs`.

## 5. Runtime base

`python:3.12-slim-bookworm` (Debian 12 packages under their respective licences);
`openjdk-17-jre-headless` (GPL-2.0 with Classpath exception); `git` (GPL-2.0);
`librsvg2-bin` (LGPL-2.1+); Python package `chardet` (LGPL-2.1+).

## 6. Data licence of the OUTPUT

Every GPML this image emits is a modified copy of a PMN database (AraCyc, PlantCyc,
OryzaCyc, …) and is governed by the **PMN Open Database License**
(`/opt/cyc2wiki/Cyc_to_wiki/LICENSE.txt`, https://plantcyc.org/?webform=license-agreement).
When redistributing outputs you must (i) identify the source database, (ii) keep
its copyright notices and author lists, and (iii) state the modifications made
(here: layout coordinates and node cloning). Stage 3 writes a `NOTICE.txt` next to
its output for this purpose.
