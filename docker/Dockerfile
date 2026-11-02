#
# cyc2wiki pipeline image: PlantCyc/BioCyc .dat  ->  GPML2021  ->  re-laid-out GPML2013a
#
#   stage 1  build     upstream Cyc_to_wiki (AGPL-3.0, pinned SHA) via the external
#                      empty-regulation guard          -> GPML2021
#   stage 3  layout    poc/layered_layout (this repo)  -> <PWY>.layered.gpml (GPML2013a)
#   verify   validate  libGPML XSD validation of every emitted file
#   optional downgrade GPML2021 -> GPML2013a (Convert2013a), kept for PathVisio 3.x users
#
# Build (context = repository root, so poc/ can be copied):
#   docker build -f docker/Dockerfile -t cyc2wiki-helper .
# Run (PMN data is NEVER baked in; mount it):
#   docker run --rm --user "$(id -u):$(id -g)" \
#     -v /path/to/oryzacyc/9.0.0/data:/data:ro -v "$PWD/out:/out" \
#     cyc2wiki-helper run /data /out --db-version 9.0.0
#
# Licensing: see NOTICE.md (copied to /opt/cyc2wiki/NOTICE.md in the image).

ARG UPSTREAM_REPO=https://github.com/pathway-lod/Cyc_to_wiki.git
ARG UPSTREAM_SHA=729a6d113689a7a236eb4c4bb7ff391516e75b87
ARG LIBGPML_VERSION=4.0.3

# ---------------------------------------------------------------------------
# java: resolve libGPML + transitive jars from Maven Central, compile the two
# small tools (Convert2013a, ValidateGpmlDir) against them.
# ---------------------------------------------------------------------------
FROM maven:3.9-eclipse-temurin-17 AS java
ARG LIBGPML_VERSION
WORKDIR /build
COPY docker/pom.xml pom.xml
RUN mvn -B -q -Dlibgpml.version="${LIBGPML_VERSION}" \
        dependency:copy-dependencies -DoutputDirectory=/build/libs \
 && ls /build/libs
COPY docker/java/Convert2013a.java poc/layered_layout/ValidateGpmlDir.java src/
RUN javac -cp "libs/*" -d classes src/*.java

# ---------------------------------------------------------------------------
# upstream: pin the Cyc_to_wiki converter at one commit. The clone is kept
# byte-for-byte pristine (no patches; behaviour changes live in poc/tools).
# Its .git is retained (single shallow commit) so the tool's own run.metadata
# records the real SHA. The 139 MB sample output_gpml/ tree is sparse-excluded.
# ---------------------------------------------------------------------------
FROM debian:bookworm-slim AS upstream
ARG UPSTREAM_REPO
ARG UPSTREAM_SHA
RUN apt-get update \
 && apt-get install -y --no-install-recommends git ca-certificates \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/cyc2wiki
RUN git init -q Cyc_to_wiki \
 && cd Cyc_to_wiki \
 && git remote add origin "${UPSTREAM_REPO}" \
 && git fetch -q --depth 1 origin "${UPSTREAM_SHA}" \
 && git sparse-checkout set --no-cone '/*' '!/output_gpml' \
 && git -c advice.detachedHead=false checkout -q FETCH_HEAD \
 && test "$(git rev-parse HEAD)" = "${UPSTREAM_SHA}" \
 && test -z "$(git status --porcelain)" \
 && test ! -e output_gpml \
 && echo "${UPSTREAM_SHA}" > /opt/cyc2wiki/UPSTREAM_SHA

# ---------------------------------------------------------------------------
# runtime: Python 3.12 (both Python stages) + JRE 17 (libGPML tools) + git
# (upstream provenance) + librsvg (optional PNG previews).
# ---------------------------------------------------------------------------
FROM python:3.12-slim-bookworm
ARG UPSTREAM_REPO
ARG UPSTREAM_SHA
ARG LIBGPML_VERSION
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        openjdk-17-jre-headless git librsvg2-bin \
 && rm -rf /var/lib/apt/lists/* \
 # the container may run as any host UID (--user); let git read the clone anyway
 && git config --system safe.directory '*'
# the upstream converter's only third-party dependency (environment.yml)
RUN pip install --no-cache-dir chardet==5.2.0

WORKDIR /opt/cyc2wiki
COPY --from=upstream /opt/cyc2wiki/Cyc_to_wiki/ Cyc_to_wiki/
COPY --from=upstream /opt/cyc2wiki/UPSTREAM_SHA UPSTREAM_SHA
COPY --from=java /build/libs/     java/libs/
COPY --from=java /build/classes/  java/classes/
# this repository's code — listed file by file, matching the .dockerignore whitelist
# (a directory-level `COPY poc/` works too but trips BuildKit's CopyIgnoredFile check)
COPY poc/tools/build_pathways_guarded.py poc/tools/
COPY poc/layered_layout/batch_layout.py \
     poc/layered_layout/layered_layout_cofarc_poc.py \
     poc/layered_layout/gpml2svg.py \
     poc/layered_layout/ValidateGpmlDir.java \
     poc/layered_layout/README.md \
     poc/layered_layout/
COPY docker/licenses/ licenses/
COPY docker/NOTICE.md NOTICE.md
COPY LICENSE LICENSE
COPY docker/cyc2wiki /usr/local/bin/cyc2wiki
# strip CR in case the source was checked out with CRLF line endings (Windows git
# autocrlf); a CRLF shebang would make the entrypoint unrunnable in the container
RUN sed -i 's/\r$//' /usr/local/bin/cyc2wiki \
 && chmod 0755 /usr/local/bin/cyc2wiki \
 && printf 'upstream_repo=%s\nupstream_sha=%s\nlibgpml=%s\n' \
        "${UPSTREAM_REPO}" "${UPSTREAM_SHA}" "${LIBGPML_VERSION}" > IMAGE_INFO

ENV CYC2WIKI_HOME=/opt/cyc2wiki \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1
ENTRYPOINT ["cyc2wiki"]
CMD ["help"]
