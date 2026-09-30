#!/usr/bin/env python3
"""
Batch-generate the layered/ring layout GPML for EVERY pathway in a PlantCyc PGDB.

Reuses the production layout engine's build/emit_gpml (single source of truth),
in-process (no per-pathway subprocess) so all ~535 pathways generate in well under
a minute. The engine is layered_layout_cofarc_poc (see ENGINE below): it supersedes
layered_layout_poc as the deliverable generator — it recovers complex-subunit
enzyme genes (incl. deeply nested super-complexes), carries the correctness fixes
from the 2337-pathway audit (no backbone severance, no dropped-reaction gene loss),
and renders PMN-style cofactor arcs.

Usage:
  python3 batch_layout.py [DATA_DIR] [OUT_DIR] [--png] [--limit N]

Defaults (development-workspace layout; pass both paths explicitly elsewhere —
the Docker image's `cyc2wiki layout` always does):
  DATA_DIR = <repo>/Cyc_to_wiki/data/oryzacyc/9.0.0/data
  OUT_DIR  = ./all_gpml   (relative to this script)
  --png    also rasterise each pathway to PNG (needs gpml2svg.py + rsvg-convert; slow)
  --limit  only the first N pathways (for a quick smoke test)

Outputs, in OUT_DIR:
  <PWY-ID>.layered.gpml   one GPML2013a file per pathway
  SUMMARY.tsv             pathway_id, status, n_nodes, n_interactions, ring_size
  NOTICE.txt              PMN Open Database License attribution (the GPML is a
                          derivative of the PlantCyc DB — PMN data licence, see below)

NOTE: the emitted GPML is a modified copy of the PlantCyc/PMN database and is
governed by the PMN Open Database License (https://plantcyc.org/?webform=license-agreement;
a copy ships with the upstream converter as Cyc_to_wiki/LICENSE.txt), not the code
license. Identify the source DB, keep its copyright/author lists, and state the
modification (layout coordinates) when redistributing.
"""
from __future__ import annotations
import argparse
import importlib.util
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path, PurePosixPath

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

# Reuse the current production layout engine as a module (single source of truth).
# cofarc supersedes layered_layout_poc / multianchor / optlayout as the deliverable
# generator; those remain as prototype stepping stones in the development workspace
# and are not shipped.
ENGINE = "layered_layout_cofarc_poc.py"
_engine_name = Path(ENGINE).stem
_spec = importlib.util.spec_from_file_location(_engine_name, HERE / ENGINE)
poc = importlib.util.module_from_spec(_spec)
sys.modules[_engine_name] = poc            # let the engine resolve its own module name if needed
_spec.loader.exec_module(poc)


def pathway_ids(data_dir: Path) -> list[str]:
    text = poc.read_text(data_dir / "pathways.dat")
    return [ln[len("UNIQUE-ID - "):].strip()
            for ln in text.splitlines() if ln.startswith("UNIQUE-ID - ")]


def pgdb_header(data_dir: Path) -> dict[str, str]:
    """Identify the PGDB from the comment header of pathways.dat.

    Pathway Tools writes e.g.
        # Filename: /pgdbs/aracyc/18.0.2/data/pathways.dat
        # Organism: Arabidopsis thaliana col
        # Database: NIL
        # Version: 18.0.2
    The host directory name is NOT reliable (inside a container the data is just
    mounted at /data), so the header is the source of truth for attribution.
    Returns db / version / organism / filename ('' when absent).
    """
    info = {"db": "", "version": "", "organism": "", "filename": ""}
    try:
        with open(data_dir / "pathways.dat", "rb") as fh:
            head = fh.read(8192).decode("latin-1")
    except OSError:
        return info
    fields: dict[str, str] = {}
    for ln in head.splitlines():
        if not ln.startswith("#"):
            if ln.strip():
                break                       # first data line: header is over
            continue
        m = re.match(r"#\s*(Filename|Organism|Database|Version)\s*:\s*(.*)$", ln)
        if m:
            fields.setdefault(m.group(1).lower(), m.group(2).strip())
    info["filename"] = fields.get("filename", "")
    info["version"] = fields.get("version", "")
    info["organism"] = fields.get("organism", "")
    db = fields.get("database", "")
    if db.upper() in ("", "NIL"):           # AraCyc/PlantCyc leave Database as NIL
        parts = PurePosixPath(info["filename"]).parts
        db = parts[-4] if len(parts) >= 4 and parts[-2] == "data" else ""
    info["db"] = db
    return info


def organism_conflict(given: str | None, header: str) -> bool:
    """True when --organism contradicts the header's species.

    Only a binomial header ("Arabidopsis thaliana col") is checked; a multi-species
    PGDB whose header organism is a bare name ("PlantCyc") cannot contradict anything.
    A strain/cultivar suffix is tolerated: either string may be a prefix of the other.
    """
    if not given or " " not in header.strip():
        return False
    g, h = given.strip().lower(), header.strip().lower()
    return not (h.startswith(g) or g.startswith(h))


def check_args(hdr: dict[str, str], db_version: str | None, organism: str | None,
               allow_mismatch: bool) -> list[str]:
    """Compare the labels the user asked for with what the data says it is.
    Returns error messages (empty = consistent, or mismatch explicitly allowed)."""
    problems = []
    if db_version and hdr["version"] and db_version != hdr["version"]:
        problems.append(
            f"--db-version {db_version} does not match the data header "
            f"(Version: {hdr['version']}, file {hdr['filename'] or '?'}).")
    if organism_conflict(organism, hdr["organism"]):
        problems.append(
            f"--organism \"{organism}\" does not match the data header "
            f"(Organism: {hdr['organism']}).")
    if problems and allow_mismatch:
        for msg in problems:
            print(f"WARNING (allowed by --allow-mismatch): {msg}", file=sys.stderr)
        return []
    return problems


def db_label(hdr: dict[str, str], data_dir: Path, db_version: str | None) -> str:
    """Human-readable source-database identification for NOTICE.txt / the summary."""
    name = hdr["db"] or "PGDB"
    version = db_version or hdr["version"]
    label = f"{name} {version}".strip()
    details = []
    if hdr["organism"]:
        details.append(f"organism: {hdr['organism']}")
    if hdr["version"] and hdr["version"] != version:
        details.append(f"data-file header version: {hdr['version']}")
    if hdr["filename"]:
        details.append(f"source file: {hdr['filename']}")
    if not hdr["db"] and not hdr["filename"]:
        details.append(f"read from: {data_dir}")
    return label + (f" ({'; '.join(details)})" if details else "")


def render_png(gpml: Path, out_png: Path, have_rsvg: bool) -> bool:
    if not have_rsvg:
        return False
    svg = out_png.with_suffix(".svg")
    try:
        subprocess.run([sys.executable, str(HERE / "gpml2svg.py"), str(gpml), str(svg)],
                       check=True, capture_output=True)
        subprocess.run(["rsvg-convert", "-o", str(out_png), str(svg)],
                       check=True, capture_output=True)
        svg.unlink(missing_ok=True)
        return True
    except Exception:
        svg.unlink(missing_ok=True)
        return False


def main() -> int:
    ap = argparse.ArgumentParser(description="Batch layered/ring GPML generator")
    ap.add_argument("data_dir", nargs="?",
                    default=str(REPO / "Cyc_to_wiki/data/oryzacyc/9.0.0/data"))
    ap.add_argument("out_dir", nargs="?", default=str(HERE / "all_gpml"))
    ap.add_argument("--prod-dir", default=None,
                    help="Cyc_to_wiki individual_pathways dir (GPML2021, or GPML2013a) to "
                         "inherit annotations from (default: <repo>/converted_2013a/"
                         "individual_pathways, the development-workspace location)")
    ap.add_argument("--png", action="store_true", help="also rasterise each to PNG")
    ap.add_argument("--limit", type=int, default=None, help="first N pathways only")
    ap.add_argument("--organism", default=None,
                    help="override the <Pathway Organism=...> tag for every emitted GPML "
                         "(e.g. 'Oryza sativa' / 'Arabidopsis thaliana'); default: keep the "
                         "value inherited from the source .dat (typically 'Viridiplantae')")
    ap.add_argument("--db-version", default=None,
                    help="PGDB release version used to label the source database in "
                         "NOTICE.txt (default: the Version in the pathways.dat header)")
    ap.add_argument("--allow-mismatch", action="store_true",
                    help="proceed even if --db-version / --organism contradict the "
                         "pathways.dat header (e.g. a release whose files carry an older "
                         "header version)")
    ap.add_argument("--db-info", action="store_true",
                    help="print the PGDB identity read from the pathways.dat header "
                         "(db=, version=, organism=, filename=) and exit")
    ap.add_argument("--preflight", action="store_true",
                    help="only check --db-version / --organism against the header, then exit")
    a = ap.parse_args()

    data_dir = Path(a.data_dir)
    out_dir = Path(a.out_dir)
    prod_dir = Path(a.prod_dir) if a.prod_dir else None
    if not (data_dir / "pathways.dat").exists():
        print(f"error: {data_dir}/pathways.dat not found", file=sys.stderr)
        return 2

    hdr = pgdb_header(data_dir)
    if a.db_info:
        for k in ("db", "version", "organism", "filename"):
            print(f"{k}={hdr[k]}")
        return 0
    print(f"source PGDB: {hdr['db'] or '(unknown)'}  header version: "
          f"{hdr['version'] or '(none)'}  header organism: {hdr['organism'] or '(none)'}")
    problems = check_args(hdr, a.db_version, a.organism, a.allow_mismatch)
    if problems:
        for msg in problems:
            print(f"error: {msg}", file=sys.stderr)
        print("       Fix the argument(s) to describe THIS data, or pass --allow-mismatch "
              "if the label is intended\n       (some releases ship files whose header "
              "carries an older version).", file=sys.stderr)
        return 3
    if not a.organism:
        print("note: --organism not given; emitted GPML keeps the source Organism value "
              "(typically 'Viridiplantae').")
    if a.preflight:
        return 0
    out_dir.mkdir(parents=True, exist_ok=True)
    have_rsvg = a.png and shutil.which("rsvg-convert") is not None
    if a.png and not have_rsvg:
        print("warning: --png requested but rsvg-convert not found; skipping PNGs", file=sys.stderr)

    ids = pathway_ids(data_dir)
    if a.limit:
        ids = ids[:a.limit]

    label = db_label(hdr, data_dir, a.db_version)
    stats = {"written": 0, "empty": 0, "ring": 0, "linear": 0, "failed": 0, "png": 0}
    manifest = ["pathway_id\tstatus\tn_nodes\tn_interactions\tring_size"]
    t0 = time.time()

    for i, pid in enumerate(ids, 1):
        try:
            pwy, nodes, inter, anch, rings = poc.build(pid, data_dir, prod_dir)
            gpml_path = out_dir / f"{pid}.layered.gpml"
            gpml_path.write_text(
                poc.emit_gpml(pid, pwy, nodes, inter, anch, rings, organism=a.organism),
                encoding="utf-8")
            n_nodes, n_int = len(nodes), len(inter)
            ring_size = max((len(o) for o in rings["order"].values()), default=0)
            if n_nodes == 0:
                status = "empty"; stats["empty"] += 1
            elif ring_size:
                status = "ring"; stats["ring"] += 1; stats["written"] += 1
            else:
                status = "linear"; stats["linear"] += 1; stats["written"] += 1
            if a.png and n_nodes and render_png(gpml_path, out_dir / f"{pid}.png", have_rsvg):
                stats["png"] += 1
            manifest.append(f"{pid}\t{status}\t{n_nodes}\t{n_int}\t{ring_size}")
        except Exception as e:  # never abort the batch on one pathway
            stats["failed"] += 1
            manifest.append(f"{pid}\tFAILED:{type(e).__name__}\t0\t0\t0")
            print(f"  FAILED {pid}: {type(e).__name__}: {e}", file=sys.stderr)
        if i % 100 == 0:
            print(f"  ... {i}/{len(ids)}", file=sys.stderr)

    (out_dir / "SUMMARY.tsv").write_text("\n".join(manifest) + "\n", encoding="utf-8")
    organism_note = (
        f"Organism tag: set to \"{a.organism}\" (individualised from the source's\n"
        "multi-species \"Viridiplantae\" for species-specific submission).\n\n"
        if a.organism else "")
    (out_dir / "NOTICE.txt").write_text(
        "GPML files in this directory are derived from the PlantCyc / Plant Metabolic\n"
        f"Network database: {label}.\n\n"
        "Modification: 2D layout coordinates (directed backbone for linear/branching\n"
        "pathways, circular layout for cycles) were generated by the cyc2wiki\n"
        "layered_layout PoC. No biological content was added or removed.\n\n"
        + organism_note +
        "These files are governed by the PMN Open Database License:\n"
        "  https://plantcyc.org/?webform=license-agreement\n"
        "(a copy of the licence text ships with the upstream converter, in the\n"
        "cyc2wiki-helper image at /opt/cyc2wiki/Cyc_to_wiki/LICENSE.txt).\n"
        "On redistribution, identify the source database above, retain its copyright\n"
        "notices and author lists, and state this modification.\n",
        encoding="utf-8")

    dt = time.time() - t0
    print("=" * 56)
    print(f"database   : {label}")
    if a.organism:
        print(f"organism   : {a.organism}  (overrides source Viridiplantae)")
    print(f"out dir    : {out_dir}")
    print(f"pathways   : {len(ids)}   ({dt:.1f}s)")
    print(f"written    : {stats['written']}  (ring={stats['ring']}, linear={stats['linear']})")
    print(f"empty      : {stats['empty']}  (super-pathways: no direct reactions)")
    print(f"failed     : {stats['failed']}")
    if a.png:
        print(f"png        : {stats['png']}")
    print(f"summary    : {out_dir / 'SUMMARY.tsv'}")
    return 1 if stats["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
