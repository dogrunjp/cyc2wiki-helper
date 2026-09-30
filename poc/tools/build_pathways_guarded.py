#!/usr/bin/env python3
"""
build_pathways_guarded.py — external, pristine-safe launcher for the Cyc_to_wiki
production converter (scripts/build_pathways.py).

WHY THIS EXISTS
---------------
Cyc_to_wiki's build crashes with `ZeroDivisionError` when a PGDB's `regulation.dat`
contains 0 records. The bug is in the tool:

    scripts/build_functions/build_regulation_interaction.py:388
        print(f"Records with citations: {n} ({n/stats['total_unique_records']*100:.1f}%)")

`create_all_regulation_interactions()` is invoked from the builder's __init__
(pathway_builder_core.py:213, `self.regulation_data = ...`), so an empty
regulation.dat aborts the *entire* build before any pathway is emitted — and
therefore before the GPML2021 annotation donor the layout PoC inherits from can
be produced. (The line-373 "valid rate" print is already guarded with
`if total_unique_records > 0`; line 388 was simply missed.)

PRISTINE-CLONE PRINCIPLE
------------------------
The `Cyc_to_wiki` directory is a byte-for-byte git clone of the upstream tool
(`pathway-lod`, pinned commit 729a6d1). It MUST NOT be edited, so runs stay
reproducible against a known upstream SHA. Every behaviour change lives in
external tooling such as this file.

So we do NOT patch the file. We monkeypatch `create_all_regulation_interactions`
at *runtime*, from here, then hand off to the tool's own entry point. The clone
on disk is untouched (`git -C Cyc_to_wiki diff` stays empty).

THE GUARD
---------
For an empty regulation.dat the function's real result is trivially the empty
list `[]` (the record loop never runs; only the post-loop stats *print* divides
by zero). So the guard short-circuits the 0-record case to `[]` — reusing the
tool's own parser to define "0 records" — and delegates every non-empty case to
the ORIGINAL function, unchanged. No parsing logic is reimplemented; non-empty
builds behave exactly as upstream.

The proper fix belongs upstream (guard line 388 the same way line 373 already
is); this launcher only bridges the gap until such a release is pinned here.

USAGE
-----
Drop-in replacement for build_pathways.py; all argv are forwarded verbatim.
The `Cyc_to_wiki` clone must sit next to `poc/` (two levels above this file),
which is how the Docker image lays it out under /opt/cyc2wiki:

    python3 poc/tools/build_pathways_guarded.py \\
        <pgdb>/data  <out_dir> \\
        --include-reactions --db-version 9.0.0 --no-timestamp-subdir

In the container this is what `cyc2wiki build` runs.

Or import `install_guard()` to apply the patch inside another process.
"""
from __future__ import annotations

import runpy
import sys
from pathlib import Path

# poc/tools/this.py -> parents[2] == repo root -> the pristine clone
CLONE = Path(__file__).resolve().parents[2] / "Cyc_to_wiki"

# Put the clone on sys.path so `import scripts.*` resolves exactly as the tool's
# own `build_pathways.py` sets it up (project_root = the Cyc_to_wiki dir).
if str(CLONE) not in sys.path:
    sys.path.insert(0, str(CLONE))

_installed = False


def install_guard() -> None:
    """Monkeypatch create_all_regulation_interactions to survive an empty
    regulation.dat. Idempotent; leaves the clone's source untouched."""
    global _installed
    if _installed:
        return

    from scripts.parsing_functions import parsing_utils
    from scripts.build_functions import build_regulation_interaction as _reg
    from scripts.build_functions import pathway_builder_core as _core

    _orig = _reg.create_all_regulation_interactions

    def guarded(regulation_file, citation_manager=None):
        # "0 records" defined exactly as the tool counts them: reuse its parser.
        try:
            n_records = len(parsing_utils.read_and_parse(regulation_file).records)
        except Exception:
            # If we cannot even count, don't mask a different failure — run the
            # original and let its own error surface unchanged.
            return _orig(regulation_file, citation_manager)

        if n_records == 0:
            print(
                f"[guard] {regulation_file}: 0 regulation records — returning "
                "empty list and skipping the stats print that would raise "
                "ZeroDivisionError upstream "
                "(build_regulation_interaction.py:388).",
                file=sys.stderr,
            )
            # Same value the original returns for 0 records, minus the crash.
            return []

        return _orig(regulation_file, citation_manager)

    # Patch the source module AND the name already bound into the call site.
    # pathway_builder_core did `from ...build_regulation_interaction import
    # create_all_regulation_interactions`, so it holds its own reference (line 22)
    # and calls the bare name at line 213 — both must point at `guarded`.
    _reg.create_all_regulation_interactions = guarded
    _core.create_all_regulation_interactions = guarded
    _installed = True


def main() -> None:
    install_guard()
    build_pathways = CLONE / "scripts" / "build_pathways.py"
    if not build_pathways.exists():
        print(f"error: {build_pathways} not found", file=sys.stderr)
        sys.exit(2)
    # Hand off to the tool's own entry point. It reads sys.argv[1:] (positionals
    # data_dir, output_dir, then flags); runpy runs it as __main__ so its
    # `if __name__ == "__main__": main()` fires with our forwarded argv.
    runpy.run_path(str(build_pathways), run_name="__main__")


if __name__ == "__main__":
    main()
