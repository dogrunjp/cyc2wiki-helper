# PoC: layered metabolic layout from the predecessor list

Proof-of-concept for report option **A** (reproduce the Pathway Tools / Karp &
Paley metabolic drawing approach) using data the converter *already has*: the
BioCyc `PREDECESSORS` list + `REACTION-LAYOUT` (primaries + direction) in
`pathways.dat`. It replaces the current "dump every node in a grid"
(`Cyc_to_wiki/scripts/utils/layout.py`) with a directed metabolic backbone.

## Run

```bash
python3 layered_layout_poc.py                 # ALACAT2-PWY (default, acyclic)
python3 layered_layout_poc.py PWY-5690        # TCA cycle (cyclic -> drawn as a ring)
python3 layered_layout_poc.py GLUCONEO-PWY    # any pathway id in pathways.dat
```

Produces `<PATHWAY-ID>.layered.gpml` (GPML2013a, opens in PathVisio 3.x / 4.x).

### Batch: every pathway in a PGDB

```bash
python3 batch_layout.py                       # all 535 -> ./all_gpml/ (in-process, ~80s)
python3 batch_layout.py <DATA_DIR> <OUT_DIR>  # explicit paths
python3 batch_layout.py --limit 20            # quick smoke test
python3 batch_layout.py --png                 # also rasterise (needs rsvg-convert; slow)
```

Writes one `<PWY-ID>.layered.gpml` per pathway plus `SUMMARY.tsv`
(status/node/interaction/ring-size per pathway) and `NOTICE.txt` (PMN attribution).
On OryzaCyc 9.0.0: 535 pathways → 535 drawn (41 ring + 494 linear/branching),
0 empty, 0 failures. Super-pathways (whose `REACTION-LIST` holds sub-pathway ids,
not reactions) are transitively expanded into their leaf reactions and drawn as the
merged view (see "Super-pathway expansion" below). The `all_gpml/` output is
git-ignored (regenerable, PMN-licensed derived data).

## What it demonstrates

**Acyclic (linear / branching) pathways:**
- **Longest-path layering** (Sugiyama layer step) → vertical top→down flow.
- **Trunk-preserving column assignment** → the biological main chain is a
  straight column; secondary products branch off.
- **Cofactor cloning** (NAD⁺, H⁺, H₂O … drawn per-reaction, SBGN clone marker).
- **Real gene nodes, wrapped in a GPML Group**: each reaction resolves its
  enzymes (`ENZYMATIC-REACTION → ENZYME(protein) → GENE`, complexes expanded via
  `COMPONENTS`) and draws the actual **GeneProduct** gene node (green), one per
  isozyme, aligned as a grid — one node per row, rows stacked, wrapping past 6 —
  nudged outward as a unit to avoid overlap. A **Protein** node (yellow) is drawn
  only as a fallback when an enzyme has no gene mapping, so an isozyme is never
  dropped. The whole isozyme set is wrapped in a **`<Group>` (dashed box,
  WikiPathways-style)** and a **single catalysis line runs group → reaction** (no
  EC-number hub; the EC label is used only as a fallback when no enzyme/gene
  resolves, e.g. spontaneous reactions). Edge: group → reaction
  (`mim-catalysis`). Reaction itself = `mim-conversion` arrow + `Anchor`.
  The group is placed **before** its cofactors (it carries the catalysis line, so
  it gets first pick of the nearest open slot around the anchor — nearest side,
  then vertical slots, then farther out); cofactors are then placed around it.
  This keeps the group next to its reaction instead of pushed to an outlying spot.
- **Annotation inheritance** — the layout only recomputes coordinates; every node
  inherits the production converter's full annotation payload (real `Xref`,
  `Attribute`s — chemical formula, InChI/InChIKey, SMILES, cross-DB ids,
  synonyms —, `Comment`s, and literature `BiopaxRef` citations) by joining on the
  BioCyc frame id (the converter stores it verbatim as each DataNode's `UniqueID`;
  metabolite `NADH`, gene `OS07G0264100`, protein `OS07T0617800-01`). The
  pathway-level description and the `<Biopax>` citation block are copied through
  as well. So a re-laid-out pathway is as fully annotated as the original — the
  optimisation loses nothing. Nodes with no production counterpart (see limitations)
  fall back to a bare `Xref`. Source: the Cyc_to_wiki build's
  `individual_pathways/<PWY>.gpml` (GPML2021 or GPML2013a; passed as `--prod-dir`).
- **Nearest-border attachment** (`attach_rel`) — every edge attaches at the
  point on each box's border that faces the other endpoint (the centre→target
  line's border crossing), the shortest connection, so lines touch the near edge
  instead of crossing behind the box. Reduces to the top/bottom-centre long-edge
  attachment (the earlier Q1 fix) for vertically stacked nodes.

**Cyclic pathways (TCA, glyoxylate, urea, ascorbate, …):**
- **Cycle detection** via Tarjan SCC on the metabolite flow graph; SCCs of
  size ≥ 3 are drawn as **circles**.
- **SCC condensation** — each cyclic component is contracted to a super-node so
  the quotient graph is a DAG; the *same* longest-path + column code then places
  the ring and its acyclic feeders/branches. (For an acyclic pathway the
  condensation is the identity, so acyclic output is unchanged.)
- **Ring ordering** by a greedy walk with 1-step lookahead, which keeps chords
  (e.g. ascorbate's disproportionation edge) off the ring backbone.
- Ring-backbone reactions drawn along the circle; **cofactors radiate outward**
  (overflow clones nudge along the radial into open space, not along the crowded
  tangent), feeders/exits placed by the layered grid.
- **Ring enzyme groups are compact radial spokes on the reaction's outward radial**
  (`place_enzyme_block(ring_dir=...)`): the isozyme grid is laid with its long axis
  tangential and few rows stacked radially, columns capped so the block stays within
  the ring node's arc slot (big groups become narrow radial spokes rather than
  overlapping neighbours). The group hugs the rim so the group→reaction catalysis
  line is short — on CALVIN-PWY the worst ring catalysis line dropped 615→380px and
  no group sits in a board corner (was 3 lines >400px marching to the corners).
  Non-ring reactions keep the original nearest-slot placement unchanged.
- Radius scales with ring size; a 2R box is reserved in the grid so the circle
  never collides with acyclic neighbours; a final pass shifts everything to
  positive coordinates.

## Verify

The Docker image (see `docker/README.md`) bundles libGPML and rsvg, so the
checks are sub-commands there:

```bash
# schema-validate every *.gpml under a directory with libGPML (PathVisio 4's GPML engine)
cyc2wiki validate <out_dir>

# PNG previews (gpml2svg.py + rsvg-convert), one per pathway next to the GPML
cyc2wiki layout <pgdb>/data <gpml2021_individual_pathways> <out_dir> --png
```

Outside the container, `ValidateGpmlDir.java` compiles against the libGPML jar
set (`javac -cp "libs/*" ValidateGpmlDir.java`), and `gpml2svg.py` plus
`rsvg-convert` produce the same previews. Representative shapes to look at:
`ALACAT2-PWY` (acyclic), `PWY-5690` (TCA, 9-ring), `GLYOXYLATE-BYPASS` (6-ring +
feeder + exit), `PWY-4984` (urea, 4-ring + feeder chain), `PWY-2261` (ascorbate,
3-ring + chord).

Dataset-wide checks (in-process over the whole PGDB):
- all **535** OryzaCyc pathways draw without error (**0** empty, **0** failed —
  super-pathways included, via `expand_pathway`);
- **0** pathways emit two nodes at the same coordinates (no overlaps);
- output is **deterministic** (byte-identical across `PYTHONHASHSEED` values);
- **41** pathways draw a circular core; every one validates against `GPML2013a.xsd`.

This build was hardened against a multi-lens adversarial review (correctness,
geometry, biology/SBGN, robustness); the fixed defects include: size-2
reversible SCCs collapsing to one point, fused multi-cycle SCCs (Calvin)
stranding overlapping nodes, coincident anchors/clones for reversible or
isozyme reactions, hash-order non-determinism, and radial-cluster overflow.

## Cycle handling detail

- **Ring backbone ordering** prefers PMN's curated `PREDECESSORS` reaction cycle
  (walk the reaction ring, take the shared metabolite between consecutive
  reactions); falls back to the longest simple cycle in the metabolite graph.
- **Ear decomposition**: an SCC that is *not* one simple cycle (e.g. Calvin:
  the cycle plus transketolase/aldolase cross-links) draws its dominant cycle as
  the ring and the remaining SCC members as outward **spokes**, with their
  cross-link reactions as interior chords. (Calvin: 9-node ring + 3 ear
  metabolites.)
- **Feeder cloning**: a primary metabolite that is never a *main* reactant/product
  (a pure feeder, e.g. glyoxylate acetyl-CoA consumed by two ring reactions) is
  cloned per reaction next to each anchor, instead of one shared node with long
  crossing edges. Real shared intermediates keep a single node.

## Super-pathway expansion

A **super-pathway**'s `REACTION-LIST` holds *sub-pathway* ids, not reactions, and its
own `REACTION-LAYOUT` is keyed by sub-pathway id with empty primaries — so on its own
it has no drawable reaction. `expand_pathway()` transitively descends `REACTION-LIST`
(mirroring the production converter's `_expand_sub_pathways`), collecting leaf reactions
in file order (dedup + cycle-guarded), and **unions the per-reaction layout (primaries +
direction) and `PREDECESSORS` ordering across the whole chain** (super + all sub-pathways;
first-seen layout wins → the leaf pathway that actually holds the reaction). The existing
metabolite-flow backbone then glues the sub-pathways at their shared boundary metabolite
(e.g. PWY-7229's two sub-pathways join at ADP), reproducing PMN's merged single-chain
view — e.g. `PWY-7229` draws IMP → adenylosuccinate → AMP → ADP → dADP → dATP. A plain
pathway's chain is just itself, so its output is byte-for-byte unchanged. On OryzaCyc
9.0.0 this turns the 36 formerly-empty super-pathways into fully drawn diagrams.

## Known limitations (future work)

- Calvin-style heavily cross-linked cycles draw as a ring but the interior
  chords (transketolase/aldolase) are still busy; routing them as arcs or a
  dedicated regeneration-arm sub-layout would be cleaner.
- **Dense clusters can crowd**: where many parallel/isozyme reactions share a
  region (e.g. a desaturase with many acyl-chain variants), cofactor clones and
  enzyme labels are placed on a coarse occupancy grid that guarantees no two
  nodes share a cell but still allows ~15-25 px partial label overlaps. No two
  nodes ever coincide exactly; a finer collision solver would remove the rest.
- Reactions whose sole primary substrate equals the product with no other
  distinct pair (a true self-loop) are still not drawn; counted in the summary.
- Gene/protein nodes are cloned per reaction and fanned near the reaction
  anchor; a reaction with many isozymes (e.g. alanine aminotransferase's ~5–9
  rice genes) makes a dense enzyme cluster. (Their Xrefs/annotations are now
  inherited from the production GPML — see "Annotation inheritance" above.)
- **Annotation join is ~90% of nodes.** The ~10% that fall back to a bare `Xref`
  are protein-class reactants the PoC models as flow-graph metabolites but the
  converter models as proteins/complexes (redox carriers `Red-/Ox-Thioredoxin`,
  enzyme-substrate intermediates); no compound annotation exists for them. One
  pathway (`SUCSYN-PWY`) has no production GPML at all → wholly bare (still valid).
- Standalone (reads `.dat` for layout + reads the production GPML for
  annotations). Full pipeline integration (compute the layout *inside* the
  converter so annotations are native and genes are one shared node across
  reactions instead of per-reaction clones) is still future work.
