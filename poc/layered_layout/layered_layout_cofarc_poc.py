#!/usr/bin/env python3
"""
PoC (PMN-style cofactor-arc variant, built on the placement-optimised PoC):
renders each non-ring reaction's cofactor turnover the way PMN/PlantCyc does --
ALL consumed cofactors cluster near the SUBSTRATE end of the main line and ALL
produced ones near the PRODUCT end, each joined by a CURVED spur (GPML
ConnectorType="Curved"), so a reaction reads as one turnover
({NAD+,H2O} -> {2-oxoglutarate,NADH,H+}) instead of a starburst on one 0.5
anchor. Grouping is by ROLE only (consumed vs produced) -- NOT an atom pairing,
which the data cannot give. Every cofactor/side spur is SINGLE-headed at the end
it flows INTO (the anchor for a consumed cofactor, the metabolite for a produced
one); the reversible double arrow lives only on the primary substrate<->product
backbone line, not on the cofactor spurs (matches PMN's single curved spurs).

A shared PRIMARY (a real backbone metabolite with its own node -- e.g. ALACAT2
L-glutamate, a RIGHT-PRIMARY here and the next reaction's substrate) ALWAYS keeps
its single edge to that node; it is NEVER cloned, because duplicating a backbone
species orphans the trunk (the earlier pierce-clone did exactly that and was
removed). Only NON-primary cofactors are cloned (SBGN clone convention).

CORRECTNESS FIXES (post-audit): an exhaustive 2337-pathway audit (all of oryzacyc
9.0.0 + aracyc 18.0.2 + plantcyc 17.0.0, cross-checked against raw .dat records)
found the ALACAT2-class regression above was NOT fully closed -- it recurred via
two other mechanisms, both now fixed:
  (A) `shared_primaries` (built()): EVERY REACTION-LAYOUT primary is given a real
      node now, regardless of whether pick_main_pair (which only ever picks
      subs[0]/prods[0]) or a ring backbone segment happened to choose it as an
      endpoint. Previously such a metabolite got no node at all, so every reaction
      touching it cloned it independently with no connecting edge. For a primary
      shared by >=2 reactions (e.g. ARGSYNBSUB-PWY's L-ORNITHINE, GLYOXYLATE-BYPASS's
      ACETYL-COA) that silently severed the backbone -- verified 0 remaining across
      all 2337 pathways (was 9/535, 11/640, 17/1162). The criterion was later
      widened from >=2 to >=1 reaction [todo-0012] so single-occurrence primaries
      (CALVIN-PWY's CO2, PWY-6963's ammonium) are never cloned either -- upholding
      the "a primary is never cloned" invariant (severs nothing; invariant hygiene).
  (B) dropped reactions (main_s == main_p, e.g. cellulose synthase / membrane
      transporters -- a recycled-polymer species with no distinct substrate/
      product pair) used to `continue` before enzyme resolution ever ran, silently
      discarding the reaction's entire ENZYMATIC-REACTION gene set along with it
      (e.g. PWY-1001 cellulose synthase lost 30 genes with no visible trace).
      These now get a small stub anchor next to the recycled metabolite carrying
      their real enzyme group + cofactor turnover, with no fabricated main line.
      Verified: 0 remaining gap across all 2337 pathways.

A long or crossing primary edge is a placement/routing problem, not something cloning
may hide. The barycenter placement pass and ring single-anchor path are inherited.

(The companion gpml2svg previewer now renders ConnectorType="Curved" as a
quadratic bezier so this arc is visible without PathVisio.)

--- placement pass (inherited) ---
Adds a Sugiyama column-assignment pass -- barycenter ORDERING (crossing reduction) +
priority coordinate packing -- replacing the old trunk-DFS. Because long edges
are not yet split into dummy nodes, the barycenter result can occasionally do
WORSE than the DFS on ring-heavy graphs, so we compute BOTH and keep whichever
has fewer condensed-graph crossings (tie -> DFS) -- the pass never regresses.

Empirical finding on OryzaCyc 9.0.0: backbone (metabolite->metabolite) crossings
are RARE -- ~0 for most pathways; the DFS was already clean on the small ones.
The pass helps genuinely branchy pathways (e.g. PWY-7919 N-glycosylation: 4->0
backbone crossings) but does NOT touch the clutter seen in ALACAT2 / PWY-6527,
whose backbones are already crossing-free -- that clutter is COFACTOR-SPUR
crossings, addressed by the cofactor-arc work, not by node placement.

--- multi-anchor behaviour (inherited, unchanged) ---
This is the multi-anchor + pierce-clone variant: it distributes a reaction's
side-participants over SEVERAL anchors along its main line instead of piling
every substrate/product/cofactor onto ONE 0.5 anchor.

Why: a reaction with many participants used to converge all of them on a single
process point, so the coupled turnovers (which cofactor pair, which direction)
were hard to read. A single reaction is still drawn as ONE process (one main
line) -- we do NOT split it into fake sub-reactions, because BioCyc has no
substrate->product atom pairing to justify that (ATOM-MAPPINGS show one
substrate's atoms flow into several products). Instead, for NON-RING reactions:
  * each conjugate cofactor couple (ATP/ADP, NAD/NADH, UTP/UDP, ...) is placed on
    its OWN anchor along the line -- consumed flows IN, produced flows OUT -- so it
    reads as a local hairpin (KEGG/SBGN convention); pairing is a display heuristic
    (a known-couples table, then a >=3-char id-prefix), never an atom-level claim.
  * unpaired species (H+, H2O, a lone extra primary) get their own anchor too.
  * the enzyme group keeps the opposite side, unchanged.
RING reactions keep the original single-anchor process node on the circle rim.
GPML supports many <Anchor Position=t> per Interaction, so this is standard GPML.

Shared-node crossings: when a secondary participant is a SHARED backbone node
stacked far along the trunk (e.g. GALACTURIDYLYLTRANS-RXN's UDP-glc/UDP-gal below
glucose-1-P in PWY-6527), a straight edge to it would pierce the intervening
node(s). `pierces()` detects that (segment vs node boxes, or an over-long edge)
and draws a LOCAL clone at the reaction instead (same SBGN clone convention the
cofactors already use); the far shared node stays put for the reactions that DO
sit next to it. Trade-off: the shared metabolite is then shown twice (clone marker
convention), trading one long crossing line for a short local spur.

--- original module goal (unchanged below) ---
Goal (report section 5, option A): show that the data we already have — the
BioCyc `REACTION-LAYOUT` (primaries + direction), plus reactions.dat LEFT/RIGHT
for cofactors — is enough to lay a pathway out along a directed metabolic
backbone, instead of the current "dump every node in a grid" behaviour
(scripts/utils/layout.py). (The sibling `PREDECESSORS` slot — the Karp & Paley
predecessor list — is a natural source for higher-fidelity ring ordering but is
not consumed here yet; cycles are detected on the derived metabolite graph.)

What this script does, from the flat files only:
  1. Parse the pathway's REACTION-LAYOUT from pathways.dat, and each reaction's
     full LEFT/RIGHT + EC number from reactions.dat.
  2. Build a metabolite flow graph (primary substrate -> primary product per
     reaction, honouring :DIRECTION).
  3. Longest-path layer assignment (Sugiyama layer step) -> vertical rows.
  4. Column assignment by DFS -> the main trunk stays straight; branches peel off.
  5. Emit GPML2013a (opens in PathVisio 3.x):
       - primary metabolites on the backbone, reactions as mim-conversion arrows
       - reaction main line attaches to the LONG (top/bottom) edge of the box
         (RelY=+/-1) -- also demonstrates the earlier Q1 finding
       - cofactors (ATP/NAD(P)/H2O/...) drawn as side branches, CLONED per
         reaction (SBGN clone-marker convention)
       - one enzyme (EC) node per reaction attached with mim-catalysis on the
         side perpendicular to the substrate/product flow (SBGN convention)

Scope: linear / branching (tree-like) pathways. Cyclic pathways need a circular
sub-layout for the cycle component (documented as future work in the report).

Usage:
  python3 layered_layout_poc.py [PATHWAY-ID] [DATA_DIR] [OUT.gpml]
Defaults: ALACAT2-PWY, the OryzaCyc 9.0.0 data dir, ./<PATHWAY-ID>.layered.gpml
"""
from __future__ import annotations
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape, quoteattr

# -----------------------------------------------------------------------------
# flat-file parsing (minimal, self-contained; enough for this PoC)
# -----------------------------------------------------------------------------

def read_text(path: Path) -> str:
    data = path.read_bytes()
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return data.decode("latin-1")


def find_record(text: str, unique_id: str) -> dict[str, list[str]]:
    """Return {attr: [values...]} for the record whose UNIQUE-ID == unique_id.

    Handles the BioCyc attribute-value flat-file format: `KEY - value`,
    continuation lines starting with `/`, `^slot` annotation lines (ignored),
    records terminated by `//`.
    """
    rec: dict[str, list[str]] = defaultdict(list)
    capture = False
    cur_key = None
    for line in text.splitlines():
        if line.startswith("UNIQUE-ID - "):
            if capture:
                break  # reached the next record
            if line[len("UNIQUE-ID - "):].strip() == unique_id:
                capture = True
                rec["UNIQUE-ID"].append(unique_id)
            continue
        if not capture:
            continue
        if line == "//":
            break
        if line.startswith("/"):  # continuation of previous value
            if cur_key and rec[cur_key]:
                rec[cur_key][-1] += " " + line[1:].strip()
            continue
        if line.startswith("^"):  # sub-slot annotation -> ignore
            continue
        m = re.match(r"^([A-Za-z0-9?/_+-]+) - (.*)$", line)
        if m:
            cur_key = m.group(1)
            rec[cur_key].append(m.group(2))
    return rec


def lisp_tokens(s: str) -> list[str]:
    """Tokenise a BioCyc lisp-ish list, stripping parens and quotes."""
    return [t.strip('"') for t in re.findall(r'"[^"]*"|[^\s()]+', s)]


def parse_reaction_layout(value: str) -> dict:
    """(RXN (:LEFT-PRIMARIES A B) (:DIRECTION :L2R) (:RIGHT-PRIMARIES C)) -> dict"""
    rxn = re.match(r"\(\s*([^\s()]+)", value)
    left = re.search(r":LEFT-PRIMARIES([^)]*)", value)
    right = re.search(r":RIGHT-PRIMARIES([^)]*)", value)
    direction = re.search(r":DIRECTION\s+:(\w+)", value)
    def prim(m):
        return [t for t in (m.group(1).split() if m else []) if not t.startswith(":")]
    return {
        "rxn": rxn.group(1) if rxn else None,
        "left_primaries": prim(left),
        "right_primaries": prim(right),
        "direction": direction.group(1) if direction else "L2R",
    }


# -----------------------------------------------------------------------------
# label / id helpers
# -----------------------------------------------------------------------------

_SUP = str.maketrans("+-0123456789n", "⁺⁻⁰¹²³⁴⁵⁶⁷⁸⁹ⁿ")
_SUB = str.maketrans("+-0123456789n", "₊₋₀₁₂₃₄₅₆₇₈₉ₙ")

# conjugate cofactor pairs (BioCyc frame ids) that a group-transfer / redox step turns
# over together; used only to place the pair on one shared anchor (display, not chemistry).
_COUPLE_PAIRS = [("ATP", "ADP"), ("ATP", "AMP"), ("GTP", "GDP"), ("UTP", "UDP"),
                 ("CTP", "CDP"), ("ITP", "IDP"), ("NAD", "NADH"), ("NADP", "NADPH"),
                 ("FAD", "FADH2"), ("UDP-GLUCOSE", "UDP"), ("CO-A", "ACETYL-COA")]
COFACTOR_COUPLES: dict[str, set] = defaultdict(set)   # id -> {conjugate partners}
for _a, _b in _COUPLE_PAIRS:
    COFACTOR_COUPLES[_a].add(_b); COFACTOR_COUPLES[_b].add(_a)


def clean_label(s: str) -> str:
    s = re.sub(r"<sup>(.*?)</sup>", lambda m: m.group(1).translate(_SUP), s, flags=re.I)
    s = re.sub(r"<sub>(.*?)</sub>", lambda m: m.group(1).translate(_SUB), s, flags=re.I)
    s = re.sub(r"<[^>]+>", "", s)  # strip any remaining tags (e.g. <i>R</i>)
    s = (s.replace("&alpha;", "α").replace("&beta;", "β").replace("&gamma;", "γ")
           .replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">"))
    return s.strip()


def gid(*parts: str) -> str:
    """Make a GPML-safe GraphId; prefix a leading digit with '_'."""
    raw = "__".join(parts)
    s = re.sub(r"[^A-Za-z0-9_]", "_", raw)
    if s and s[0].isdigit():
        s = "_" + s
    return s


# -----------------------------------------------------------------------------
# layout
# -----------------------------------------------------------------------------

def tarjan_scc(succ, nodes):
    """Strongly-connected components of the metabolite flow graph. Returns a list
    of components (each a list of nodes); every node appears in exactly one, so a
    membership map built from this is total (singletons included)."""
    index, low, onstack, stack, counter, out = {}, {}, {}, [], [0], []

    def strong(v):
        index[v] = low[v] = counter[0]; counter[0] += 1
        stack.append(v); onstack[v] = True
        for w in succ.get(v, []):
            if w not in index:
                strong(w); low[v] = min(low[v], low[w])
            elif onstack.get(w):
                low[v] = min(low[v], index[w])
        if low[v] == index[v]:
            comp = []
            while True:
                w = stack.pop(); onstack[w] = False; comp.append(w)
                if w == v:
                    break
            out.append(comp)

    prev = sys.getrecursionlimit()
    try:
        sys.setrecursionlimit(min(50000, max(prev, len(list(nodes)) * 6 + 1000)))
        for v in nodes:
            if v not in index:
                strong(v)
    finally:
        sys.setrecursionlimit(prev)
    return out


def order_ring_greedy(S, succ, start):
    """Walk the cycle inside SCC set S from `start`, forward along intra-S edges,
    with 1-step lookahead: prefer a successor that itself still has an unvisited
    intra-S successor. This keeps chords (dead-ending edges) off the ring
    backbone (e.g. ascorbate's CPD-318 -> ASCORBATE disproportionation edge)."""
    E = {u: [v for v in succ.get(u, []) if v in S] for u in S}
    order, seen, cur = [start], {start}, start
    while len(order) < len(S):
        cands = [v for v in E[cur] if v not in seen]
        if not cands:
            break
        cands.sort(key=lambda v: (0 if any(w not in seen for w in E[v]) else 1, v))
        cur = cands[0]; seen.add(cur); order.append(cur)
    return order


def parse_predecessors(pwy):
    """PREDECESSORS slot -> {reaction: [successor reactions]} (edge pred -> rxn).
    This is PMN's curated reaction ordering (Karp & Paley's predecessor list)."""
    ps = defaultdict(list)
    for v in pwy.get("PREDECESSORS", []):
        tk = lisp_tokens(v)
        if len(tk) >= 2:
            for p in tk[1:]:
                if tk[0] not in ps[p]:
                    ps[p].append(tk[0])
    return ps


def expand_pathway(pathway_id, PWY):
    """Transitively expand a (super-)pathway into its leaf reactions, and merge the
    per-reaction layout (primaries + direction) and PREDECESSORS ordering from every
    pathway in the chain (the super-pathway + all its sub-pathways).

    A super-pathway's REACTION-LIST holds sub-pathway ids (not reactions), and its own
    REACTION-LAYOUT is keyed by sub-pathway id with EMPTY primaries -- so the real
    per-reaction layout lives only in the sub-pathways. We therefore descend
    REACTION-LIST (mirrors the production converter's _expand_sub_pathways), collecting
    leaf reactions in file order (dedup + cycle-guarded), and union the layout and
    PREDECESSORS metadata across the whole chain. First-seen layout wins, which is the
    leaf pathway that actually contains the reaction (super-pathway entries are keyed by
    sub-pathway id and never match a real reaction, so they are harmless).

    For a plain (non-super) pathway the chain is just itself, so the result is identical
    to reading REACTION-LIST / REACTION-LAYOUT / PREDECESSORS directly.

    Returns (reactions, layouts, pred_succ).
    """
    reactions, seen_rxn = [], set()
    layouts = {}
    pred_succ = defaultdict(list)
    visited = set()

    def descend(pid):
        rec = PWY.get(pid)
        if rec is None or pid in visited:
            return
        visited.add(pid)
        for v in rec.get("REACTION-LAYOUT", []):          # per-reaction primaries+direction
            pl = parse_reaction_layout(v)
            if pl["rxn"] and pl["rxn"] not in layouts:
                layouts[pl["rxn"]] = pl
        for succ_r, preds in parse_predecessors(rec).items():   # union reaction ordering
            for p in preds:
                if p not in pred_succ[succ_r]:
                    pred_succ[succ_r].append(p)
        for item in rec.get("REACTION-LIST", []):         # sub-pathway -> recurse; reaction -> collect
            if item in PWY:
                descend(item)
            elif item not in seen_rxn:
                seen_rxn.add(item)
                reactions.append(item)

    descend(pathway_id)
    return reactions, layouts, pred_succ


def order_ring_from_predecessors(S, edge_rxn, pred_succ, rxn_info):
    """Order ring metabolites of SCC S from the curated PREDECESSORS reaction
    cycle: walk the reaction cycle, take the shared metabolite between each
    consecutive reaction pair. Returns a closed simple metabolite cycle (a subset
    of S is allowed -> the rest become 'ears') or None if PREDECESSORS does not
    describe a clean cycle over S's reactions."""
    R = {}                                  # reaction -> one intra-S edge (u, v)
    for (u, v), r in edge_rxn.items():
        if u in S and v in S:
            R.setdefault(r, (u, v))
    if len(R) < 3:
        return None
    succ_in = {a: sorted(b for b in pred_succ.get(a, []) if b in R) for a in R}
    start = min(R)                          # deterministic
    order_rxns, seen, cur = [start], {start}, start
    while True:
        nxt = [b for b in succ_in.get(cur, []) if b not in seen]
        if not nxt:
            break
        cur = nxt[0]; seen.add(cur); order_rxns.append(cur)
    if len(order_rxns) < 3 or start not in succ_in.get(order_rxns[-1], []):
        return None                         # reaction walk did not form a closed cycle
    mets, n = [], len(order_rxns)
    for i in range(n):
        a, b = order_rxns[i], order_rxns[(i + 1) % n]
        conn = set(rxn_info[a]["prods"]) & set(rxn_info[b]["subs"]) & S
        if not conn:
            return None
        mets.append(min(conn))
    if len(set(mets)) != len(mets) or len(mets) < 3:
        return None
    if any((mets[i], mets[(i + 1) % len(mets)]) not in edge_rxn for i in range(len(mets))):
        return None                         # consecutive metabolites must be real edges
    return mets


def find_ring_cycle(S, succ, cap=60000):
    """Longest simple cycle within SCC S (bounded DFS, each cycle enumerated once
    from its smallest node). Used as the ring backbone when PREDECESSORS does not
    give one; remaining SCC members become 'ears'."""
    S = set(S)
    adj = {u: sorted(v for v in succ.get(u, []) if v in S) for u in S}
    best, steps = [], [0]
    def dfs(start, path, visited):
        if steps[0] > cap or len(best) == len(S):
            return
        steps[0] += 1
        u = path[-1]
        for v in adj[u]:
            if v == start and len(path) >= 3:
                if len(path) > len(best):
                    best[:] = path
            elif v not in visited and v > start:   # canonical: min node is `start`
                visited.add(v); path.append(v)
                dfs(start, path, visited)
                path.pop(); visited.discard(v)
    for s in sorted(S):
        if len(best) == len(S):
            break
        dfs(s, [s], {s})
    return best


def pick_main_pair(subs, prods, succ=None):
    """Choose the drawn main substrate -> product. Normally (subs[0], prods[0]),
    with two refinements:

    * Multiple primary products: if drawing subs[0] -> prods[0] would merely REVERSE
      an edge another reaction already draws forward (a mutual 2-cycle), prefer a
      product that carries the backbone forward instead. Example: DADPKIN makes both
      dATP and a recycled ADP (`RIGHT-PRIMARIES ADP DATP`), while ADPREDUCT already
      draws ADP -> dADP; picking dADP -> ADP would put both reactions on one shared
      anchor. We instead pick dADP -> dATP so the chain ADP -> dADP -> dATP is drawn
      and ADP stays a recycled side product. `succ` is the metabolite flow graph
      (substrate -> [products]); omit it for the old behaviour.
    * Elongation/transport steps where the recycled species is both a substrate and
      a product (subs[0] == prods[0]): pick a distinct pair, preferring the
      non-recycled metabolites, so the real substrate/product are not dropped.
    """
    if subs[0] != prods[0]:
        s = subs[0]
        if succ and len(prods) > 1:
            # keep only products p whose forward edge p -> s does NOT already exist
            # (drawing s -> p would otherwise reverse it into a 2-cycle)
            fwd = [p for p in prods if s not in succ.get(p, ())]
            if fwd and fwd[0] != prods[0]:
                return s, fwd[0]
        return s, prods[0]
    rec = subs[0]                                  # the recycled species (polymer)
    ns = [s for s in subs if s != rec]
    npd = [p for p in prods if p != rec]
    # keep the recycled polymer as one endpoint: donor -> polymer (preferred) or
    # polymer -> product, so the elongation is shown rather than demoting the
    # polymer to a side branch and drawing the cofactor turnover as the main line.
    if ns:
        return ns[0], rec
    if npd:
        return rec, npd[0]
    cand = [(s, p) for s in subs for p in prods if s != p]
    return cand[0] if cand else (subs[0], prods[0])


def attach_rel(node, tx, ty):
    """RelX/RelY of the point on `node`'s rectangle border that faces (tx, ty):
    where the centre->target line crosses the box edge. This attaches an edge to
    the near side of the node (the shortest connection) instead of the far side,
    so lines touch the box border rather than crossing behind it. One component is
    +/-1 (the side hit); both stay within [-1, 1]. Reduces to (0, +/-1) for
    vertically stacked nodes."""
    dx, dy = tx - node.x, ty - node.y
    if dx == 0 and dy == 0:
        return (0.0, 0.0)
    hw, hh = node.w / 2.0, node.h / 2.0
    t = min(hw / abs(dx) if dx else float("inf"), hh / abs(dy) if dy else float("inf"))
    return (round(t * dx / hw, 3), round(t * dy / hh, 3))


class Node:
    __slots__ = ("gid", "label", "type", "x", "y", "w", "h", "uid")
    def __init__(self, gid, label, type_, x, y, w=100.0, h=30.0, uid=""):
        self.gid, self.label, self.type = gid, label, type_
        self.x, self.y, self.w, self.h = x, y, w, h
        self.uid = uid          # BioCyc frame id -> joins to the production GPML's
                                # UniqueID so all its annotations can be transplanted


_ALL_CACHE: dict = {}


def parse_all(path) -> dict:
    """Parse a whole BioCyc .dat into {UNIQUE-ID: {attr: [values]}} once, cached
    per path (so a batch over all pathways parses proteins/genes/etc. only once).
    Returns {} if the file is absent."""
    key = str(path)
    if key in _ALL_CACHE:
        return _ALL_CACHE[key]
    recs: dict = {}
    p = Path(path)
    if p.exists():
        cur = k = None
        for line in read_text(p).splitlines():
            if line.startswith("UNIQUE-ID - "):
                cur = line[len("UNIQUE-ID - "):].strip(); recs[cur] = defaultdict(list); k = None
                continue
            if cur is None:
                continue
            if line == "//":
                cur = None; continue
            if line.startswith("/"):
                if k and recs[cur][k]:
                    recs[cur][k][-1] += " " + line[1:].strip()
                continue
            if line.startswith("^"):
                continue
            m = re.match(r"^([A-Za-z0-9?/_+-]+) - (.*)$", line)
            if m:
                k = m.group(1); recs[cur][k].append(m.group(2))
    _ALL_CACHE[key] = recs
    return recs


_GPML_NS = "{http://pathvisio.org/GPML/2013a}"
_GPML_NS_2021 = "{http://pathvisio.org/GPML/2021}"
_PROD_CACHE: dict = {}


def _prod_payload_2013a(el):
    """Annotation payload from a GPML2013a element (node or the Pathway root)."""
    attrs = [(a.get("Key"), a.get("Value")) for a in el.findall(_GPML_NS + "Attribute")]
    comments = [(c.get("Source", ""), c.text or "") for c in el.findall(_GPML_NS + "Comment")
                if (c.text or "").strip()]
    brefs = [b.text for b in el.findall(_GPML_NS + "BiopaxRef") if b.text]
    xr = el.find(_GPML_NS + "Xref")
    xref = (xr.get("Database", ""), xr.get("ID", "")) if xr is not None else ("", "")
    return {"attrs": attrs, "comments": comments, "biopaxrefs": brefs, "xref": xref}


def _prod_payload_2021(el):
    """Annotation payload from a GPML2021 element, mapped to the SAME shape as the
    2013a payload: Property(key/value)->attrs, CitationRef(elementRef)->biopaxrefs
    (the 2021 Citation elementId is reused verbatim as the 2013a bp:PublicationXref
    rdf:id, so the reference id carries across unchanged), Comment(source)->comments,
    Xref(dataSource/identifier)->xref."""
    ns = _GPML_NS_2021
    attrs = [(p.get("key"), p.get("value")) for p in el.findall(ns + "Property")]
    comments = [(c.get("source", ""), c.text or "") for c in el.findall(ns + "Comment")
                if (c.text or "").strip()]
    brefs = [cr.get("elementRef") for cr in el.findall(ns + "CitationRef") if cr.get("elementRef")]
    xr = el.find(ns + "Xref")
    xref = (xr.get("dataSource", ""), xr.get("identifier", "")) if xr is not None else ("", "")
    return {"attrs": attrs, "comments": comments, "biopaxrefs": brefs, "xref": xref}


def _biopax_from_2021(root):
    """Synthesise the 2013a <Biopax> OWL block from a GPML2021 <Citations> list so the
    inherited BiopaxRefs resolve. rdf:id = the 2021 Citation elementId (verbatim)."""
    ns = _GPML_NS_2021
    cites = root.find(ns + "Citations")
    if cites is None:
        return ""
    dt = 'rdf:datatype="http://www.w3.org/2001/XMLSchema#string"'
    blocks = []
    for c in cites.findall(ns + "Citation"):
        eid = c.get("elementId")
        xr = c.find(ns + "Xref")
        if not eid or xr is None:
            continue
        pmid = xr.get("identifier", "")
        db = xr.get("dataSource", "")
        db = "PubMed" if db.lower() == "pubmed" else db
        blocks.append(
            '    <bp:PublicationXref xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#" '
            f'xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" rdf:id={quoteattr(eid)}>\n'
            f'      <bp:ID {dt}>{escape(pmid)}</bp:ID>\n'
            f'      <bp:DB {dt}>{escape(db)}</bp:DB>\n'
            f'      <bp:TITLE {dt} />\n'
            f'      <bp:SOURCE {dt} />\n'
            f'      <bp:YEAR {dt} />\n'
            '    </bp:PublicationXref>')
    if not blocks:
        return ""
    return "<Biopax>\n" + "\n".join(blocks) + "\n  </Biopax>"


def default_prod_dir() -> Path:
    """The production converter's per-pathway GPML (fully annotated). The layout
    re-uses these annotations rather than reproducing the converter."""
    return Path(__file__).resolve().parents[2] / "converted_2013a" / "individual_pathways"


# --- Fallback Xref policy (replicated from the production converter) ----------
# Faithful copy of Cyc_to_wiki/scripts/build_functions/build_gene_data_nodes.py
# :get_primary_gene_xref and build_protein_data_nodes.py:get_primary_protein_xref
# (read 2026-07-03). Used ONLY when the GPML2021 annotation-donor join misses: the
# donor annotates enzymes at monomer/complex granularity, but cofarc displays the
# individual subunit genes / monomers, so those nodes would otherwise ship an empty
# <Xref> even though genes.dat / proteins.dat carry a resolvable identifier (audited
# 2026-07-03, ~464 GeneProduct + 3 Protein instances). A gene/protein Xref is never
# legitimately empty (production always emits at least a plantcyc unique-id), so
# filling a *previously-empty* one is always correct; inherited non-empty Xrefs and
# Metabolite nodes (InChIKey policy, legitimately empty when no InChIKey) are left
# untouched. Kept self-contained so the Cyc_to_wiki clone stays pristine.
_GENE_XREF_PRIORITY = [
    'ENTREZ', 'NCBI-GENE', 'ENTREZ-GENE', 'HGNC', 'HGNC-SYMBOL',
    'ENSEMBL', 'ENSEMBL-PLANT', 'ENSEMBL-PLANTS', 'UNIPROT', 'SWISSPROT', 'TREMBL',
    'BIOCYC', 'CHLAMYCYC1', 'TAIR', 'MGI', 'SGD', 'FLYBASE', 'ZFIN', 'WORMBASE',
    'MAIZEGDB', 'GRAMENE-GENES-DB', 'GRAMENE', 'IRGSP', 'PLANTGDB', 'PHYTOZOME', 'TIGR',
    'REFSEQ', 'GENBANK', 'EMBL',
]
_GENE_XREF_MAP = {
    'ENTREZ': 'Entrez Gene', 'NCBI-GENE': 'Entrez Gene', 'ENTREZ-GENE': 'Entrez Gene',
    'HGNC': 'hgnc', 'HGNC-SYMBOL': 'hgnc.symbol',
    'ENSEMBL': 'ensembl', 'ENSEMBL-PLANT': 'Ensembl Plants', 'ENSEMBL-PLANTS': 'Ensembl Plants',
    'UNIPROT': 'uniprot', 'SWISSPROT': 'uniprot', 'TREMBL': 'uniprot',
    'BIOCYC': 'biocyc', 'CHLAMYCYC1': 'biocyc', 'TAIR': 'TAIR gene name',
    'MAIZEGDB': 'Gramene Maize', 'GRAMENE-GENES-DB': 'Gramene Genes DB',
    'GRAMENE': 'Gramene Genes DB', 'IRGSP': 'IRGSP Gene', 'PLANTGDB': 'PlantGDB',
    'PHYTOZOME': 'Phytozome', 'TIGR': 'TIGR', 'MGI': 'MGI', 'SGD': 'SGD',
    'FLYBASE': 'FlyBase', 'ZFIN': 'ZFIN', 'WORMBASE': 'WormBase',
    'GENBANK': 'ncbiprotein', 'REFSEQ': 'refseq', 'EMBL': 'ena.embl',
    'KEGG': 'kegg.genes', 'BRENDA': 'brenda', 'EC-CODE': 'ec-code', 'INTERPRO': 'interpro',
    'PFAM': 'pfam', 'SMART': 'smart', 'HOMOLOGENE': 'homologene', 'STRING': 'string',
}
_PROT_XREF_PRIORITY = [
    'ENTREZ', 'NCBI-GENE', 'ENTREZ-GENE', 'HGNC', 'HGNC-SYMBOL',
    'ENSEMBL', 'ENSEMBL-PLANT', 'ENSEMBL-PLANTS', 'UNIPROT', 'SWISS-PROT', 'TREMBL',
    'BIOCYC', 'CHLAMYCYC1', 'NCBI-PROTEIN-ID', 'NCBI-PROTEIN', 'REFSEQ',
    'PDB', 'INTERPRO', 'PFAM', 'IPI', 'BRENDA', 'MACIE', 'RESID', 'SMART', 'SUPFAM',
    'PHOSPHOSITE', 'STRING', 'SUBSTRATEB', 'TTD', 'SWISS-MODEL', 'SPRINT',
    'GENBANK', 'PIR', 'TAIR', 'TAIR-PROTEIN', 'ARAPORT',
]
_PROT_XREF_MAP = {
    'ENTREZ': 'Entrez Gene', 'NCBI-GENE': 'Entrez Gene', 'ENTREZ-GENE': 'Entrez Gene',
    'HGNC': 'hgnc', 'HGNC-SYMBOL': 'hgnc.symbol',
    'ENSEMBL': 'ensembl', 'ENSEMBL-PLANT': 'Ensembl Plants', 'ENSEMBL-PLANTS': 'Ensembl Plants',
    'UNIPROT': 'uniprot', 'SWISS-PROT': 'uniprot', 'TREMBL': 'uniprot',
    'BIOCYC': 'biocyc', 'CHLAMYCYC1': 'biocyc', 'BRENDA': 'brenda', 'INTERPRO': 'interpro',
    'IPI': 'IPI', 'MACIE': 'macie', 'NCBI-PROTEIN-ID': 'ncbiprotein', 'NCBI-PROTEIN': 'ncbiprotein',
    'PDB': 'pdb', 'PFAM': 'pfam', 'PHOSPHOSITE': 'phosphosite.protein', 'RESID': 'resid',
    'SMART': 'smart', 'SPRINT': 'SPRINT', 'STRING': 'string', 'SUBSTRATEB': 'SubstrateDB',
    'SUPFAM': 'supfam', 'SWISS-MODEL': 'swiss-model', 'TTD': 'ttd.target',
    'TAIR': 'TAIR gene name', 'TAIR-PROTEIN': 'TAIR gene name', 'ARAPORT': 'TAIR gene name',
    'REFSEQ': 'refseq', 'GENBANK': 'GenBank', 'PIR': 'PIR',
}
_DBLINK_RE = re.compile(r'\((\w+)\s+"([^"]+)"')


def _fallback_xref(node_type, frame_id, rec):
    """(Database, ID) for a GeneProduct/Protein node via the production Xref policy,
    or None. `frame_id` is the node's BioCyc UNIQUE-ID; `rec` its genes/proteins.dat
    record ({attr: [values]} from parse_all) or None."""
    refs = {}
    for dl in (rec.get("DBLINKS", []) if rec else []):
        m = _DBLINK_RE.match(dl)
        if m:
            refs[m.group(1)] = m.group(2)          # last occurrence wins (matches production)
    prio, mp = ((_GENE_XREF_PRIORITY, _GENE_XREF_MAP) if node_type == "GeneProduct"
                else (_PROT_XREF_PRIORITY, _PROT_XREF_MAP))
    for k in prio:                                  # highest-priority DBLINK
        if k in refs and k in mp:
            return mp[k], refs[k]
    for k, v in refs.items():                       # else first mappable DBLINK
        if k in mp:
            return mp[k], v
    if node_type == "GeneProduct" and frame_id.startswith("AT") and "G" in frame_id:
        return "TAIR gene name", frame_id           # Arabidopsis AT*G fallback
    return "plantcyc", frame_id                     # final fallback: PlantCyc unique-id


def load_prod_annotations(pathway_id: str, prod_dir) -> tuple:
    """Read the production GPML for this pathway and return
    (ann_by_uid, pathway_ann, biopax_xml, organism) so the re-laid-out nodes can
    inherit ALL of the converter's annotations. Join key = BioCyc frame id, stored
    as each node's `UniqueID` (a 2013a Attribute or a 2021 Property).

    Schema-aware: the donor may be GPML2013a (converted_2013a/) or GPML2021 (the
    always-present build output). The 2021 branch is preferred because the
    GPML2021->2013a downconversion fails for ~28% of pathways (Group.Xref) and those
    empty 2013a files would inherit nothing (todo-0011). Both branches return the
    SAME payload shape; the 2021 <Citations> list is synthesised into a 2013a
    <Biopax> block so inherited BiopaxRefs still resolve.

    ann_by_uid[UniqueID] = {"attrs":[(k,v)], "comments":[(src,text)],
                            "biopaxrefs":[id], "xref":(db,id)}
    pathway_ann = same payload for the <Pathway> root (description, citations).
    biopax_xml  = the <Biopax> citation block (verbatim for 2013a; synthesised for 2021).
    organism    = the donor's organism string, for the <Pathway Organism=...>.
    Returns ({}, None, "", None) when the production file is absent/unreadable."""
    prod_dir = Path(prod_dir)
    ck = str(prod_dir / pathway_id)
    if ck in _PROD_CACHE:
        return _PROD_CACHE[ck]
    f = prod_dir / (pathway_id + ".gpml")
    # Absent, empty, or unreadable production file -> no annotations to inherit.
    # (An empty file occurs when the GPML2021->2013a downconversion failed for this
    # pathway, e.g. SUCSYN-PWY; the layout still emits a valid, un-annotated GPML.)
    empty = ({}, None, "", None)
    if not f.exists() or f.stat().st_size == 0:
        _PROD_CACHE[ck] = empty
        return empty
    try:
        root = ET.parse(f).getroot()
    except ET.ParseError:                             # malformed/partial production file
        _PROD_CACHE[ck] = empty
        return empty

    if root.tag == _GPML_NS_2021 + "Pathway":         # GPML2021 donor (preferred)
        ns = _GPML_NS_2021
        ann = {}
        for parent_tag, child_tag in (("DataNodes", "DataNode"), ("Groups", "Group")):
            parent = root.find(ns + parent_tag)
            if parent is None:
                continue
            for dn in parent.findall(ns + child_tag):
                uid = next((p.get("value") for p in dn.findall(ns + "Property")
                            if p.get("key") == "UniqueID"), None)
                if uid:
                    ann[uid] = _prod_payload_2021(dn)
        pathway_ann = _prod_payload_2021(root)
        desc = root.find(ns + "Description")          # pathway free-text -> a Comment
        if desc is not None and (desc.text or "").strip():
            pathway_ann["comments"].insert(0, ("", desc.text.strip()))
        res = (ann, pathway_ann, _biopax_from_2021(root), root.get("organism"))
    else:                                             # GPML2013a donor
        ann = {}
        for dn in root.iter(_GPML_NS + "DataNode"):
            uid = next((a.get("Value") for a in dn.findall(_GPML_NS + "Attribute")
                        if a.get("Key") == "UniqueID"), None)
            if uid:
                ann[uid] = _prod_payload_2013a(dn)
        pathway_ann = _prod_payload_2013a(root)       # pathway-level description + citations
        txt = read_text(f)                            # raw <Biopax> block, emitted verbatim
        i, j = txt.find("<Biopax>"), txt.find("</Biopax>")
        biopax_xml = txt[i:j + len("</Biopax>")] if (i != -1 and j != -1) else ""
        res = (ann, pathway_ann, biopax_xml, root.get("Organism"))

    _PROD_CACHE[ck] = res
    return res


def build(pathway_id: str, data_dir: Path, prod_dir=None):
    data_dir = Path(data_dir)
    prod_dir = Path(prod_dir) if prod_dir is not None else default_prod_dir()
    prod_ann, pathway_ann, biopax_xml, prod_organism = load_prod_annotations(pathway_id, prod_dir)
    PWY = parse_all(data_dir / "pathways.dat")
    RXN = parse_all(data_dir / "reactions.dat")
    CPD = parse_all(data_dir / "compounds.dat")
    ENZ = parse_all(data_dir / "enzrxns.dat")     # enzyme-reaction -> ENZYME (protein)
    PROT = parse_all(data_dir / "proteins.dat")   # protein -> GENE / COMPONENTS
    GENE = parse_all(data_dir / "genes.dat")      # gene -> COMMON-NAME / accession

    pwy = PWY.get(pathway_id)
    if not pwy:
        sys.exit(f"pathway {pathway_id} not found in pathways.dat")

    # reactions + reaction layouts (primaries + direction) + predecessor ordering,
    # transitively expanded through sub-pathways so super-pathways (whose REACTION-LIST
    # is only sub-pathway ids) resolve to their leaf reactions and draw like PMN.
    reactions, layouts, pred_succ = expand_pathway(pathway_id, PWY)

    # per-reaction full LEFT/RIGHT + EC, and drawn substrate/product sets
    rxn_info = {}
    for r in reactions:
        rr = RXN.get(r)
        if not rr:
            continue
        left = [lisp_tokens(x)[0] if x.startswith("(") else x.split()[0]
                for x in rr.get("LEFT", [])]
        right = [lisp_tokens(x)[0] if x.startswith("(") else x.split()[0]
                 for x in rr.get("RIGHT", [])]
        lay = layouts.get(r, {"left_primaries": left[:1], "right_primaries": right[:1],
                              "direction": "L2R"})
        # a side with no layout primary (e.g. RIGHT-PRIMARIES empty) falls back to
        # reactions.dat so the reaction still has a substrate and a product.
        lp = lay["left_primaries"] or left[:1]
        rp = lay["right_primaries"] or right[:1]
        if lay["direction"] == "R2L":
            subs, prods = rp, lp
            consumed = set(right)
        else:
            subs, prods = lp, rp
            consumed = set(left)
        primaries = set(lp) | set(rp)
        cofactors = [c for c in (left + right) if c not in primaries]
        ec = (rr.get("EC-NUMBER", [""])[0] or "").replace("EC-", "")
        reversible = (rr.get("REACTION-DIRECTION", [""])[0] or "").strip().upper() == "REVERSIBLE"
        rxn_info[r] = {
            "subs": [s for s in subs if s], "prods": [p for p in prods if p],
            "consumed": consumed, "cofactors": cofactors, "ec": ec,
            "reversible": reversible,
            "enzrxns": rr.get("ENZYMATIC-REACTION", []),
        }

    # compound labels (lazy cache)
    _name_cache = {}
    def label_of(cid: str) -> str:
        if cid not in _name_cache:
            cr = CPD.get(cid)
            nm = cr.get("COMMON-NAME", [cid])[0] if cr else cid
            _name_cache[cid] = clean_label(nm) or cid
        return _name_cache[cid]

    # ---- enzyme resolution: reaction -> ENZYMATIC-REACTION -> ENZYME(protein) ->
    # GENE (monomer) or COMPONENTS (complex -> monomers -> genes). The real
    # gene/protein nodes, not an EC placeholder. --------------------------------
    def resolve_enzymes(enzrxn_ids):
        out, seen, visited = [], set(), set()
        def expand(pid):
            # A `visited` set (not a fixed depth cap) guards against cyclic
            # COMPONENTS membership: photosystem/respiratory super-complexes nest
            # complex-of-complexes several levels deep (e.g. PlantCyc PWY-101's
            # CPLX4LZ-235 holds PSII subunit monomers at COMPONENTS depth 5-8),
            # so a shallow cap silently dropped their genes.
            p = PROT.get(pid)
            if not p or pid in visited:
                return
            visited.add(pid)
            if p.get("GENE"):
                for g in p["GENE"]:
                    if g in seen:
                        continue
                    seen.add(g)
                    gr = GENE.get(g)
                    glabel = clean_label((gr.get("COMMON-NAME", [g])[0] if gr else g)) or g
                    plabel = clean_label(p.get("COMMON-NAME", [pid])[0]) or pid
                    out.append({"protein": pid, "plabel": plabel, "gene": g, "glabel": glabel})
            elif p.get("COMPONENTS"):
                for c in p["COMPONENTS"]:
                    expand(c)
            else:                                   # protein with no gene mapping
                if ("P", pid) not in seen:
                    seen.add(("P", pid))
                    out.append({"protein": pid, "plabel": clean_label(p.get("COMMON-NAME", [pid])[0]) or pid,
                                "gene": None, "glabel": None})
        for erx in enzrxn_ids:
            e = ENZ.get(erx)
            if not e:
                continue
            for prot_id in e.get("ENZYME", []):
                expand(prot_id)
        return out

    # ---- metabolite flow graph: primary substrate -> primary product --------
    succ = defaultdict(list)   # metabolite -> [metabolite]
    indeg = defaultdict(int)
    metabolites = set()
    edge_rxn = {}              # (s,p) -> reaction (main reaction that links them)
    primary_rxns = defaultdict(set)   # metabolite -> {reactions where it is a primary}
    for r in reactions:
        info = rxn_info.get(r)
        if not info:
            continue
        for s in info["subs"]:
            metabolites.add(s)
            primary_rxns[s].add(r)
            for p in info["prods"]:
                metabolites.add(p)
                primary_rxns[p].add(r)
                if p not in succ[s]:
                    succ[s].append(p)
                    indeg[p] += 1
                    edge_rxn.setdefault((s, p), r)
    # INVARIANT: a REACTION-LAYOUT primary is NEVER cloned -- EVERY primary gets its
    # own real node, REGARDLESS of whether pick_main_pair (which only ever picks
    # subs[0]/prods[0]) or a ring backbone segment happened to choose it as an
    # endpoint anywhere. Without a real node a metabolite gets cloned independently by
    # every reaction that touches it (both the ring aux-fallback and the non-ring
    # emit_role_group draw a real edge to nodes[gid(m)] when it exists, else a clone;
    # the bug was that the node never existed). For a primary shared by >=2 reactions
    # this silently severed the visual backbone (regression class: ARGSYNBSUB-PWY's
    # L-ORNITHINE, GLYOXYLATE-BYPASS's ACETYL-COA). A single-occurrence primary severs
    # nothing (there is only the one reaction to connect to), but cloning it still
    # violated the invariant, so the criterion is widened from >=2 to >=1 -- i.e.
    # every primary -- and such metabolites (e.g. CALVIN-PWY's CO2 in RuBisCO,
    # PWY-6963's ammonium in glutamine synthetase) are no longer cloned. [todo-0012]
    shared_primaries = set(primary_rxns)      # every metabolite that is any reaction's primary

    # ---- metabolite predecessors (for cycle start / feeder detection) --------
    pred = defaultdict(set)
    for s in sorted(metabolites):
        for p in succ[s]:
            pred[p].add(s)

    # ---- cycle detection: SCCs on the metabolite flow graph ------------------
    sccs = tarjan_scc(succ, sorted(metabolites))
    scc_of = {m: i for i, comp in enumerate(sccs) for m in comp}   # total map

    # ---- ring detection + ear decomposition ----------------------------------
    # For each SCC (>=3) pick a backbone simple cycle: prefer PMN's curated order
    # (PREDECESSORS reaction cycle, item 2), else the longest simple cycle in the
    # metabolite graph. Draw that backbone as a circle; SCC members not on the
    # backbone are "ears" placed as outward spokes (item 1, e.g. Calvin's
    # transketolase/aldolase cross-links). Prefer whichever backbone is longer,
    # tie -> PREDECESSORS (curator order).  pred_succ is the union across the pathway
    # chain (super + sub-pathways), computed by expand_pathway above.
    ring_order = {}       # scc_idx -> [backbone metabolites in ring order]
    ring_ears = {}        # scc_idx -> [ear metabolites]
    ring_center = {}      # scc_idx -> (Cx, Cy, R)  (filled after layering)
    ring_angle = {}       # metabolite -> angle on its ring
    rxn_ring_edges = defaultdict(list)   # reaction -> [(u, v), ...] backbone segments
    for i, comp in enumerate(sccs):
        if len(comp) < 3:
            continue
        S = set(comp)
        pred_order = order_ring_from_predecessors(S, edge_rxn, pred_succ, rxn_info) or []
        graph_cycle = find_ring_cycle(S, succ)
        order = graph_cycle if len(graph_cycle) > len(pred_order) else pred_order
        if len(order) < 3:
            continue                             # no usable simple cycle
        ring_order[i] = order
        ring_ears[i] = [m for m in sorted(S) if m not in set(order)]
        n = len(order)
        for k in range(n):
            u, v = order[k], order[(k + 1) % n]
            r = edge_rxn.get((u, v))
            if r is not None:
                rxn_ring_edges[r].append((u, v))
    ring_scc_idx = set(ring_order.keys())
    ring_backbone = {m for i in ring_scc_idx for m in ring_order[i]}   # on the circle
    ring_ear_set = {m for i in ring_scc_idx for m in ring_ears[i]}     # spokes
    ring_scc_all = ring_backbone | ring_ear_set                       # every ring-SCC member
    ring_placed = set(ring_backbone)

    # ---- layering graph: ring SCCs -> one super-node; then drop DFS back-edges
    # so every remaining cycle (non-ring SCCs) becomes a DAG for layering. ------
    def comp_id(m):
        return ("SCC", scc_of[m]) if scc_of[m] in ring_scc_idx else m
    q = defaultdict(list)
    cnodes = set()
    for s in sorted(metabolites):
        cnodes.add(comp_id(s))
        for p in succ[s]:
            a, b = comp_id(s), comp_id(p)
            cnodes.add(b)
            if a != b and b not in q[a]:
                q[a].append(b)
    back, color = set(), {}
    def find_back(u):
        color[u] = 1
        for v in q[u]:
            c = color.get(v, 0)
            if c == 1:
                back.add((u, v))
            elif c == 0:
                find_back(v)
        color[u] = 2
    for u in sorted(cnodes, key=str):
        if color.get(u, 0) == 0:
            find_back(u)
    csucc, cindeg = defaultdict(list), defaultdict(int)
    for a in sorted(q, key=str):
        for b in q[a]:
            if (a, b) not in back:
                csucc[a].append(b); cindeg[b] += 1
    for n_ in cnodes:
        cindeg.setdefault(n_, 0)

    # ---- longest-path layering on the DAG (same algorithm) -------------------
    clayer = {n_: 0 for n_ in cnodes}
    for _ in range(len(cnodes) + 1):
        changed = False
        for s in sorted(cnodes, key=str):
            for p in csucc[s]:
                if clayer[p] < clayer[s] + 1:
                    clayer[p] = clayer[s] + 1; changed = True
        if not changed:
            break

    # ---- column assignment: Sugiyama ORDERING (barycenter crossing reduction)
    # + priority coordinate packing. Long edges spanning >1 layer are NOT split
    # into dummy nodes, so the barycenter pass is an APPROXIMATE crossing minimiser
    # that can occasionally do worse than the old trunk-DFS on ring-heavy graphs.
    # We therefore compute BOTH assignments, count layer crossings on the condensed
    # graph, and keep whichever is fewer (tie -> DFS, which keeps the trunk straight)
    # -- so this pass never regresses backbone crossings vs the original.
    maxL = max(clayer.values()) if clayer else 0
    cpred = defaultdict(list)
    for a in csucc:
        for b in csucc[a]:
            cpred[b].append(a)

    def _ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])

    def crossings(colmap):
        """Geometric crossings of the condensed edges in (col, layer) space -- the
        same proper-intersection test used to score the emitted backbone."""
        seg = [((colmap[a], clayer[a]), (colmap[b], clayer[b]), (a, b))
               for a in csucc for b in csucc[a] if a != b]
        n = 0
        for i in range(len(seg)):
            a1, a2, ra = seg[i]
            for j in range(i + 1, len(seg)):
                b1, b2, rb = seg[j]
                if set(ra) & set(rb):
                    continue
                if (_ccw(b1, b2, a1) > 0) != (_ccw(b1, b2, a2) > 0) and \
                   (_ccw(a1, a2, b1) > 0) != (_ccw(a1, a2, b2) > 0):
                    n += 1
        return n

    # -- candidate A: the original trunk-DFS assignment (unchanged) --------------
    ccol_dfs, _cstate = {}, {"max_col": -1}
    _croots = sorted([n_ for n_ in cnodes if cindeg[n_] == 0], key=lambda n_: (clayer[n_], str(n_)))
    def _cassign(node, c, seen):
        if node in ccol_dfs or node in seen:
            return
        seen.add(node)
        ccol_dfs[node] = c
        _cstate["max_col"] = max(_cstate["max_col"], c)
        for j, k in enumerate(sorted(csucc[node], key=lambda k: (clayer[k], str(k)))):
            _cassign(k, c if j == 0 else _cstate["max_col"] + 1, seen)
    for r_ in _croots:
        _cassign(r_, _cstate["max_col"] + 1, set())
    for n_ in sorted(cnodes, key=str):
        ccol_dfs.setdefault(n_, _cstate["max_col"] + 1)

    # -- candidate B: barycenter ordering + priority coordinate packing ----------
    layers = defaultdict(list)
    for n_ in cnodes:
        layers[clayer[n_]].append(n_)
    seen_i, init_ord, _c = set(), {}, [0]           # DFS pre-order seed (trunk-ish)
    for _root in _croots + sorted(cnodes, key=str):
        if _root in seen_i:
            continue
        st = [_root]
        while st:
            u = st.pop()
            if u in seen_i:
                continue
            seen_i.add(u); init_ord[u] = _c[0]; _c[0] += 1
            for v in sorted(csucc[u], key=lambda k: (clayer[k], str(k)), reverse=True):
                if v not in seen_i:
                    st.append(v)
    for L in layers:
        layers[L].sort(key=lambda n_: init_ord[n_])
    for _it in range(8):                            # phase 1: barycenter -> ORDER
        down = (_it % 2 == 0)
        pos = {n_: i for LL in layers for i, n_ in enumerate(layers[LL])}
        seq = range(1, maxL + 1) if down else range(maxL - 1, -1, -1)
        adj = cpred if down else csucc
        adjL = -1 if down else 1
        for L in seq:
            def bary(n_, _L=L, _adj=adj, _adjL=adjL):
                ns = [pos[m] for m in _adj[n_] if clayer[m] == _L + _adjL]
                return sum(ns) / len(ns) if ns else pos[n_]
            layers[L] = sorted(layers[L], key=lambda n_: (bary(n_), pos[n_]))
    col = {n_: i for LL in layers for i, n_ in enumerate(layers[LL])}
    for _it in range(14):                           # phase 2: aligned integer columns
        down = (_it % 2 == 0)
        seq = range(1, maxL + 1) if down else range(maxL - 1, -1, -1)
        adj = cpred if down else csucc
        for L in seq:
            des = []
            for n_ in layers[L]:
                nb = sorted(col[m] for m in adj[n_])
                des.append((n_, nb[len(nb) // 2] if nb else col[n_]))
            if _it % 4 < 2:                          # pack left-to-right
                prev = -10 ** 9
                for n_, d in des:
                    c = d if d > prev else prev + 1
                    col[n_] = c; prev = c
            else:                                    # pack right-to-left
                nxt = 10 ** 9
                for n_, d in reversed(des):
                    c = d if d < nxt else nxt - 1
                    col[n_] = c; nxt = c
    used = sorted(set(col.values()))
    remap = {c: i for i, c in enumerate(used)}
    ccol_bary = {n_: remap[col[n_]] for n_ in cnodes}

    # -- keep the better of the two (never worse than the original DFS) ----------
    ccol = ccol_bary if crossings(ccol_bary) < crossings(ccol_dfs) else ccol_dfs
    max_ccol = max(ccol.values()) if ccol else 0

    # ---- coordinates ---------------------------------------------------------
    X0, COL_DX = 300.0, 380.0
    Y0, ROW_DY = 90.0, 150.0
    COF_DX, COF_DY, ENZ_DX = 180.0, 50.0, 130.0
    MIN_R, NODE_ARC, PAD, ENZ_OUT = 170.0, 200.0, 60.0, 75.0
    RING_ENZ_GAP = 30.0        # gap from ring rim to the inner edge of a ring reaction's enzyme block
    COF_R, COF_STEP_RING = 105.0, 72.0   # ring cofactor fan: closer to the rim + tighter spacing (short spurs)

    EAR_R0, EAR_DR = 150.0, 55.0     # first ear ring radius offset / per-ear step
    ring_R = {i: max(MIN_R, len(ring_order[i]) * NODE_ARC / (2 * math.pi))
              for i in ring_scc_idx}
    maxL = max(clayer.values()) if clayer else 0
    maxC = max(ccol.values()) if ccol else 0
    # reserve the ring's full radial footprint (ring + outward cofactor cluster,
    # and any ear spokes), so nothing spills into a neighbouring grid cell.
    rR_layer, rR_col = defaultdict(float), defaultdict(float)
    for i in ring_scc_idx:
        sup = ("SCC", i)
        ear_reach = EAR_R0 + EAR_DR * max(0, len(ring_ears[i]) - 1) + 90 if ring_ears[i] else 0.0
        foot = ring_R[i] + max(COF_DX, ear_reach) + 60.0
        rR_layer[clayer[sup]] = max(rR_layer[clayer[sup]], foot)
        rR_col[ccol[sup]] = max(rR_col[ccol[sup]], foot)

    # main substrate->product pair(s) per reaction (ring reactions use backbone
    # segments); metabolites that are never a main endpoint are pure feeders and
    # get cloned per reaction (item 3) instead of a shared node with long edges.
    enz_of = {r: resolve_enzymes(rxn_info[r]["enzrxns"]) for r in reactions if rxn_info.get(r)}
    main_pair = {}
    for r in reactions:
        info = rxn_info.get(r)
        if not info or not info["subs"] or not info["prods"]:
            continue
        segs = rxn_ring_edges.get(r)
        main_pair[r] = list(segs) if segs else [pick_main_pair(info["subs"], info["prods"], succ)]
    endpoint_mets = {m for segs in main_pair.values() for (a, b) in segs for m in (a, b)}

    # dynamic backbone length: give each non-ring segment vertical room in
    # proportion to how much hangs off that reaction (cofactor/feeder clones +
    # the isozyme group's row height), so heavy reactions stretch the backbone
    # instead of cramming or pushing their enzyme group far out (which lengthens
    # the catalysis line). The isozyme group counts as its ROW HEIGHT here.
    seg_demand = defaultdict(float)              # condensed layer L -> px below it
    for r, segs in main_pair.items():
        s0, p0 = segs[0]
        if s0 in ring_placed and p0 in ring_placed:
            continue                             # ring reaction -> circle geometry
        info = rxn_info[r]
        n_cof = len(info["cofactors"]) + max(0, len(info["subs"]) - 1) + max(0, len(info["prods"]) - 1)
        grp_rows = min(len(enz_of.get(r, [])), 6)
        demand = min(450.0, max(n_cof * 78.0, grp_rows * 42.0))
        seg_demand[clayer[comp_id(s0)]] = max(seg_demand[clayer[comp_id(s0)]], demand)

    yc = {0: round(Y0 + rR_layer[0], 1)}
    for L in range(1, maxL + 1):
        yc[L] = round(yc[L - 1] + max(ROW_DY, rR_layer[L - 1] + rR_layer[L] + PAD,
                                      seg_demand[L - 1] + PAD), 1)
    xc = {0: round(X0 + rR_col[0], 1)}
    for C in range(1, maxC + 1):
        xc[C] = round(xc[C - 1] + max(COL_DX, rR_col[C - 1] + rR_col[C] + PAD), 1)

    nodes: dict[str, Node] = {}
    for m in sorted(metabolites):               # non-ring intermediates: grid cell
        if m in ring_scc_all or (m not in endpoint_mets and m not in shared_primaries):
            continue                            # ring members + pure feeders handled elsewhere
        cm = comp_id(m)
        nodes[gid(m)] = Node(gid(m), label_of(m), "Metabolite", xc[ccol[cm]], yc[clayer[cm]], uid=m)
    for i in sorted(ring_scc_idx):              # ring backbone: on a circle
        sup = ("SCC", i)
        Cx, Cy, R = xc[ccol[sup]], yc[clayer[sup]], ring_R[i]
        ring_center[i] = (Cx, Cy, R)
        order = ring_order[i]; n = len(order)
        for k, m in enumerate(order):
            a = -math.pi / 2 + k * 2 * math.pi / n     # start node at 12 o'clock
            ring_angle[m] = a
            nodes[gid(m)] = Node(gid(m), label_of(m), "Metabolite",
                                 round(Cx + R * math.cos(a), 1), round(Cy + R * math.sin(a), 1), uid=m)
        # ears: SCC members off the backbone, placed as outward spokes. Ears that
        # touch the backbone go first; ear->ear chains then attach to an
        # already-placed ear (extending its spoke outward) so a chained ear sits
        # by its real partner rather than defaulting onto the 12 o'clock node.
        ecount = defaultdict(int)
        ear_ang, ear_rad = {}, {}
        def place_ear(m, base_ang, base_r, nb):
            k = ecount[nb]; ecount[nb] += 1
            off = 0.0 if k == 0 else math.radians(15) * ((k + 1) // 2) * (1 if k % 2 else -1)
            ang, rr = base_ang + off, base_r + EAR_R0 + EAR_DR * k
            ear_ang[m], ear_rad[m], ring_angle[m] = ang, rr, ang
            nodes[gid(m)] = Node(gid(m), label_of(m), "Metabolite",
                                 round(Cx + rr * math.cos(ang), 1), round(Cy + rr * math.sin(ang), 1), uid=m)
        remaining = sorted(ring_ears[i])
        for _pass in range(len(remaining) + 1):
            if not remaining:
                break
            progress = False
            for m in list(remaining):
                bb = [w for w in order if (m, w) in edge_rxn or (w, m) in edge_rxn]
                if bb:
                    place_ear(m, ring_angle[min(bb)], R, min(bb)); remaining.remove(m); progress = True
                else:
                    en = sorted(w for w in ear_ang if (m, w) in edge_rxn or (w, m) in edge_rxn)
                    if en:
                        place_ear(m, ear_ang[en[0]], ear_rad[en[0]], en[0])
                        remaining.remove(m); progress = True
            if not progress:                     # only disconnected ears remain
                for m in remaining:
                    place_ear(m, ring_angle[order[0]], R, order[0])
                remaining = []

    interactions = []   # (start_gid, start_rel, end_gid, end_rel, arrowhead, anchor_gid|None, ec)
    anchor_pos = {}     # anchor_gid -> (x, y)
    pair_use = defaultdict(int)   # unordered node pair -> #reactions drawn on it
    dropped = set()               # reactions whose main substrate == product (not drawn)

    def ring_unit(Cx, Cy, ax, ay, met):
        """Unit vector centre->anchor. Degenerates to (0,0) when the anchor sits
        exactly on the ring centre (a chord that is a diameter, e.g. any chord
        connecting opposite vertices of an even-sized ring) -- fall back to met's
        own rim angle, a non-zero direction unique to that metabolite, so several
        degenerate chords sharing a ring still fan out instead of all stacking on
        the centre."""
        ux, uy = ax - Cx, ay - Cy
        d = math.hypot(ux, uy)
        if d < 1e-6:
            theta = ring_angle[met]
            return math.cos(theta), math.sin(theta)
        return ux / d, uy / d

    def cluster_frame(main_p, ax, ay):
        """(cofactor cluster centre, tangent unit, enzyme pos). For a ring reaction
        both sit on the outward radial through the anchor -- enzyme just outside the
        arc (R+ENZ_OUT from centre), cofactors farther (R+COF_DX)."""
        if main_p in ring_placed:
            Cx, Cy, R = ring_center[scc_of[main_p]]
            ux, uy = ring_unit(Cx, Cy, ax, ay, main_p)
            return ((Cx + (R + COF_DX) * ux, Cy + (R + COF_DX) * uy), (-uy, ux),
                    (Cx + (R + ENZ_OUT) * ux, Cy + (R + ENZ_OUT) * uy))
        side = +1 if (ccol[comp_id(main_p)] == max_ccol and max_ccol > 0) else -1
        return (ax + side * COF_DX, ay), (0.0, 1.0), (ax - side * ENZ_DX, ay)

    # single occupancy grid (cells a box covers) shared by cofactor/enzyme
    # placement, so nothing lands on top of an already-placed node.
    def box_cells(cx, cy, w, h):
        return {(gx, gy)
                for gx in range(int((cx - w / 2) // 95), int((cx + w / 2) // 95) + 1)
                for gy in range(int((cy - h / 2) // 32), int((cy + h / 2) // 32) + 1)}

    occ = set()
    for n in nodes.values():
        occ.update(box_cells(n.x, n.y, n.w, n.h))

    def place_aux(gv, lab, typ, x, y, w, h, dx, dy, uid=""):
        for k in range(24):                          # nudge along (dx,dy) until free
            px, py = x + dx * 95.0 * k, y + dy * 95.0 * k
            cells = box_cells(px, py, w, h)
            if not (cells & occ):
                occ.update(cells)
                nodes[gv] = Node(gv, lab, typ, round(px, 1), round(py, 1), w, h, uid=uid)
                return nodes[gv]
        occ.update(box_cells(x, y, w, h))
        nodes[gv] = Node(gv, lab, typ, round(x, 1), round(y, 1), w, h, uid=uid)
        return nodes[gv]

    groups = []            # [(group GraphId, GroupId)] — one per catalysed reaction
    node_group = {}        # member node gid -> GroupId (emitted as GroupRef)
    group_box = {}         # group GraphId -> (cx, cy, w, h) for edge resolution

    def place_enzyme_block(enzymes, ax, ay, ebx, eby, r, anchor, ec, ring_dir=None):
        """Lay a reaction's enzymes as an aligned grid block: ONE node per isozyme
        (the GeneProduct gene node; the Protein node is a fallback used only when the
        enzyme has no gene mapping). The whole isozyme set is wrapped in a GPML Group
        (dashed box) and a SINGLE catalysis line runs group -> reaction.

        ring_dir=None (non-ring reactions): the original path -- a vertical grid
        nudged to the nearest free slot around the anchor (kept byte-identical).

        ring_dir=(ux,uy,Cx,Cy,R,arc) (RING reactions): the SAME axis-aligned grid as
        the non-ring case (vertical columns, kept upright so genes never overlap), but
        the whole block is placed radially OUTSIDE the ring near the anchor so the group
        hugs its reaction and the catalysis line is short (was up to 615px with the old
        horizontal search marching to a board corner). The block is nudged radially
        outward, then tangentially, to dodge neighbours -- it is never rotated."""
        n = len(enzymes)

        def grid_dims(maxrows):
            """Rows×cols for an n-item block filled column-major (top-to-bottom,
            wrapping to a new column at `maxrows`). Takes the fewest columns the
            row cap allows, then spreads the items evenly down those columns so
            the block carries the least empty padding: n=5,maxrows=4 -> 3×2 (one
            gap) not 4×2 (three gaps); n=5,maxrows=6 -> 5×1 (no gap)."""
            cols = int(math.ceil(n / float(maxrows)))
            rows = int(math.ceil(n / float(cols)))
            return rows, cols

        if ring_dir is not None:
            ux, uy, Cx, Cy, R, arc = ring_dir
            if n >= 8:   GW, GH, ROWH, COLW, MAXROWS = 78.0, 24.0, 30.0, 90.0, 4  # dense
            elif n >= 4: GW, GH, ROWH, COLW, MAXROWS = 88.0, 26.0, 34.0, 100.0, 4
            else:        GW, GH, ROWH, COLW, MAXROWS = 100.0, 26.0, 40.0, 150.0, 6
            rows, cols = grid_dims(MAXROWS)
            bw, bh = cols * COLW, rows * ROWH                            # axis-aligned block extent
            tx, ty = -uy, ux                                            # tangent (for sideways dodging)

            def layout_axis(bcx, bcy):                                  # UPRIGHT grid centred at (bcx,bcy)
                oy = bcy - (rows - 1) / 2.0 * ROWH
                ox = bcx - (cols - 1) / 2.0 * COLW
                out = []
                for i, ez in enumerate(enzymes):
                    row, col = i % rows, i // rows                      # same fill order as the non-ring grid
                    out.append((ez, ox + col * COLW, oy + row * ROWH))
                return out

            # place the block centre radially outside the rim (inner edge ~ R+gap), then
            # march radially outward and sideways to find a free slot; grid stays upright.
            rr0 = R + RING_ENZ_GAP + bh / 2.0
            cand = [(0.0, 0.0)]
            for k in range(1, 5):
                cand.append((k * ROWH, 0.0))                            # outward
            for dt in (0.7 * bw, -0.7 * bw, 1.3 * bw, -1.3 * bw):       # sideways (tangential) dodge
                for dr in (0.0, ROWH, 2 * ROWH):
                    cand.append((dr, dt))
            def at(dr, dt):
                bcx = Cx + (rr0 + dr) * ux + dt * tx
                bcy = Cy + (rr0 + dr) * uy + dt * ty
                return layout_axis(bcx, bcy)
            positions = at(0.0, 0.0)
            for dr, dt in cand:
                p = at(dr, dt)
                if all(not (box_cells(nx, yy, GW, GH) & occ) for _, nx, yy in p):
                    positions = p
                    break
        else:
            GW, GH, ROWH, COLW, MAXROWS = 100.0, 26.0, 40.0, 150.0, 6
            R, _ = grid_dims(MAXROWS)                    # rows; cols emerge from the wrap
            side = 1.0 if ebx <= ax else -1.0           # cofactor side (block starts opposite)
            H = R * ROWH + 50.0                         # a block's vertical footprint

            def layout(bx, by, sgn):
                oy = by - (R - 1) / 2.0 * ROWH
                out = []
                for i, ez in enumerate(enzymes):
                    row, col = i % R, i // R
                    nx = bx + sgn * col * COLW           # one node column per wrap
                    out.append((ez, nx, oy + row * ROWH))
                return out

            def free(bx, by, sgn):
                for ez, nx, yy in layout(bx, by, sgn):
                    if box_cells(nx, yy, GW, GH) & occ:
                        return False
                return True

            # The group is placed BEFORE the cofactors, so pick the nearest open slot
            # around the anchor: at each distance try the inward side (opposite where
            # the cofactors will go -> short catalysis line, no crossing) then the
            # outward side, and vertical slots before marching farther out.
            cand = []
            for d in (ENZ_DX, ENZ_DX + COLW, ENZ_DX + 2 * COLW, ENZ_DX + 3 * COLW, ENZ_DX + 4 * COLW):
                for dy in (0.0, H, -H, 2 * H, -2 * H):
                    cand.append((-side * d, dy))        # inward (opposite future cofactors)
                    cand.append((side * d, dy))         # outward
            ox, oyb, sign = ax + cand[0][0], ay, (1.0 if cand[0][0] >= 0 else -1.0)
            for dx, dy in cand:
                sgn = 1.0 if dx >= 0 else -1.0
                if free(ax + dx, ay + dy, sgn):
                    ox, oyb, sign = ax + dx, ay + dy, sgn
                    break
            positions = layout(ox, oyb, sign)

        members = []
        for ez, nx, yy in positions:
            occ.update(box_cells(nx, yy, GW, GH))
            # show the gene (GeneProduct); fall back to the protein only when the
            # enzyme has no gene mapping, so an isozyme is never dropped
            if ez["gene"]:
                node = Node(gid("G", ez["gene"], r), ez["glabel"], "GeneProduct",
                            round(nx, 1), round(yy, 1), GW, GH, uid=ez["gene"])
            else:
                node = Node(gid("P", ez["protein"], r), ez["plabel"], "Protein",
                            round(nx, 1), round(yy, 1), GW, GH, uid=ez["protein"])
            nodes[node.gid] = node
            members.append(node.gid)
        if not members:
            return
        # wrap the isozyme set in a Group and catalyse the reaction from the group
        grp_gid, grp_id = gid("GRP", r), gid("grp", r)
        PADG = 12.0
        minx = min(nodes[m].x - nodes[m].w / 2 for m in members) - PADG
        maxx = max(nodes[m].x + nodes[m].w / 2 for m in members) + PADG
        miny = min(nodes[m].y - nodes[m].h / 2 for m in members) - PADG
        maxy = max(nodes[m].y + nodes[m].h / 2 for m in members) + PADG
        gcx, gcy, gw, gh = (minx + maxx) / 2, (miny + maxy) / 2, maxx - minx, maxy - miny
        group_box[grp_gid] = (gcx, gcy, gw, gh)
        for m in members:
            node_group[m] = grp_id
        groups.append((grp_gid, grp_id))
        shim = Node(grp_gid, "", "Group", gcx, gcy, gw, gh)
        interactions.append((grp_gid, attach_rel(shim, ax, ay), anchor, (0.0, 0.0),
                             "mim-catalysis", None, ec))

    for r in reactions:
        info = rxn_info.get(r)
        if not info or not info["subs"] or not info["prods"]:
            continue
        # a ring reaction draws every backbone segment it owns (1:many); others
        # draw one line from the biological main substrate to main product.
        segments = rxn_ring_edges.get(r) or [pick_main_pair(info["subs"], info["prods"], succ)]
        seg_endpoints = {m for (a, b) in segments for m in (a, b)}   # all backbone endpoints
        # REVERSIBLE reactions get an arrowhead on the substrate end too, so the line
        # reads as a double-headed arrow (<=>), matching the PMN/PlantCyc rendering and
        # the production converter. shead is applied to the primary backbone segment
        # ONLY (line below); cofactor/side spurs stay single-headed at their receiving
        # end so a consumed cofactor's head sits on the anchor, not on the cofactor.
        shead = "mim-conversion" if info.get("reversible") else None
        for seg_i, (main_s, main_p) in enumerate(segments):
            if main_s == main_p:
                # A recycled-polymer / single-metabolite-transport reaction (e.g.
                # cellulose synthase, a membrane transporter) has no distinct
                # substrate->product PAIR to draw as a line -- but its ENZYMATIC-
                # REACTION data (isozyme genes, sometimes a large family) and its
                # real cofactor turnover (e.g. UDP-glucose -> UDP + diphosphate)
                # are still genuine curated pathway data. Unconditionally skipping
                # here used to silently drop them entirely (confirmed regression:
                # PWY-1001 cellulose synthase lost 30 genes with no visible trace).
                # Mount a small stub anchor next to the recycled metabolite instead
                # and draw its enzyme group + cofactors there; there is still no
                # main line, since there is nothing distinct on each end to connect.
                dropped.add(r)
                rec = main_s
                rnd = nodes.get(gid(rec))
                if rnd is None:
                    cm = comp_id(rec)
                    rnd = place_aux(gid(rec, r, "stub"), label_of(rec), "Metabolite",
                                     xc[ccol[cm]], yc[clayer[cm]], 80.0, 24.0, 1.0, 0.0, uid=rec)
                if not info["cofactors"] and not enz_of.get(r) and not info["ec"]:
                    continue                                # truly nothing else to show
                s_rel, p_rel = (0.0, -1.0), (1.0, 0.0)       # short stub: top edge -> right edge
                sax, say = rnd.x + s_rel[0] * rnd.w / 2, rnd.y + s_rel[1] * rnd.h / 2
                pax, pay = rnd.x + p_rel[0] * rnd.w / 2, rnd.y + p_rel[1] * rnd.h / 2
                ax, ay = round((sax + pax) / 2, 1), round((say + pay) / 2, 1)
                anchor = gid(r, "anc", str(seg_i), "self")
                anchor_pos[anchor] = (ax, ay)
                interactions.append((rnd.gid, s_rel, rnd.gid, p_rel, None, anchor, info["ec"]))

                (ccx, ccy), (tx, ty), (ex, ey) = cluster_frame(rec, ax, ay)
                ring_dir = None
                if rec in ring_placed:
                    _scc = scc_of[rec]
                    _Cx, _Cy, _R = ring_center[_scc]
                    _ux, _uy = ring_unit(_Cx, _Cy, ax, ay, rec)
                    ring_dir = (_ux, _uy, _Cx, _Cy, _R,
                                2 * math.pi / len(ring_order[_scc]))
                enzymes = enz_of.get(r, [])
                if enzymes:
                    place_enzyme_block(enzymes, ax, ay, ex, ey, r, anchor, info["ec"], ring_dir=ring_dir)
                elif info["ec"]:
                    d2 = math.hypot(ex - ax, ey - ay) or 1.0
                    n = place_aux(gid("ENZ", r), "EC " + info["ec"], "Protein", ex, ey, 90.0, 26.0,
                                  (ex - ax) / d2, (ey - ay) / d2)
                    interactions.append((n.gid, attach_rel(n, ax, ay), anchor, (0.0, 0.0),
                                         "mim-catalysis", None, info["ec"]))

                step = max(COF_DY, 30.0)
                _od = math.hypot(ccx - ax, ccy - ay) or 1.0
                odx, ody = (ccx - ax) / _od, (ccy - ay) / _od
                for i2, c in enumerate(info["cofactors"]):
                    off = (i2 - (len(info["cofactors"]) - 1) / 2.0) * step
                    n = place_aux(gid(c, r, "d"), label_of(c), "Metabolite",
                                  ccx + tx * off, ccy + ty * off, 80.0, 24.0, odx, ody, uid=c)
                    if c in info["consumed"]:
                        interactions.append((n.gid, attach_rel(n, ax, ay), anchor, (0.0, 0.0),
                                             "mim-conversion", None, info["ec"]))
                    else:
                        interactions.append((anchor, (0.0, 0.0), n.gid, attach_rel(n, ax, ay),
                                             "mim-conversion", None, info["ec"]))
                continue
            sg, pg = gid(main_s), gid(main_p)
            if sg not in nodes or pg not in nodes:
                continue
            anchor = gid(r, "anc", str(seg_i))
            anchor_list = [(0.5, anchor)]    # [(Position, anchor_gid)] children of the main line;
                                             # the non-ring branch appends extra anchors along it
            ns, npd = nodes[sg], nodes[pg]
            s_rel = attach_rel(ns, npd.x, npd.y)     # attach on the sides facing
            p_rel = attach_rel(npd, ns.x, ns.y)      # each other (shortest link)
            # anchor at the midpoint of the actual border attachment points (where
            # PathVisio draws the 0.5 anchor), so cofactor/enzyme edges aim there.
            sax, say = ns.x + s_rel[0] * ns.w / 2, ns.y + s_rel[1] * ns.h / 2
            pax, pay = npd.x + p_rel[0] * npd.w / 2, npd.y + p_rel[1] * npd.h / 2
            ax, ay = round((sax + pax) / 2, 1), round((say + pay) / 2, 1)
            anchor_pos[anchor] = (ax, ay)
            interactions.append((sg, s_rel, pg, p_rel, "mim-conversion", anchor_list, info["ec"], shead))
            if seg_i:            # extras/cofactors/enzyme once per reaction
                continue

            # enzyme cluster frame + dup stagger (shared by both branches below)
            (ccx, ccy), (tx, ty), (ex, ey) = cluster_frame(main_p, ax, ay)
            key = (round(ax, 0), round(ay, 0)); dup = pair_use[key]; pair_use[key] += 1
            if dup:
                dxs, dys = nodes[pg].x - nodes[sg].x, nodes[pg].y - nodes[sg].y
                Ls = math.hypot(dxs, dys) or 1.0
                px, py = -dys / Ls, dxs / Ls
                sh = ((dup + 1) // 2) * (COF_DX + 40.0) * (1 if dup % 2 else -1)
                ccx += px * sh; ccy += py * sh; ex += px * sh; ey += py * sh
            step = max(COF_DY, (80.0 if abs(tx) >= abs(ty) else 24.0) + PAD)  # avoid box overlap

            # ================= RING reactions: ORIGINAL single-anchor path =========
            # (unchanged: rings keep the one-anchor process node on the circle rim)
            if main_p in ring_placed:
                aux = list(info["cofactors"])
                for p in info["prods"]:
                    if p in seg_endpoints:
                        continue
                    if gid(p) in nodes:
                        interactions.append((anchor, (0.0, 0.0), gid(p),
                                             attach_rel(nodes[gid(p)], ax, ay),
                                             "mim-conversion", None, info["ec"]))
                    else:
                        aux.append(p)
                for s in info["subs"]:
                    if s in seg_endpoints:
                        continue
                    if gid(s) in nodes:
                        interactions.append((gid(s), attach_rel(nodes[gid(s)], ax, ay),
                                             anchor, (0.0, 0.0), "mim-conversion", None, info["ec"]))
                    else:
                        aux.append(s)
                fan_half = max(0.0, (len(aux) - 1) / 2.0) * step + 105.0
                ebx, eby = ex + tx * fan_half, ey + ty * fan_half
                _scc = scc_of[main_p]
                _Cx, _Cy, _R = ring_center[_scc]
                _ux, _uy = ring_unit(_Cx, _Cy, ax, ay, main_p)
                ring_dir = (_ux, _uy, _Cx, _Cy, _R,
                            2 * math.pi / len(ring_order[_scc]))
                enzymes = enz_of.get(r, [])
                if enzymes:
                    place_enzyme_block(enzymes, ax, ay, ebx, eby, r, anchor, info["ec"], ring_dir=ring_dir)
                elif info["ec"]:
                    d2 = math.hypot(ebx - ax, eby - ay) or 1.0
                    n = place_aux(gid("ENZ", r), "EC " + info["ec"], "Protein", ebx, eby, 90.0, 26.0,
                                  (ebx - ax) / d2, (eby - ay) / d2)
                    interactions.append((n.gid, attach_rel(n, ax, ay), anchor, (0.0, 0.0),
                                         "mim-catalysis", None, info["ec"]))
                _dd = math.hypot(ccx - ax, ccy - ay) or 1.0
                ndx, ndy = (ccx - ax) / _dd, (ccy - ay) / _dd
                for i2, c in enumerate(aux):
                    off = (i2 - (len(aux) - 1) / 2.0) * step
                    n = place_aux(gid(c, r), label_of(c), "Metabolite",
                                  ccx + tx * off, ccy + ty * off, 80.0, 24.0, ndx, ndy, uid=c)
                    if c in info["consumed"]:
                        interactions.append((n.gid, attach_rel(n, ax, ay), anchor, (0.0, 0.0),
                                             "mim-conversion", None, info["ec"]))
                    else:
                        interactions.append((anchor, (0.0, 0.0), n.gid, attach_rel(n, ax, ay),
                                             "mim-conversion", None, info["ec"]))
                continue

            # ========== NON-RING reactions: PMN-STYLE ROLE-GROUPED TURNOVER ========
            # One reaction stays ONE process. ALL consumed cofactors cluster near the
            # SUBSTRATE end of the main line (anchor anc_in, ~t=0.34); ALL produced ones
            # cluster near the PRODUCT end (anc_out, ~t=0.66). Each connects with a CURVED
            # spur, so the set reads as one turnover ({NAD+,H2O} -> {2-oxo,NADH,H+}) like
            # PMN, not a starburst at 0.5. Each spur is single-headed at its receiving end
            # (consumed -> head on the anchor; produced -> head on the metabolite); the
            # reversible double arrow is on the backbone line only, not the cofactor spurs.
            # Grouping is by ROLE only (no atom pairing). Enzyme keeps the opposite side.
            enzymes = enz_of.get(r, [])
            if enzymes:
                place_enzyme_block(enzymes, ax, ay, ex, ey, r, anchor, info["ec"], ring_dir=None)
            elif info["ec"]:
                d2 = math.hypot(ex - ax, ey - ay) or 1.0
                n = place_aux(gid("ENZ", r), "EC " + info["ec"], "Protein", ex, ey, 90.0, 26.0,
                              (ex - ax) / d2, (ey - ay) / d2)
                interactions.append((n.gid, attach_rel(n, ax, ay), anchor, (0.0, 0.0),
                                     "mim-catalysis", None, info["ec"]))

            # side participants, split consumed vs produced (file order; primaries first)
            consumed_side, produced_side = [], []
            for s in info["subs"]:
                if s not in seg_endpoints:
                    consumed_side.append((s, gid(s) in nodes))     # shared node vs clone
            for p in info["prods"]:
                if p not in seg_endpoints:
                    produced_side.append((p, gid(p) in nodes))
            for c in info["cofactors"]:
                (consumed_side if c in info["consumed"] else produced_side).append((c, False))

            _od = math.hypot(ccx - ax, ccy - ay) or 1.0                 # cofactor-side unit
            ox, oy = (ccx - ax) / _od, (ccy - ay) / _od
            _ld = math.hypot(pax - sax, pay - say) or 1.0               # along-line unit
            alx, aly = (pax - sax) / _ld, (pay - say) / _ld
            RAD, ROLE_STEP = COF_DX, max(COF_DY, 30.0)

            def emit_role_group(members, t, tag, produced):
                """Cluster `members` at the anchor at fraction t and connect each with a
                CURVED spur (in for consumed, out for produced). A shared PRIMARY (a real
                backbone metabolite -- an endpoint_met with its own node) ALWAYS keeps its
                real edge to that one node: cloning it would duplicate a backbone species
                and orphan the trunk (e.g. ALACAT2 L-glutamate is a RIGHT-PRIMARY here and
                the substrate of the next reaction). Only non-primary cofactors (shared is
                False) are cloned per SBGN clone convention. A long/crossing primary edge
                is a placement/routing problem, NOT something cloning may paper over."""
                if not members:
                    return
                px_, py_ = round(sax + t * (pax - sax), 1), round(say + t * (pay - say), 1)
                a = gid(r, "anc", str(seg_i), tag)
                anchor_pos[a] = (px_, py_)
                anchor_list.append((t, a))
                m = len(members)
                for i, (met, shared) in enumerate(members):
                    off = (i - (m - 1) / 2.0) * ROLE_STEP           # stack along the line
                    nd = nodes.get(gid(met))
                    if shared and nd is not None:                   # real backbone node -> connect
                        node_gid, rel = gid(met), attach_rel(nd, px_, py_)
                    else:                                           # cofactor / feeder -> clone
                        cx, cy = px_ + ox * RAD + alx * off, py_ + oy * RAD + aly * off
                        n = place_aux(gid(met, r, "d"), label_of(met), "Metabolite",
                                      cx, cy, 80.0, 24.0, ox, oy, uid=met)
                        node_gid, rel = n.gid, attach_rel(n, px_, py_)
                    if produced:                                    # anchor -> product cofactor
                        interactions.append((a, (0.0, 0.0), node_gid, rel,
                                             "mim-conversion", None, info["ec"], None, True))
                    else:                                           # consumed cofactor -> anchor
                        interactions.append((node_gid, rel, a, (0.0, 0.0),
                                             "mim-conversion", None, info["ec"], None, True))

            emit_role_group(consumed_side, 0.34, "in", False)
            emit_role_group(produced_side, 0.66, "out", True)

    # Fallback Xref for gene/protein nodes whose donor join misses (empty inherited
    # Xref): re-derive it directly from genes.dat/proteins.dat via the production
    # policy, so complex-subunit / isozyme genes the GPML2021 donor never nodes are
    # still linkable. Metabolites (InChIKey policy) and non-empty inherited Xrefs are
    # left to emit_gpml, which only consults this map when the inherited Xref is empty.
    ann_fallback = {}
    for n in nodes.values():
        if not n.uid or n.type not in ("GeneProduct", "Protein"):
            continue
        rec = GENE.get(n.uid) if n.type == "GeneProduct" else PROT.get(n.uid)
        ann_fallback[n.uid] = _fallback_xref(n.type, n.uid, rec)

    rings = {"order": ring_order, "center": ring_center, "dropped": sorted(dropped),
             "groups": groups, "node_group": node_group, "group_box": group_box,
             "prod_ann": prod_ann, "pathway_ann": pathway_ann, "biopax": biopax_xml,
             "organism": prod_organism, "ann_fallback": ann_fallback}
    return pwy, nodes, interactions, anchor_pos, rings


# -----------------------------------------------------------------------------
# GPML 2013a emitter
# -----------------------------------------------------------------------------

def _ann_lines(payload, ind):
    """Child lines (Comment*, BiopaxRef*, Attribute* — schema order) for a node or
    the pathway root, from a transplanted production payload. `ind` = indent."""
    out = []
    if not payload:
        return out
    for src, text in payload["comments"]:
        s = f' Source={quoteattr(src)}' if src else ""
        out.append(f'{ind}<Comment{s}>{escape(text)}</Comment>')
    for ref in payload["biopaxrefs"]:
        out.append(f'{ind}<BiopaxRef>{escape(ref)}</BiopaxRef>')
    for k, v in payload["attrs"]:
        out.append(f'{ind}<Attribute Key={quoteattr(k)} Value={quoteattr(v or "")} />')
    return out


def anchor_xy(gref, nodes, anchor_pos, group_box=None):
    if gref in anchor_pos:
        return anchor_pos[gref]
    if group_box and gref in group_box:
        cx, cy, _w, _h = group_box[gref]
        return cx, cy
    n = nodes[gref]
    return n.x, n.y


def emit_gpml(pathway_id, pwy, nodes, interactions, anchor_pos, rings=None,
              organism=None) -> str:
    rings = rings or {}
    node_group = rings.get("node_group", {})   # member gid -> GroupId (GroupRef)
    groups = rings.get("groups", [])           # [(group GraphId, GroupId)]
    group_box = rings.get("group_box", {})     # group GraphId -> (cx, cy, w, h)
    prod_ann = rings.get("prod_ann", {}) or {}      # UniqueID -> transplanted annotations
    ann_fallback = rings.get("ann_fallback", {}) or {}   # UniqueID -> (db,id) when donor misses
    pathway_ann = rings.get("pathway_ann") or None  # pathway-level description/citations
    biopax_xml = rings.get("biopax", "") or ""       # raw <Biopax> citation block
    # organism: an explicit override (e.g. batch_layout --organism, to individualise a
    # multi-species source's "Viridiplantae" to the PGDB's species for WikiPathways
    # submission) wins; otherwise inherit from the production donor; else fall back.
    organism = organism or rings.get("organism") or "Oryza sativa Japonica Group"
    name = clean_label(pwy.get("COMMON-NAME", [pathway_id])[0])
    if not nodes:      # e.g. superpathways whose REACTION-LIST is only sub-pathways
        return (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<Pathway xmlns="http://pathvisio.org/GPML/2013a" Name={quoteattr(name)} '
            f'Data-Source="PlantCyc PoC" Organism={quoteattr(organism)}>\n'
            '  <Comment Source="PoC">No reactions resolved for this pathway '
            '(likely a super-pathway referencing sub-pathways).</Comment>\n'
            '  <Graphics BoardWidth="400.0" BoardHeight="300.0" />\n'
            '  <InfoBox CenterX="0.0" CenterY="0.0" />\n</Pathway>\n'
        )
    # normalise: radial cofactors/feeders can land at negative coords (off-canvas);
    # shift everything so the top-left extent sits at a positive margin.
    MARGIN = 40.0
    minx = min(n.x - n.w / 2 for n in nodes.values())
    miny = min(n.y - n.h / 2 for n in nodes.values())
    ox = round(MARGIN - minx, 1) if minx < MARGIN else 0.0
    oy = round(MARGIN - miny, 1) if miny < MARGIN else 0.0
    if ox or oy:
        for n in nodes.values():
            n.x = round(n.x + ox, 1); n.y = round(n.y + oy, 1)
        for k in list(anchor_pos):
            anchor_pos[k] = (round(anchor_pos[k][0] + ox, 1), round(anchor_pos[k][1] + oy, 1))
        for k in list(group_box):
            cx, cy, w, h = group_box[k]
            group_box[k] = (round(cx + ox, 1), round(cy + oy, 1), w, h)
    maxx = max(n.x + n.w / 2 for n in nodes.values())   # half-extent, matches minx/miny
    maxy = max(n.y + n.h / 2 for n in nodes.values())
    bw, bh = round(maxx + 40, 1), round(maxy + 40, 1)

    out = ['<?xml version="1.0" encoding="UTF-8"?>']
    out.append(
        f'<Pathway xmlns="http://pathvisio.org/GPML/2013a" '
        f'Name={quoteattr(name + " (layered PoC)")} Data-Source="PlantCyc PoC" '
        f'Organism={quoteattr(organism)}>'
    )
    out.append('  <Comment Source="PoC">Layout derived from REACTION-LAYOUT primaries '
               '(+direction) and reactions.dat LEFT/RIGHT; cycles drawn as rings via '
               'SCC detection. Node annotations (Xref/Attributes/Comments/citations) '
               'inherited from the production converter GPML.</Comment>')
    out += _ann_lines(pathway_ann, "  ")            # pathway description + citations
    out.append(f'  <Graphics BoardWidth="{bw}" BoardHeight="{bh}" />')

    for n in sorted(nodes.values(), key=lambda n: n.gid):   # deterministic emission order
        color = ' Color="0000ff"' if n.type == "Metabolite" else ""
        fill = {"Protein": ' FillColor="ffffcc"', "GeneProduct": ' FillColor="ddf0d8"'}.get(n.type, "")
        grp = f' GroupRef="{node_group[n.gid]}"' if n.gid in node_group else ""
        payload = prod_ann.get(n.uid) if n.uid else None
        db, idv = payload["xref"] if payload else ("", "")
        if not db and not idv and n.uid:            # donor miss / empty inherited Xref
            fb = ann_fallback.get(n.uid)            # -> re-derived from genes/proteins.dat
            if fb:
                db, idv = fb
        dn = [f'  <DataNode TextLabel={quoteattr(n.label)} GraphId="{n.gid}" Type="{n.type}"{grp}>']
        dn += _ann_lines(payload, "    ")           # inherited Comments/BiopaxRefs/Attributes
        dn.append(f'    <Graphics CenterX="{n.x}" CenterY="{n.y}" Width="{n.w}" Height="{n.h}" '
                  f'ZOrder="32768" FontSize="11" Valign="Middle"{fill}{color} />')
        dn.append(f'    <Xref Database={quoteattr(db)} ID={quoteattr(idv)} />')
        dn.append('  </DataNode>')
        out.append("\n".join(dn))

    for i, tup in enumerate(interactions):
        sg, srel, eg, erel, head, anchor, ec = tup[:7]
        shead = tup[7] if len(tup) > 7 else None   # optional start-side arrowhead (reversible)
        curved = tup[8] if len(tup) > 8 else False  # curved connector (PMN cofactor arc)
        sx, sy = anchor_xy(sg, nodes, anchor_pos, group_box)
        ex, ey = anchor_xy(eg, nodes, anchor_pos, group_box)
        head_attr = f' ArrowHead="{head}"' if head else ""
        shead_attr = f' ArrowHead="{shead}"' if shead else ""
        conn = ' ConnectorType="Curved"' if curved else ""
        lines = [f'  <Interaction GraphId="{gid("i", str(i))}">',
                 f'    <Graphics ZOrder="12288" LineThickness="1.0"{conn}>',
                 f'      <Point X="{sx}" Y="{sy}" GraphRef="{sg}" '
                 f'RelX="{srel[0]}" RelY="{srel[1]}"{shead_attr} />',
                 f'      <Point X="{ex}" Y="{ey}" GraphRef="{eg}" '
                 f'RelX="{erel[0]}" RelY="{erel[1]}"{head_attr} />']
        if anchor:
            # anchor may be a single gid (str, back-compat) or a list of (Position, gid)
            anchs = anchor if isinstance(anchor, list) else [(0.5, anchor)]
            for pos, agid in anchs:
                lines.append(f'      <Anchor Position="{pos}" Shape="Circle" GraphId="{agid}" />')
        lines.append('    </Graphics>')
        db = "Enzyme Nomenclature" if ec else ""
        idv = ("EC-" + ec) if ec else ""
        lines.append(f'    <Xref Database={quoteattr(db)} ID={quoteattr(idv)} />')
        lines.append('  </Interaction>')
        out.append("\n".join(lines))

    for grp_gid, grp_id in groups:              # dashed enzyme-set boxes
        out.append(f'  <Group GroupId="{grp_id}" GraphId="{grp_gid}" Style="Group" />')

    out.append('  <InfoBox CenterX="0.0" CenterY="0.0" />')
    if biopax_xml:                                  # citation block (verbatim; BiopaxRefs resolve here)
        out.append("  " + biopax_xml.strip())
    out.append('</Pathway>')
    return "\n".join(out) + "\n"


def main():
    # optional --organism VALUE (individualise the <Pathway Organism=...> tag); the
    # rest are positional: PATHWAY-ID [DATA_DIR] [OUT.gpml]
    argv, organism = [], None
    it = iter(sys.argv[1:])
    for tok in it:
        if tok == "--organism":
            organism = next(it, None)
        elif tok.startswith("--organism="):
            organism = tok.split("=", 1)[1]
        else:
            argv.append(tok)
    pathway_id = argv[0] if len(argv) > 0 else "ALACAT2-PWY"
    default_data = (Path(__file__).resolve().parents[2]
                    / "Cyc_to_wiki/data/oryzacyc/9.0.0/data")
    data_dir = Path(argv[1]) if len(argv) > 1 else default_data
    out_path = Path(argv[2]) if len(argv) > 2 else Path(f"{pathway_id}.layered.gpml")

    pwy, nodes, interactions, anchor_pos, rings = build(pathway_id, data_dir)
    gpml = emit_gpml(pathway_id, pwy, nodes, interactions, anchor_pos, rings,
                     organism=organism)
    out_path.write_text(gpml, encoding="utf-8")

    # ---- run summary ----------------------------------------------------------
    print(f"pathway     : {pathway_id}  ({clean_label(pwy.get('COMMON-NAME',[''])[0])})")
    print(f"reactions   : {', '.join(pwy.get('REACTION-LIST', []))}")
    if rings["order"]:
        for i, order in rings["order"].items():
            _, _, R = rings["center"][i]
            print(f"cycle       : {len(order)}-membered ring (R={R:.0f}): "
                  + " -> ".join(order) + " -> (closes)")
    else:
        print("cycle       : none (linear/branching layered layout)")
    n_enz = sum(1 for n in nodes.values() if n.type == "Protein")
    n_gene = sum(1 for n in nodes.values() if n.type == "GeneProduct")
    n_met = sum(1 for n in nodes.values() if n.type == "Metabolite")
    print(f"nodes       : {n_met} metabolite (incl. cofactor clones), {n_gene} genes, "
          f"{n_enz} proteins/enzymes; {len(interactions)} interactions")
    if rings.get("dropped"):
        print(f"note        : {len(rings['dropped'])} reaction(s) not drawn "
              f"(main substrate == product): {', '.join(rings['dropped'][:6])}"
              + (" …" if len(rings['dropped']) > 6 else ""))
    print(f"written     : {out_path}")


if __name__ == "__main__":
    main()
