#!/usr/bin/env python3
"""Minimal GPML2013a -> SVG previewer (for visual before/after comparison only).

Not a replacement for PathVisio's renderer; it just draws DataNodes as boxes and
Interactions as lines, resolving GraphRef + RelX/RelY to the real edge-attachment
point so the substrate/product/cofactor connections look as PathVisio would draw
them. Usage: python3 gpml2svg.py in.gpml out.svg
"""
import sys
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

NS = "{http://pathvisio.org/GPML/2013a}"
FILL = {"Metabolite": "#dCE8ff", "Protein": "#fff2cc", "GeneProduct": "#dff0d8"}


def f(v, d=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def render(inp, outp):
    root = ET.parse(inp).getroot()
    g = root.find(NS + "Graphics")
    bw, bh = f(g.get("BoardWidth"), 1200), f(g.get("BoardHeight"), 900)

    nodes = {}
    svg_nodes = []
    group_members = {}          # GroupId -> [ (cx,cy,w,h) ] of member nodes
    for dn in root.iter(NS + "DataNode"):
        ng = dn.find(NS + "Graphics")
        cx, cy = f(ng.get("CenterX")), f(ng.get("CenterY"))
        w, h = f(ng.get("Width"), 90), f(ng.get("Height"), 25)
        gid = dn.get("GraphId")
        typ = dn.get("Type", "Unknown")
        nodes[gid] = (cx, cy, w, h)
        gref = dn.get("GroupRef")
        if gref:
            group_members.setdefault(gref, []).append((cx, cy, w, h))
        fill = FILL.get(typ, "#eeeeee")
        label = escape(dn.get("TextLabel", ""))
        svg_nodes.append(
            f'<rect x="{cx-w/2:.1f}" y="{cy-h/2:.1f}" width="{w:.1f}" height="{h:.1f}" '
            f'rx="3" fill="{fill}" stroke="#333" stroke-width="1"/>'
            f'<text x="{cx:.1f}" y="{cy+3.5:.1f}" font-size="10" text-anchor="middle" '
            f'font-family="Helvetica,Arial" fill="#111">{label}</text>'
        )

    # groups: dashed box around members; resolvable as an edge endpoint by GraphId
    group_box = {}              # group GraphId -> (cx,cy,w,h)
    svg_groups = []
    for grp in root.iter(NS + "Group"):
        mem = group_members.get(grp.get("GroupId"), [])
        if not mem:
            continue
        minx = min(c - w / 2 for c, _, w, _ in mem); maxx = max(c + w / 2 for c, _, w, _ in mem)
        miny = min(c - h / 2 for _, c, _, h in mem); maxy = max(c + h / 2 for _, c, _, h in mem)
        gcx, gcy, gw, gh = (minx + maxx) / 2, (miny + maxy) / 2, maxx - minx, maxy - miny
        group_box[grp.get("GraphId")] = (gcx, gcy, gw, gh)
        svg_groups.append(
            f'<rect x="{minx-6:.1f}" y="{miny-6:.1f}" width="{gw+12:.1f}" height="{gh+12:.1f}" '
            f'rx="6" fill="#eef0f4" fill-opacity="0.6" stroke="#8a8f98" stroke-width="1" '
            f'stroke-dasharray="5,3"/>'
        )

    # collect anchors: GraphId -> midpoint of its interaction's two raw points
    anchors = {}
    for inter in root.iter(NS + "Interaction"):
        ig = inter.find(NS + "Graphics")
        pts = ig.findall(NS + "Point")
        a = ig.find(NS + "Anchor")
        if a is not None and len(pts) >= 2:
            mx = (f(pts[0].get("X")) + f(pts[-1].get("X"))) / 2
            my = (f(pts[0].get("Y")) + f(pts[-1].get("Y"))) / 2
            anchors[a.get("GraphId")] = (mx, my)

    def resolve(pt):
        ref = pt.get("GraphRef")
        if ref in nodes:
            cx, cy, w, h = nodes[ref]
            return cx + f(pt.get("RelX")) * w / 2, cy + f(pt.get("RelY")) * h / 2
        if ref in group_box:
            cx, cy, w, h = group_box[ref]
            return cx + f(pt.get("RelX")) * w / 2, cy + f(pt.get("RelY")) * h / 2
        if ref in anchors:
            return anchors[ref]
        return f(pt.get("X")), f(pt.get("Y"))

    svg_edges = []
    for inter in root.iter(NS + "Interaction"):
        ig = inter.find(NS + "Graphics")
        pts = ig.findall(NS + "Point")
        if len(pts) < 2:
            continue
        (x1, y1), (x2, y2) = resolve(pts[0]), resolve(pts[-1])
        head = pts[-1].get("ArrowHead", "")
        shead = pts[0].get("ArrowHead", "")     # reversible reactions carry a start arrowhead too
        marker = ""
        if "catalysis" in head:
            marker = ' marker-end="url(#cat)"'
        elif head:
            marker = ' marker-end="url(#arr)"'
        if shead and "catalysis" not in shead:  # draw the reverse arrowhead for <=> lines
            marker += ' marker-start="url(#arr_s)"'
        color = "#c0392b" if "catalysis" in head else "#2c3e50"
        if ig.get("ConnectorType") == "Curved":  # PMN cofactor arc: quadratic bezier bowing out
            dx, dy = x2 - x1, y2 - y1
            ln = (dx * dx + dy * dy) ** 0.5 or 1.0
            off = min(45.0, 0.32 * ln)
            cxp, cyp = (x1 + x2) / 2 - dy / ln * off, (y1 + y2) / 2 + dx / ln * off
            svg_edges.append(
                f'<path d="M{x1:.1f},{y1:.1f} Q{cxp:.1f},{cyp:.1f} {x2:.1f},{y2:.1f}" '
                f'fill="none" stroke="{color}" stroke-width="1.5"{marker}/>'
            )
        else:
            svg_edges.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="{color}" stroke-width="1.5"{marker}/>'
            )
        for a in [ig.find(NS + "Anchor")]:
            if a is not None and a.get("GraphId") in anchors:
                ax, ay = anchors[a.get("GraphId")]
                svg_edges.append(f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="2.5" fill="#2c3e50"/>')

    defs = (
        '<defs>'
        '<marker id="arr" markerWidth="10" markerHeight="10" refX="8" refY="3" orient="auto">'
        '<path d="M0,0 L8,3 L0,6 Z" fill="#2c3e50"/></marker>'
        '<marker id="arr_s" markerWidth="10" markerHeight="10" refX="8" refY="3" orient="auto-start-reverse">'
        '<path d="M0,0 L8,3 L0,6 Z" fill="#2c3e50"/></marker>'
        '<marker id="cat" markerWidth="12" markerHeight="12" refX="6" refY="6" orient="auto">'
        '<circle cx="6" cy="6" r="4" fill="none" stroke="#c0392b" stroke-width="1.5"/></marker>'
        '</defs>'
    )
    with open(outp, "w", encoding="utf-8") as fh:
        fh.write(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{bw:.0f}" height="{bh:.0f}" '
            f'viewBox="0 0 {bw:.0f} {bh:.0f}">{defs}'
            f'<rect width="{bw:.0f}" height="{bh:.0f}" fill="white"/>'
            + "".join(svg_groups) + "".join(svg_edges) + "".join(svg_nodes) + "</svg>\n"
        )
    print(f"wrote {outp}  ({len(nodes)} nodes)")


if __name__ == "__main__":
    render(sys.argv[1], sys.argv[2])
