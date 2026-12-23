"""The second figure of docs/WHY_FAST.md: all edges, and those with an empty or a broken link, against the points.

usage: growth.py COUNTS.csv OUT    writes OUT-light.svg and OUT-dark.svg; needs nothing but Python"""

import csv
import math
import sys

COUNTS, OUT = sys.argv[1:3]
MODES = {
    "light": ("#ffffff", "#191919", "#666666", "#e6e6e6", "#a3a3a3", "#257de0"),
    "dark": ("#0d1117", "#efefef", "#9c9c9c", "#2c3138", "#7d8590", "#338ced"),
}
WIDTH, HEIGHT, TOP, BOTTOM = 880, 352, 84, 48
LEFT, PLOT, GAP = 58, 210, 72
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"
PANELS = (
    ("Points on a flat torus", lambda q: q["set"] == "flat torus"),
    ("Samples of one recording", lambda q: q["matrix"].startswith("grid_cells/g")),
    ("Random distances", lambda q: q["set"] == "random distances"),
)
XS, YS = (40, 7000), (100, 30_000_000)


def draw(mode):
    surface, ink, second, grid, grey, blue = MODES[mode]
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {HEIGHT}" '
        f'width="{WIDTH}" height="{HEIGHT}" font-family="{FONT}" role="img" '
        'aria-label="All edges, and the edges with an empty or a broken link, against the points">',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{surface}"/>',
    ]

    def text(x, y, words, size=12, color=second, anchor="start", weight=400):
        out.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{words}</text>'
        )

    def line(x1, y1, x2, y2, color, width):
        out.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{color}" stroke-width="{width}" stroke-linecap="round"/>'
        )

    at = LEFT
    for name, color in (("All edges", grey), ("Edges with an empty link or one in several pieces", blue)):
        line(at, 20, at + 18, 20, color, 2)
        out.append(f'<circle cx="{at + 9}" cy="20" r="4" fill="{color}"/>')
        text(at + 26, 24, name, 13, ink)
        at += 26 + 7.2 * len(name) + 24
    table = list(csv.DictReader(open(COUNTS)))
    down = HEIGHT - BOTTOM
    for i, (title, mine) in enumerate(PANELS):
        left = LEFT + i * (PLOT + GAP)
        px = lambda v: left + PLOT * math.log(v / XS[0]) / math.log(XS[1] / XS[0])
        py = lambda v: down - (down - TOP) * math.log(v / YS[0]) / math.log(YS[1] / YS[0])
        text(left, 60, title, 14, ink, weight=600)
        for v, name in ((100, "100"), (1000, "1,000"), (10_000, "10,000"), (100_000, "100,000")):
            line(left, py(v), left + PLOT, py(v), grid, 1)
            text(left - 8, py(v) + 4, name, 11, anchor="end")
        for v, name in ((1_000_000, "1 M"), (10_000_000, "10 M")):
            line(left, py(v), left + PLOT, py(v), grid, 1)
            text(left - 8, py(v) + 4, name, 11, anchor="end")
        for v, name in ((100, "100"), (1000, "1,000"), (5000, "5,000")):
            text(px(v), down + 18, name, 11, anchor="middle")
        if i == 1:
            text(left + PLOT / 2, down + 38, "Points", 12, anchor="middle")
        rows = sorted(filter(mine, table), key=lambda q: int(q["points"]))
        n = [int(q["points"]) for q in rows]
        for of, color in ((lambda q: int(q["edges"]), grey), (lambda q: int(q["link_empty"]) + int(q["link_in_pieces"]), blue)):
            spots = [(px(a), py(of(q))) for a, q in zip(n, rows)]
            path = " ".join(f"{x:.1f},{y:.1f}" for x, y in spots)
            out.append(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="2" stroke-linejoin="round"/>')
            for x, y in spots:
                out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}" stroke="{surface}" stroke-width="2"/>')
            x, y = spots[-1]
            if x + 80 < left + PLOT:
                text(x + 10, y + 4, f"{of(rows[-1]):,}", 12, ink)
            else:
                text(x, y - 11, f"{of(rows[-1]):,}", 12, ink, "middle")
    out.append("</svg>")
    return "\n".join(out) + "\n"


for mode in MODES:
    with open(f"{OUT}-{mode}.svg", "w") as f:
        f.write(draw(mode))
