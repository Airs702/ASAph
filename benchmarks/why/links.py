"""The first figure of docs/WHY_FAST.md: what the common neighbours of a new edge look like, and how often.

usage: links.py OUT    writes OUT-light.svg and OUT-dark.svg; needs nothing but Python

The shares are the medians over the 60 matrices for dimension 2. The 57 of them that are in
benchmarks/why/counts.csv give the same numbers."""

import sys

OUT = sys.argv[1]
MODES = {
    "light": ("#ffffff", "#191919", "#666666", "#cfcfcf", "#257de0", ("#f47230", "#00b894")),
    "dark": ("#0d1117", "#efefef", "#9c9c9c", "#3a4048", "#338ced", ("#e76624", "#00a888")),
}
WIDTH, HEIGHT, PANEL = 880, 322, 280
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"
U, V = (62, 118), (218, 118)
ABOVE = ((108, 62), (144, 48), (178, 68))
BELOW = ((118, 172), (164, 170))
PANELS = (
    (
        "No common neighbour",
        "0.34 % of the edges",
        ("Joins two components", "or opens a loop"),
        (),
        (),
    ),
    (
        "Common neighbours in one piece",
        "99.53 %",
        ("Nothing opens, no loop ends. A cavity ends", "only if u, v and a ring of these enclose it"),
        (ABOVE + BELOW,),
        ((0, 1), (1, 2), (0, 2), (2, 4), (3, 4)),
    ),
    (
        "In two or more pieces",
        "0.12 %",
        ("Every further piece ends a loop", "or opens a cavity"),
        (ABOVE, BELOW),
        ((0, 1), (1, 2), (0, 2), (3, 4)),
    ),
)
OUTER = ((U, (26, 74)), (U, (30, 164)), (V, (252, 70)), (V, (256, 158)))


def draw(mode):
    surface, ink, second, thin, edge, pieces = MODES[mode]
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {HEIGHT}" '
        f'width="{WIDTH}" height="{HEIGHT}" font-family="{FONT}" role="img" '
        'aria-label="A new edge and the points joined to both of its ends: none, one piece, several pieces">',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{surface}"/>',
    ]
    for i, (title, share, words, groups, inner) in enumerate(PANELS):
        left = 20 + i * PANEL

        def line(a, b, color, width):
            out.append(
                f'<line x1="{left + a[0]}" y1="{a[1]}" x2="{left + b[0]}" y2="{b[1]}" '
                f'stroke="{color}" stroke-width="{width}" stroke-linecap="round"/>'
            )

        def dot(p, color, r=5):
            out.append(
                f'<circle cx="{left + p[0]}" cy="{p[1]}" r="{r}" fill="{color}" '
                f'stroke="{surface}" stroke-width="2"/>'
            )

        def text(x, y, what, size, color, weight=400):
            out.append(
                f'<text x="{left + x}" y="{y}" font-size="{size}" fill="{color}" '
                f'font-weight="{weight}">{what}</text>'
            )

        text(12, 22, title, 14, ink, 600)
        points = [p for g in groups for p in g]
        if not groups:
            for a, b in OUTER:
                line(a, b, thin, 1.5)
        for p in points:
            line(U, p, thin, 1.5)
            line(V, p, thin, 1.5)
        color = {}
        for g, c in zip(groups, pieces):
            color.update({p: c for p in g})
        for a, b in inner:
            line(points[a], points[b], color[points[a]], 2.5)
        line(U, V, edge, 4)
        if not groups:
            for _, b in OUTER:
                dot(b, second, 4)
        for p in points:
            dot(p, color[p])
        dot(U, ink, 6)
        dot(V, ink, 6)
        text(U[0] - 22, U[1] + 5, "u", 14, ink)
        text(V[0] + 13, V[1] + 5, "v", 14, ink)
        text(12, 232, share, 20, ink, 600)
        for k, w in enumerate(words):
            text(12, 256 + 18 * k, w, 13, second)
    out.append("</svg>")
    return "\n".join(out) + "\n"


for mode in MODES:
    with open(f"{OUT}-{mode}.svg", "w", encoding="utf-8") as f:
        f.write(draw(mode))
