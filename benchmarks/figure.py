"""The figure of the front page, from the rows that formal.py wrote: seconds against points.

usage: figure.py FOLDER OUT [TAG]    writes OUT-light.svg and OUT-dark.svg; needs nothing but Python

FOLDER and TAG are those of tables.py. Every point is the median of the repetitions of one matrix."""

import collections
import json
import math
import os
import sys
from statistics import median

FOLDER, OUT = sys.argv[1:3]
TAG = sys.argv[3] if len(sys.argv) > 3 else ""
PROGRAMS = (("prog47", "ASAph"), ("pcph", "PCPH"), ("forest1", "ripser-forest"))
PANELS = (("Up to dimension 2, seconds", ("size2", "big2")), ("Up to dimension 1, seconds", ("size1",)))
MODES = {
    "light": ("#ffffff", "#191919", "#666666", "#e6e6e6", ("#257de0", "#f47230", "#00b894")),
    "dark": ("#0d1117", "#efefef", "#9c9c9c", "#2c3138", ("#338ced", "#e76624", "#00a888")),
}
WIDTH, HEIGHT, TOP, BOTTOM = 880, 400, 78, 52
LEFT, PLOT, GAP = 58, 306, 122
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def rows(name):
    path = os.path.join(FOLDER, name + ".jsonl")
    return [json.loads(line) for line in open(path)] if os.path.exists(path) else []


def curves(names):
    """{program: [(points, seconds)]}; the rows with TAG take the place of the others."""
    out = {}
    for name in names:
        cell = {}
        for tag in dict.fromkeys(("", TAG)):
            found = collections.defaultdict(list)
            for q in rows(name + tag):
                if "sec" in q:
                    found[q["arm"], q["n"]].append(q["sec"])
            cell.update({k: median(v) for k, v in found.items()})
        for (arm, n), t in cell.items():
            out.setdefault(arm, []).append((n, t))
    return {arm: sorted(v) for arm, v in out.items()}


def say(x):
    return f"{x:.0f}" if x >= 99.5 else f"{x:.1f}" if x >= 9.95 else f"{x:.2g}"


def draw(mode):
    surface, ink, second, grid, colors = MODES[mode]
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {HEIGHT}" '
        f'width="{WIDTH}" height="{HEIGHT}" font-family="{FONT}" role="img" '
        'aria-label="Seconds for one matrix against the number of points">',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{surface}"/>',
    ]

    def text(x, y, words, size=12, color=second, anchor="start", weight=400):
        out.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{words}</text>'
        )

    data = [curves(names) for _, names in PANELS]
    low, high = 0.01, 1000
    xs = (1000, 15000)
    down = HEIGHT - BOTTOM
    x_at = LEFT
    for (_, name), color in zip(PROGRAMS, colors):
        out.append(
            f'<line x1="{x_at}" x2="{x_at + 18}" y1="20" y2="20" stroke="{color}" '
            'stroke-width="2" stroke-linecap="round"/>'
        )
        out.append(f'<circle cx="{x_at + 9}" cy="20" r="4" fill="{color}"/>')
        text(x_at + 26, 24, name, 13, ink)
        x_at += 26 + 7.4 * len(name) + 24
    for i, (title, _) in enumerate(PANELS):
        left = LEFT + i * (PLOT + GAP)

        def x(n):
            return left + PLOT * math.log(n / xs[0]) / math.log(xs[1] / xs[0])

        def y(t):
            return down - (down - TOP) * math.log(t / low) / math.log(high / low)

        text(left, TOP - 22, title, 14, ink, weight=600)
        for k in range(-2, 4):
            out.append(
                f'<line x1="{left}" x2="{left + PLOT}" y1="{y(10.0**k):.1f}" '
                f'y2="{y(10.0**k):.1f}" stroke="{grid}" stroke-width="1"/>'
            )
            text(left - 8, y(10.0**k) + 4, f"{10.0**k:,g}", anchor="end")
        for n in (1200, 2400, 4000, 6000, 12000):
            text(x(n), down + 18, f"{n:,}", anchor="middle")
        text(left + PLOT / 2, down + 40, "points", anchor="middle")
        ends = []
        for (arm, name), color in zip(PROGRAMS, colors):
            line = data[i][arm]
            path = " ".join(f"{x(n):.1f},{y(t):.1f}" for n, t in line)
            out.append(
                f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="2" '
                'stroke-linejoin="round" stroke-linecap="round"/>'
            )
            ends.append((y(line[-1][1]), line[-1][1], name))
        for (arm, _), color in zip(PROGRAMS, colors):
            for n, t in data[i][arm]:
                out.append(
                    f'<circle cx="{x(n):.1f}" cy="{y(t):.1f}" r="4" fill="{color}" '
                    f'stroke="{surface}" stroke-width="2" paint-order="stroke"/>'
                )
        ends.sort()
        apart = all(b[0] - a[0] >= 15 for a, b in zip(ends, ends[1:]))
        if apart:
            for at, t, name in ends:
                text(x(12000) + 12, at + 4, f"{name}, {say(t)} s", 12, ink)
        else:
            text(x(12000) + 12, ends[0][0] - 2, "all three", 12, ink)
            text(x(12000) + 12, ends[0][0] + 13, f"{say(min(e[1] for e in ends))} to", 12, ink)
            text(x(12000) + 12, ends[0][0] + 28, f"{say(max(e[1] for e in ends))} s", 12, ink)
    out.append("</svg>")
    return "\n".join(out) + "\n"


for mode in MODES:
    with open(f"{OUT}-{mode}.svg", "w", encoding="utf-8") as f:
        f.write(draw(mode))
