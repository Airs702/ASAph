"""The tables of README.md, from the rows that formal.py wrote. usage: tables.py FOLDER [TAG]

FOLDER holds SET.jsonl for the sets of formal.py, older_H1.jsonl and older_H2.jsonl with the
engines that were timed before on the same matrices, and memory_python.jsonl with the memory of
ASAph called from Python (memory_python.py). With TAG the rows of SETTAG.jsonl take the
place of those in SET.jsonl, program by program. A cell is the median over the repetitions of one
matrix, a summary the median over the matrices; ratios are taken matrix by matrix."""

import collections
import json
import os
import sys
from statistics import median

FOLDER = sys.argv[1]
TAG = sys.argv[2] if len(sys.argv) > 2 else ""
OURS = "prog47"
OTHERS = ("pcph", "forest1", "forest16")
NAMES = {
    "prog47": "ASAph",
    "pcph": "PCPH",
    "forest1": "ripser-forest",
    "forest16": "ripser-forest, 16 threads",
    "new1": "ASAph",
    "new1c": "ASAph, with cocycles",
    "O4": "canns-lib of 12-22",
    "O4, 16 threads": "canns-lib of 12-22, 16 threads",
    "canns-lib 0.12.0": "canns-lib 0.12.0, 16 threads",
    "canns-lib 0.12.0, GPU": "canns-lib 0.12.0, GPU and 16 threads",
    "RedZeD": "RedZeD (a program, modulo 2)",
    "Ripser": "Ripser (a program)",
    "Ripser++, GPU": "Ripser++, GPU, modulo 2",
}


def rows(name):
    path = os.path.join(FOLDER, name + ".jsonl")
    return [json.loads(line) for line in open(path)] if os.path.exists(path) else []


def cells(*names, key="arm"):
    """{(program, matrix): (seconds, MB)}, {matrix: points}; later files replace earlier ones."""
    out, points = {}, {}
    for name in dict.fromkeys(names):
        found = collections.defaultdict(list)
        for q in rows(name):
            if "sec" in q:
                found[q[key], q["file"]].append((q["sec"], q["rss_gb"] * 1000))
                points[q["file"]] = q["n"]
        out.update({k: tuple(median(x) for x in zip(*v)) for k, v in found.items()})
    return out, points


def seconds(x):
    limits = ((0.00995, 4), (0.9995, 3), (9.995, 2), (99.95, 1))
    return f"{x:.{next((digits for limit, digits in limits if x < limit), 0)}f}"


def times(x):
    return f"{x:,.0f}" if x >= 99.5 else f"{x:.1f}"


def line(*parts):
    print("| " + " | ".join(parts) + " |")


def head(*names):
    line(*names)
    line(*["---"] * len(names))


def summary_head(first, memory=True):
    head(first, "Seconds", *["MB"] * memory, "Slower than ASAph by", "ASAph is faster on")


def own(c, points, *programs, memory=True):
    for a in programs:
        t, mb = (median(c[a, f][i] for f in points) for i in (0, 1))
        line(f"**{NAMES[a]}**", seconds(t), *[f"{mb:,.0f}"] * memory, "", "")


def others(c, points, ours, programs, memory=True):
    for a in programs:
        files = [f for f in points if (a, f) in c]
        t, mb = (median(c[a, f][i] for f in files) for i in (0, 1))
        ratio = sorted(c[a, f][0] / c[ours, f][0] for f in files)
        spread = f"{times(median(ratio))} ({times(ratio[0])} to {times(ratio[-1])})"
        won = f"{sum(r > 1 for r in ratio)} of {len(ratio)}"
        line(NAMES.get(a, a), seconds(t), *[f"{mb:,.0f}"] * memory, spread, won)


def summary(title, name, memory=True):
    """A whole set: the programs, then the engines called from Python, these without megabytes
    where the older ones ran several matrices in one process."""
    c, points = cells(name, name + TAG)
    size = f"{min(points.values())} to {max(points.values()):,} points"
    print(f"\n### {title}, {len(points)} matrices of {size}\n")
    summary_head("Program")
    own(c, points, OURS)
    others(c, points, OURS, OTHERS)
    best = sum(all(c[a, f][0] > c[OURS, f][0] for a in OTHERS) for f in points)
    two = seconds(median(c["prog2", f][0] for f in points))
    print(f"\nASAph is the fastest of these on {best} of {len(points)} matrices.", end=" ")
    print(f"Modulo 2 it takes {two} s.\n")

    old, _ = cells("older_" + name, key="engine")
    c.update(old)
    for q in rows("memory_python"):
        if q["set"] == name:
            c[q["arm"], q["file"]] = c[q["arm"], q["file"]][0], q["rss_gb"] * 1000
    programs = {a for a, _ in old}
    median_of = {a: median(c[a, f][0] for f in points if (a, f) in c) for a in programs}
    summary_head("The call alone", memory)
    own(c, points, "new1", "new1c", memory=memory)
    others(c, points, "new1", sorted(programs, key=median_of.get), memory)
    cost = [c["new1c", f][0] / c["new1", f][0] for f in points]
    more = seconds(median(c["new16", f][0] for f in points))
    print(f"\nWith cocycles a matrix takes {median(cost):.2f} times as long,", end=" ")
    print(f"at most {max(cost):.1f} times. With 16 threads: {more} s.")


def matrix_by_matrix(title, *names):
    """One or more small sets, a line for each matrix: seconds, and megabytes in brackets."""
    print(f"\n### {title}\n")
    shown = (OURS, *OTHERS)
    head("Matrix", "Points", *(NAMES[a] for a in shown))
    for name in names:
        c, points = cells(name, name + TAG)
        for f, n in points.items():
            text = {a: f"{seconds(c[a, f][0])} ({c[a, f][1]:,.0f})" for a in shown}
            best = min(shown, key=lambda a: c[a, f][0])
            text[best] = f"**{text[best]}**"
            line(f.split("/")[-1], f"{n:,}", *text.values())


summary("Dimension 2", "H2")
summary("Dimension 1", "H1", memory=False)
matrix_by_matrix("Dimension 2, more points", "size2", "big2")
matrix_by_matrix("Dimension 1, more points", "size1")
matrix_by_matrix("Dimension 2, two ways to prepare a recording", "pair2")
matrix_by_matrix("Dimension 1, two ways to prepare a recording", "pair1")
matrix_by_matrix("Dimension 2, public data", "pub2")
matrix_by_matrix("Dimension 1, public data", "pub1")
