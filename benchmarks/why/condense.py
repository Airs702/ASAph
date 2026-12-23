"""The rows of the study as two tables: counts.csv (what every edge brings) and times.csv (seconds of every variant).

usage: condense.py FOLDER OUT [NAMES.json]    FOLDER holds atlas.txt and the *.jsonl that turns.py wrote"""

import collections
import csv
import glob
import json
import os
import sys
from statistics import median

FOLDER, OUT = sys.argv[1:3]
HIDDEN = json.load(open(sys.argv[3])) if len(sys.argv) > 3 else {}
SETS = {
    "H2": "main",
    "asa": "two ways",
    "htda": "two ways",
    "pub": "public",
    "size": "more points",
    "flat2": "flat torus",
    "local2": "flat torus, short edges",
    "sphere2": "sphere",
    "ball3": "ball",
    "noise": "random distances",
}
ARMS = {
    "full": "asaph",
    "skip": "no_passing_over",
    "skipcone": "no_passing_over_no_one_point",
    "cone": "no_one_point",
    "tree": "no_tree",
    "conetree": "no_tree_no_one_point",
    "all": "all_listed",
    "share": "values_not_shared",
    "wide": "64_bits",
    "fetch": "no_reading_ahead",
    "columns2": "dimension_2_by_columns",
    "columns": "all_by_columns",
    "pcph": "pcph",
    "p_ends": "pcph_ends_stored",
    "p_alive": "pcph_marks_when_needed",
    "p_loops": "pcph_plain_loops",
    "p_three": "pcph_all_three",
    "p_nostars": "pcph_no_passing_over",
    "forest": "ripser_forest",
}


def name(f):
    f = HIDDEN.get(f, f)
    a, _, b = f.partition("/")
    a = {"m": "grid_cells", "pub": "public", "pupmats": "grid_cells_euclidean"}.get(a, a)
    return f"{a}/{b}" if b else a


def rows():
    for path in sorted(glob.glob(os.path.join(FOLDER, "*.jsonl"))):
        if not os.path.basename(path).startswith("h_"):  # dimension 1 has a table of its own
            for line in open(path):
                if line.endswith("}\n"):
                    yield json.loads(line)


with open(os.path.join(OUT, "counts.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        ["set", "matrix", "points", "edges", "link_empty", "link_in_pieces", "link_in_one_piece"]
        + ["one_point_joined_to_all", "triangles", "tetrahedra"]
    )
    for line in open(os.path.join(FOLDER, "atlas.txt")):
        s, k, rest = line.split(" ", 2)
        q = json.loads(rest)
        w.writerow([SETS[s], name(k)] + [q[c] for c in "n edges empty parts whole cone tri tet".split()])

cells, points, stopped = collections.defaultdict(list), {}, set()
for q in rows():
    key = (q["set"], q["file"])
    points[key] = q["n"]
    if q["arm"] in ARMS:
        if "why" in q:
            stopped.add((key, q["arm"]))
        else:
            assert q.get("same", True), (q["arm"], q["file"])
            cells[key, q["arm"]].append(q["sec"])
with open(os.path.join(OUT, "times.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["set", "matrix", "points", *ARMS.values()])
    order = list(SETS)
    for key in sorted(points, key=lambda k: (order.index(k[0]), points[k] if k[0] != "H2" else 0, k[1])):
        say = lambda a: f"{median(cells[key, a]):.4g}" if (key, a) in cells else "stopped" if (key, a) in stopped else ""
        w.writerow([SETS[key[0]], name(key[1]), points[key], *(say(a) for a in ARMS)])
