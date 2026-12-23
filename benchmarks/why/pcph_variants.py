# usage: pcph_variants.py PCPH_FOLDER NEW_FOLDER   the counter-test: PCPH (MIT licence, local copies only) with the supposed reasons for the difference taken away one by one.
# If a reason is right, the copy is faster than the original. Its bars must stay the same.
#   ends    the two ends of every edge kept beside it, not computed from its number with a square root
#   alive   the rows of triangles with a set are read only if such a triangle lies at one of the two ends
#   loops   the test for a connected link in one plain loop, which the compiler can put into wide registers
#   three   all of them
#   time    the original with a clock around the stars that are not passed over at once and the edges walked triangle by triangle
import sys,os,shutil
src,new=sys.argv[1:3]; s=open(src+'/src/engine.hpp').read()
E=[("            Edge edge = Edge::fromIndex(edges[r].second, edges[r].first);\n            // a tree edge",
    "            Edge edge(why_ends[r].first, why_ends[r].second, edges[r].first);\n            edge.index = edges[r].second;\n            // a tree edge"),
   ("        reduced.resize(top + 1);\n        reduced[top].useFilter();\n        inverse.resize(top + 1);\n        if constexpr (Top == 0)",
    "        why_ends.reserve(edges.size());\n        for (const auto &e : edges)\n        {\n            Edge edge = Edge::fromIndex(e.second, e.first);\n            why_ends.emplace_back(static_cast<uint16_t>(edge.u), static_cast<uint16_t>(edge.v));\n        }\n        reduced.resize(top + 1);\n        reduced[top].useFilter();\n        inverse.resize(top + 1);\n        if constexpr (Top == 0)"),
   ("    void run(vector<Interval> &intervals)\n    {\n        for (size_t r = 0; r < edges.size(); r++)\n        {\n            first_key","    vector<pair<uint16_t, uint16_t>> why_ends;\n    void run(vector<Interval> &intervals)\n    {\n        for (size_t r = 0; r < edges.size(); r++)\n        {\n            first_key")]
A=[("        uint64_t alive_sides = 0;\n        for (int k = start; k < words; k++)\n        {\n            alive_sides |= link[k] & (getAlive(u, k) | getAlive(v, k));\n        }\n",
    "        uint64_t alive_sides = 0;\n        if (getTop() > 2 || why_held[u] || why_held[v])\n        {\n            for (int k = start; k < words; k++)\n            {\n                alive_sides |= link[k] & (getAlive(u, k) | getAlive(v, k));\n            }\n        }\n"),
   ("                    counts.erase(edge);\n                    mark(plane, flags, vertices[a], vertices[b], false);\n","                    counts.erase(edge);\n                    mark(plane, flags, vertices[a], vertices[b], false);\n                    if (d == top)\n                    {\n                        why_held[vertices[a]]--;\n                        why_held[vertices[b]]--;\n                    }\n"),
   ("                    mark(plane, flags, vertices[a], vertices[b], true);\n","                    mark(plane, flags, vertices[a], vertices[b], true);\n                    if (d == top)\n                    {\n                        why_held[vertices[a]]++;\n                        why_held[vertices[b]]++;\n                    }\n"),
   ("        projected.assign(plane, 0);\n        if (top >= 2)","        projected.assign(plane, 0);\n        why_held.assign(size, 0);\n        if (top >= 2)"),
   ("    vector<uint64_t> before, projected;\n","    vector<uint64_t> before, projected;\n    vector<int> why_held;\n")]
L=[("""            bool joined = round == 0;
            int next = -1;
            for (int k = start; k < words; k++)
            {
                joined = joined || (rowA[k] & star_reached[k]);
                star_reached[k] |= rowA[k] & link[k];
                uint64_t left = link[k] & ~star_reached[k];
                if (next < 0 && left)
                {
                    next = k * 64 + countr_zero(left);
                }
            }
            if (!joined || next < 0)
            {
                return joined;
            }
            anchor = next;
""","""            uint64_t *reached = star_reached.data();
            uint64_t meets = 0;
            uint64_t open = 0;
            for (int k = start; k < words; k++)
            {
                meets |= rowA[k] & reached[k];
                uint64_t now = reached[k] | (rowA[k] & link[k]);
                reached[k] = now;
                open |= link[k] & ~now;
            }
            bool joined = round == 0 || meets;
            if (!joined || !open)
            {
                return joined;
            }
            int k = start;
            while (!(link[k] & ~reached[k]))
            {
                k++;
            }
            anchor = k * 64 + countr_zero(link[k] & ~reached[k]);
""")]
C=[("            anchor = getContraction(u, v, start, size);\n","            uint64_t why_c = __rdtsc();\n            anchor = getContraction(u, v, start, size);\n            why_fold += __rdtsc() - why_c;\n            why_folds++;\n"),
   ("            writeStar(u, v, anchor);\n            written += installed > had;\n","            uint64_t why_c = __rdtsc();\n            writeStar(u, v, anchor);\n            why_write += __rdtsc() - why_c;\n            why_writes++;\n            written += installed > had;\n"),
   ("                if (!addStar(chain[0], chain[1], intervals))\n                {\n                    descend(getDepth<1>(), intervals);\n                }\n                if (stored)","                if (!addStar(chain[0], chain[1], intervals))\n                {\n                    uint64_t why_c = __rdtsc();\n                    descend(getDepth<1>(), intervals);\n                    why_walk += __rdtsc() - why_c;\n                    why_walks++;\n                }\n                if (stored)"),
   ("    void run(vector<Interval> &intervals)\n    {\n        for (size_t r = 0; r < edges.size(); r++)\n        {\n            first_key","    uint64_t why_fold = 0, why_folds = 0, why_write = 0, why_writes = 0, why_walk = 0, why_walks = 0;\n    void run(vector<Interval> &intervals)\n    {\n        uint64_t why_all = __rdtsc();\n        for (size_t r = 0; r < edges.size(); r++)\n        {\n            first_key"),
   ('        if (masked > 0)\n        {\n            cout << "Masked','        cout << "WHY took {\\"edges\\":" << edges.size() << ",\\"cycles\\":" << __rdtsc() - why_all << ",\\"fold\\":" << why_fold << ",\\"folds\\":" << why_folds << ",\\"write\\":" << why_write << ",\\"writes\\":" << why_writes << ",\\"walk\\":" << why_walk << ",\\"walks\\":" << why_walks << "}" << endl;\n        if (masked > 0)\n        {\n            cout << "Masked')]
for name,edits in dict(ends=E,alive=A,loops=L,three=E+A+L,time=C).items():
    t=s
    for a,b in edits: assert t.count(a)==1,(name,t.count(a),a); t=t.replace(a,b)
    if name=='time': t='#include <x86intrin.h>\n'+t
    d=f'{new}/{name}'; os.makedirs(d,exist_ok=True); open(d+'/engine.hpp','w').write(t)
    for f in os.listdir(src+'/src'):
        if f!='engine.hpp': shutil.copy(src+'/src/'+f,d)
print('patched',new)
