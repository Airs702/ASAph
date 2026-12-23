/* What every edge of a Vietoris-Rips filtration brings, counted without any persistence engine.
   usage: atlas FILE THRESHOLD [EVERY]
   FILE: lower triangle as little-endian float32. Edges up to THRESHOLD enter shortest first, one at a time (equal lengths in file order).
   The link of an edge (u,v): the points joined to both by earlier edges, with the earlier edges between them.
   One JSON line: totals, and the same numbers for each of 50 equal parts of the sequence of edges:
     empty   links without a point          parts  links in two or more pieces     whole  links in one piece
     cone    links with a point joined to all others (these are among `whole`)
     tri     triangles, the sum of the points of the links
     tet     tetrahedra, the sum of the edges in the links; counted at one edge in EVERY and scaled up
   gcc -O3 -march=native -o atlas atlas.c */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#define BINS 50
typedef uint64_t W;
typedef struct { uint32_t d; uint32_t uv; } E;
static int before(const void *a, const void *b) {
    const E *x = a, *y = b;
    return x->d != y->d ? (x->d < y->d ? -1 : 1) : (x->uv < y->uv ? -1 : x->uv > y->uv);
}
int main(int argc, char **argv) {
    if (argc < 3) return 2;
    float t = strtof(argv[2], 0);
    long every = argc > 3 ? atol(argv[3]) : 1;
    FILE *f = fopen(argv[1], "rb");
    struct stat st;
    if (!f || fstat(fileno(f), &st)) return 2;
    long m = st.st_size / 4, n = 1;
    while (n * (n - 1) / 2 < m) n++;
    float *d = malloc(m * 4);
    if (fread(d, 4, m, f) != (size_t)m || n > 65535) return 2;
    E *e = malloc(m * sizeof(E));
    long k = 0, i = 0;
    for (long u = 1; u < n; u++)
        for (long v = 0; v < u; v++, i++)
            if (d[i] <= t) { memcpy(&e[k].d, &d[i], 4); e[k++].uv = (uint32_t)u << 16 | (uint32_t)v; }
    free(d);
    qsort(e, k, sizeof(E), before);
    long w = (n + 63) / 64;
    W *near = calloc(n * w, 8), *l = malloc(w * 8), *have = malloc(w * 8), *left = malloc(w * 8);
    double c[BINS][6]; /* empty parts whole cone tri tet */
    long seen[BINS], took[BINS];
    memset(c, 0, sizeof c); memset(seen, 0, sizeof seen); memset(took, 0, sizeof took);
    for (i = 0; i < k; i++) {
        long u = e[i].uv >> 16, v = e[i].uv & 0xffff, b = i * BINS / k, size = 0;
        const W *p = near + u * w, *q = near + v * w;
        seen[b]++;
        for (long j = 0; j < w; j++) { l[j] = p[j] & q[j]; size += __builtin_popcountll(l[j]); }
        near[u * w + (v >> 6)] |= (W)1 << (v & 63);
        near[v * w + (u >> 6)] |= (W)1 << (u & 63);
        if (!size) { c[b][0]++; continue; }
        c[b][4] += size;
        /* one piece? spread from the first point */
        memset(have, 0, w * 8); memcpy(left, l, w * 8);
        long j0 = 0; while (!l[j0]) j0++;
        long s = j0 * 64 + __builtin_ctzll(l[j0]);
        W *todo = calloc(w, 8); todo[j0] = (W)1 << (s & 63); left[j0] &= ~todo[j0];
        for (;;) {
            long j = 0; while (j < w && !todo[j]) j++;
            if (j == w) break;
            long x = j * 64 + __builtin_ctzll(todo[j]);
            todo[j] &= todo[j] - 1; have[j] |= (W)1 << (x & 63);
            const W *r = near + x * w;
            W more = 0;
            for (long h = 0; h < w; h++) { W new = r[h] & left[h]; todo[h] |= new; left[h] &= ~new; more |= left[h]; }
            if (!more) break;
        }
        free(todo);
        W out = 0; for (long j = 0; j < w; j++) out |= left[j];
        if (out) c[b][1]++;
        else {
            c[b][2]++;
            int cone = 0;
            for (long j = 0; j < w && !cone; j++)
                for (W a = l[j]; a && !cone; a &= a - 1) {
                    long x = j * 64 + __builtin_ctzll(a);
                    const W *r = near + x * w;
                    W miss = 0;
                    for (long h = 0; h < w && !miss; h++) miss = l[h] & ~r[h] & ~(h == x >> 6 ? (W)1 << (x & 63) : 0);
                    cone = !miss;
                }
            c[b][3] += cone;
        }
        if (i % every == 0) {
            double pairs = 0;
            for (long j = 0; j < w; j++)
                for (W a = l[j]; a; a &= a - 1) {
                    const W *r = near + (j * 64 + __builtin_ctzll(a)) * w;
                    long s2 = 0;
                    for (long h = 0; h < w; h++) s2 += __builtin_popcountll(r[h] & l[h]);
                    pairs += s2;
                }
            c[b][5] += pairs / 2;
        }
        took[b] += i % every == 0;
    }
    for (long b = 0; b < BINS; b++) c[b][5] = took[b] ? c[b][5] * (seen[b] - c[b][0]) / took[b] : 0;
    double all[6] = {0};
    for (long b = 0; b < BINS; b++) for (int h = 0; h < 6; h++) all[h] += c[b][h];
    const char *name[6] = {"empty", "parts", "whole", "cone", "tri", "tet"};
    printf("{\"n\":%ld,\"edges\":%ld,\"every\":%ld", n, k, every);
    for (int h = 0; h < 6; h++) printf(",\"%s\":%.0f", name[h], all[h]);
    printf(",\"bins\":{");
    for (int h = 0; h < 6; h++) {
        printf("%s\"%s\":[", h ? "," : "", name[h]);
        for (long b = 0; b < BINS; b++) printf("%s%.0f", b ? "," : "", c[b][h]);
        printf("]");
    }
    printf("}}\n");
    return 0;
}
