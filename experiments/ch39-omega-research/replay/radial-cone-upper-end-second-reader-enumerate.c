/* Second-reader enumeration, written independently of the other two C programs.
   Simple graphs with terminals 0,1,2 and m internal vertices 3..m+2 such that
     - the terminals are pairwise nonadjacent and each has at least two neighbours,
     - every internal vertex has degree at least three.
   Internal graphs are taken up to isomorphism (smallest edge mask over all relabellings);
   the three terminal neighbourhoods are taken as a multiset.
   For every such graph the six pattern masses are computed by summing 2^{m(c)} 4^{k(c)}
   directly over all ordered partitions of the vertex set into three colour classes
   (no subset convolution), and the signs of
     C1 = 24a+30b-12t+2c+5g-9k,  F1 = 8a+g-2t-2k,  F2 = 2c+2g-4b-6t-3k
   are tested in exact integer arithmetic.
   usage: <program> m        (m = 5 gives 8 vertices, m = 6 gives 9 vertices)
   output: one line "m=.. graphs=.. negC1=.. negF1=.. negF2=.. tightC1=.. identity_fail=.."; exit 1 on any negative. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef __int128 big;
static int m, n, npair, pu[32], pv[32], pid[8][8];
static int perm[5040][8], nperm;
static void gen(int *a, int k) {
  if (k == m) { memcpy(perm[nperm++], a, sizeof(int) * m); return; }
  for (int i = k; i < m; i++) { int t = a[k]; a[k] = a[i]; a[i] = t; gen(a, k + 1); t = a[k]; a[k] = a[i]; a[i] = t; }
}
static int smallest(int g) {
  int best = g;
  for (int p = 0; p < nperm; p++) {
    int h = 0;
    for (int e = 0; e < npair; e++) if (g >> e & 1) h |= 1 << pid[perm[p][pu[e]]][perm[p][pv[e]]];
    if (h < best) best = h;
  }
  return best;
}
int main(int argc, char **argv) {
  if (argc < 2) return 2;
  m = atoi(argv[1]); if (m < 2 || m > 6) return 2;
  n = m + 3;
  for (int u = 0; u < m; u++) for (int v = u + 1; v < m; v++) { pid[u][v] = pid[v][u] = npair; pu[npair] = u; pv[npair] = v; npair++; }
  int a0[8]; for (int i = 0; i < m; i++) a0[i] = i; gen(a0, 0);
  int nsub = 0, sub[64];
  for (int s = 0; s < (1 << m); s++) if (__builtin_popcount(s) >= 2) sub[nsub++] = s;
  int full = (1 << n) - 1;
  static int ecount[512], kcount[512], conn[512];
  long graphs = 0, negC1 = 0, negF1 = 0, negF2 = 0, tight = 0, idfail = 0;
  for (int g = 0; g < (1 << npair); g++) {
    if (smallest(g) != g) continue;
    for (int i1 = 0; i1 < nsub; i1++) for (int i2 = i1; i2 < nsub; i2++) for (int i3 = i2; i3 < nsub; i3++) {
      int nb[3] = { sub[i1], sub[i2], sub[i3] };
      int adj[9]; memset(adj, 0, sizeof adj);
      for (int e = 0; e < npair; e++) if (g >> e & 1) { adj[3 + pu[e]] |= 1 << (3 + pv[e]); adj[3 + pv[e]] |= 1 << (3 + pu[e]); }
      for (int t = 0; t < 3; t++) for (int v = 0; v < m; v++) if (nb[t] >> v & 1) { adj[t] |= 1 << (3 + v); adj[3 + v] |= 1 << t; }
      int ok = 1;
      for (int v = 3; v < n; v++) if (__builtin_popcount(adj[v]) < 3) ok = 0;
      if (!ok) continue;
      graphs++;
      /* per vertex subset: number of induced edges, number of components, which terminals are joined */
      for (int M = 0; M <= full; M++) {
        int e2 = 0, k = 0, left = M, cid[3] = { -1, -1, -1 };
        for (int v = 0; v < n; v++) if (M >> v & 1) e2 += __builtin_popcount(adj[v] & M);
        while (left) {
          int c = left & -left, f = c;
          while (f) { int v = __builtin_ctz(f); f &= f - 1; int x = adj[v] & M & ~c; c |= x; f |= x; }
          for (int t = 0; t < 3; t++) if (c >> t & 1) cid[t] = k;
          k++; left &= ~c;
        }
        ecount[M] = e2 / 2; kcount[M] = k;
        int cc = 0;
        if (cid[0] >= 0 && cid[0] == cid[1]) cc |= 1;
        if (cid[0] >= 0 && cid[0] == cid[2]) cc |= 2;
        if (cid[1] >= 0 && cid[1] == cid[2]) cc |= 4;
        conn[M] = cc;
      }
      big a = 0, b = 0, t_ = 0, c = 0, gg = 0, kap = 0, Z = 0;
      for (int M0 = 0; M0 <= full; M0++) {
        int rest = full ^ M0;
        for (int M1 = rest;; M1 = (M1 - 1) & rest) {
          int M2 = rest ^ M1;
          int cls[3] = { M0, M1, M2 };
          big w = (big)1 << (ecount[M0] + ecount[M1] + ecount[M2] + 2 * (kcount[M0] + kcount[M1] + kcount[M2]));
          Z += w;
          int col[3];
          for (int t = 0; t < 3; t++) col[t] = (M0 >> t & 1) ? 0 : ((M1 >> t & 1) ? 1 : 2);
          if (col[0] == col[1] && col[1] == col[2]) {
            int cc = conn[cls[col[0]]];
            if (cc == 7) a += w; else if (cc == 0) t_ += w; else if (cc == 1 || cc == 2 || cc == 4) b += w; else { fprintf(stderr, "bad\n"); return 3; }
          } else if (col[0] != col[1] && col[0] != col[2] && col[1] != col[2]) kap += w;
          else {
            int x, y; if (col[0] == col[1]) { x = 0; y = 1; } else if (col[0] == col[2]) { x = 0; y = 2; } else { x = 1; y = 2; }
            int bit = (x == 0 && y == 1) ? 1 : ((x == 0 && y == 2) ? 2 : 4);
            if (conn[cls[col[x]]] & bit) c += w; else gg += w;
          }
          if (M1 == 0) break;
        }
      }
      big C1 = 24 * a + 30 * b - 12 * t_ + 2 * c + 5 * gg - 9 * kap;
      big F1 = 8 * a + gg - 2 * t_ - 2 * kap;
      big F2 = 2 * c + 2 * gg - 4 * b - 6 * t_ - 3 * kap;
      if (C1 != 3 * F1 + F2 + 34 * b) idfail++;
      if (a + b + t_ + c + gg + kap != Z) idfail++;
      if (C1 < 0) negC1++;
      if (F1 < 0) negF1++;
      if (F2 < 0) negF2++;
      if (C1 == 0) tight++;
    }
  }
  printf("m=%d graphs=%ld negC1=%ld negF1=%ld negF2=%ld tightC1=%ld identity_fail=%ld\n", m, graphs, negC1, negF1, negF2, tight, idfail);
  return (negC1 || negF1 || negF2 || idfail) ? 1 : 0;
}
