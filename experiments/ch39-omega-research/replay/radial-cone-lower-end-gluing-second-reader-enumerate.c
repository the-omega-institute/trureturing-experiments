// Second enumeration of the pieces of radial-cone-lower-end-gluing.md, section 6, by canonical codes and direct sums over
// rays.  It shares no code with radial-cone-lower-end-gluing-pieces.c.  Compiled and run by
// radial-cone-lower-end-gluing-second-reader-check.py; by hand:  cc -O2 -o en ...-enumerate.c ; ./en m mode
//
// A piece has m hidden vertices, attachment sets a[i] (bit 1 = A, 2 = B, 4 = C) and an edge mask; every edge is (2,1,0).
//   mode 0  every simple piece, also disconnected ones, one per orbit of hidden permutations
//   mode 1  hidden graph connected, all three terminals met, every hidden vertex of total degree at least 3,
//           one per orbit of hidden and terminal permutations
// A code is printed when no permutation gives a smaller code.  Output: m a[0..m-1] edgemask and the twelve class values
// in the order E FAB FAC FBC O GAB GAC GBC HAB HAC HBC J.  It prints data only; the Python program draws the conclusions.
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
static int m, a[8], pu[28], pv[28], np, adj[8], eidx[8][8], st[8], term[3], perms[5040][8], nperm;
static const int rep[12][3] = {{0,0,0},{0,0,1},{0,1,0},{1,0,0},{0,1,2},{0,0,4},{0,4,0},{4,0,0},{0,1,4},{0,4,1},{4,0,1},{0,4,8}};
static const int tp[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static int weight(int r, int s) { if (r == s) return 2; if (r / 4 == s / 4) return 0; return 1; }
static ll rec(int v) {
  if (v == m) return 1;
  ll s = 0;
  for (int r = 0; r < 12; r++) {
    ll w = 1;
    for (int t = 0; t < 3; t++) if (a[v] >> t & 1) { w *= weight(r, term[t]); if (!w) break; }
    if (!w) continue;
    for (int u = 0; u < v; u++) if (adj[v] >> u & 1) { w *= weight(r, st[u]); if (!w) break; }
    if (!w) continue;
    st[v] = r; s += w * rec(v + 1);
  }
  return s;
}
static void gen(int *p, int k) {
  if (k == m) { for (int i = 0; i < m; i++) perms[nperm][i] = p[i]; nperm++; return; }
  for (int i = k; i < m; i++) { int t = p[k]; p[k] = p[i]; p[i] = t; gen(p, k + 1); t = p[k]; p[k] = p[i]; p[i] = t; }
}
int main(int argc, char **argv) {
  if (argc < 3) return 2;
  m = atoi(argv[1]); int mode = atoi(argv[2]);
  for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) { pu[np] = i; pv[np] = j; eidx[i][j] = eidx[j][i] = np; np++; }
  int p0[8]; for (int i = 0; i < m; i++) p0[i] = i;
  gen(p0, 0);
  ll total = 1; for (int i = 0; i < m; i++) total *= 8;
  total <<= np;
  ll out = 0, scanned = 0; const int nt = mode ? 6 : 1;
  for (ll g = 0; g < total; g++) {
    ll x = g; int A[8]; for (int i = 0; i < m; i++) { A[i] = x & 7; x >>= 3; }
    const int em = (int)x;
    int ad[8] = {0}; for (int e = 0; e < np; e++) if (em >> e & 1) { ad[pu[e]] |= 1 << pv[e]; ad[pv[e]] |= 1 << pu[e]; }
    if (mode) {
      int ok = 1, uni = 0;
      for (int i = 0; i < m; i++) { if (__builtin_popcount(ad[i]) + __builtin_popcount(A[i]) < 3) { ok = 0; break; } uni |= A[i]; }
      if (!ok || uni != 7) continue;
      int comp = 1, fr = 1;
      while (fr) { int nx = 0; for (int t = fr; t; t &= t - 1) nx |= ad[__builtin_ctz(t)]; nx &= ~comp; comp |= nx; fr = nx; }
      if (comp != (1 << m) - 1) continue;
    }
    scanned++;
    int smaller = 0;
    for (int q = 0; q < nperm && !smaller; q++) for (int s = 0; s < nt; s++) {
      int B[8]; for (int i = 0; i < m; i++) { int b = 0; for (int t = 0; t < 3; t++) if (A[i] >> t & 1) b |= 1 << tp[s][t]; B[perms[q][i]] = b; }
      int em2 = 0; for (int e = 0; e < np; e++) if (em >> e & 1) em2 |= 1 << eidx[perms[q][pu[e]]][perms[q][pv[e]]];
      ll cd = em2; for (int i = m - 1; i >= 0; i--) cd = cd * 8 + B[i];
      if (cd < g) { smaller = 1; break; }
    }
    if (smaller) continue;
    for (int i = 0; i < m; i++) { a[i] = A[i]; adj[i] = ad[i]; }
    printf("%d", m); for (int i = 0; i < m; i++) printf(" %d", a[i]);
    printf(" %d", em);
    for (int o = 0; o < 12; o++) { term[0] = rep[o][0]; term[1] = rep[o][1]; term[2] = rep[o][2]; printf(" %lld", rec(0)); }
    printf("\n"); out++;
  }
  fprintf(stderr, "m=%d mode=%d scanned=%lld classes=%lld\n", m, mode, scanned, out);
  return 0;
}
