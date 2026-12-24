// Lower-end inequality of radial-cone-five-point-witness.md, section 7.
// Build and run (N vertices, multiplicities 0..M):
//   cc -O2 -o radial-cone-lower-end-inequality-check radial-cone-lower-end-inequality-check.c
//   ./radial-cone-lower-end-inequality-check 4 6     117649 graphs
//   ./radial-cone-lower-end-inequality-check 5 3     1048576 graphs
//   ./radial-cone-lower-end-inequality-check 7 1     2097152 graphs
//   ./radial-cone-lower-end-inequality-check 6 2     14348907 graphs
// The last line is 'RESULT: as stated' (exit 0) when no graph gives a negative value.
//
// Exhaustive exact check of  F(G) = sum_c 4^{k(c)} 2^{m(c)} g(c) >= 0  over all (2,1,0)-multigraphs
// on N vertices (terminals 0,1,2) with edge multiplicities 0..M.  c = coset colouring (vertex 0 fixed),
// k = number of monochromatic components, m = number of monochromatic edges (with multiplicity).
// g: all three terminals one coset: 3 components +2, 2 components -4, 1 component +2;
//    exactly two in one coset: connected +2, disconnected -1;  all cosets distinct +2.
// F >= 0 is equivalent to  q + 1/12 >= m2/2  for the law of G (m2 = mean same-coset-other-ray probability).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef __int128 I;
int N, M, E, eu[64], ev[64];
int main(int argc, char **argv) {
  N = atoi(argv[1]); M = atoi(argv[2]);
  E = 0; for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) { eu[E] = i; ev[E] = j; E++; }
  long nc = 1; for (int i = 1; i < N; i++) nc *= 3;
  int (*col)[16] = malloc(sizeof(int[16]) * nc);
  for (long q = 0; q < nc; q++) { long t = q; col[q][0] = 0; for (int i = 1; i < N; i++) { col[q][i] = t % 3; t /= 3; } }
  int mu[64] = {0}; long ng = 0, nneg = 0, nzero = 0; double minr = 1e300; int arg[64];
  while (1) {
    I F = 0, Z = 0;
    for (long q = 0; q < nc; q++) {
      int *c = col[q], par[16], m = 0;
      for (int i = 0; i < N; i++) par[i] = i;
      for (int e = 0; e < E; e++) if (mu[e] && c[eu[e]] == c[ev[e]]) {
        m += mu[e]; int a = eu[e], b = ev[e];
        while (par[a] != a) a = par[a]; while (par[b] != b) b = par[b];
        if (a != b) par[a] = b;
      }
      int k = 0, r[16]; for (int i = 0; i < N; i++) { int a = i; while (par[a] != a) a = par[a]; r[i] = a; if (a == i) k++; }
      I w = ((I)1) << (2 * k + m); int g;
      int sab = c[0] == c[1], sac = c[0] == c[2], sbc = c[1] == c[2];
      if (sab && sac) { int d = 1 + (r[1] != r[0]) + (r[2] != r[0] && r[2] != r[1]); g = d == 2 ? -4 : 2; }
      else if (sab) g = r[0] == r[1] ? 2 : -1;
      else if (sac) g = r[0] == r[2] ? 2 : -1;
      else if (sbc) g = r[1] == r[2] ? 2 : -1;
      else g = 2;
      F += w * g; Z += w;
    }
    ng++;
    if (F < 0) { nneg++; if (nneg < 5) { printf("NEGATIVE:"); for (int e = 0; e < E; e++) if (mu[e]) printf(" %d-%d:%d", eu[e], ev[e], mu[e]); printf("\n"); } }
    else if (F == 0) nzero++;
    else { double rr = (double)F / (double)Z; if (rr < minr) { minr = rr; for (int e = 0; e < E; e++) arg[e] = mu[e]; } }
    int e = 0; while (e < E && mu[e] == M) { mu[e] = 0; e++; }
    if (e == E) break; mu[e]++;
  }
  printf("N=%d M=%d graphs=%ld negative=%ld zero=%ld min positive F/Z=%.6e at", N, M, ng, nneg, nzero, minr);
  for (int e = 0; e < E; e++) if (arg[e]) printf(" %d-%d:%d", eu[e], ev[e], arg[e]);
  printf("\nRESULT: %s\n", nneg ? "FAILED" : "as stated");
  return nneg ? 1 : 0;
}
