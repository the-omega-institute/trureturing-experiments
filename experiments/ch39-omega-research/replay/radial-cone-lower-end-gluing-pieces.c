// Connected pieces hung on three terminals, tested against the inequalities of the finite cone of
// radial-cone-lower-end-gluing.md, section 6.  Compiled and run by radial-cone-lower-end-gluing-certificate.py;
// by hand:  cc -O2 -o pieces radial-cone-lower-end-gluing-pieces.c ; ./pieces m rows.txt [first last [cosets]]
//
// A piece is a connected simple graph H on m hidden vertices (1 <= m <= 7) together with the sets a, b, c of hidden
// vertices joined to the terminals A, B, C, all three nonempty.  Every edge is a (2,1,0) edge: same ray 2, different
// coset 1, same coset and different ray 0.  Edges between terminals are left out, they are factors of the terminal law.
//
// Coverage.  H runs over one representative of every isomorphism class (the largest edge mask of its orbit is never
// needed: orbits are marked).  Relabelling the terminals allows a <= b <= c as bit masks.  Among all images of {a,b,c}
// under Aut(H) take one with the least smallest member; that member is then the least mask of its own Aut(H)-orbit.  So
// it is enough to visit a = least mask of its orbit and all b, c with a <= b <= c.  The sum of m!/|Aut(H)| over the
// representatives is printed; it has to be the number of connected labelled graphs on m vertices.
//
// Class values.  Fix the coset of every vertex.  A monochromatic edge contributes 2 and forces equal rays, a
// monochromatic component without terminal has 4 rays, an edge between different cosets contributes 1.  With
//   e(S) edges of H inside S,  z(x,S) components of H[S] that miss x,  n(x,S) = |x & S|,
//   g_x(S) = 2^(e+n(x,S)) 4^z(x,S)   (terminal set of one point),   g_0(S) = 2^e 4^z(0,S)   (no terminal),
// every class value is a sum over ordered partitions of the hidden vertices into the three cosets.  With n cosets a class
// whose terminals occupy k of them has n - k free cosets, and each free coset is one more factor g_0 in the product of set
// functions (f g)(R) = sum over X in R of f(X) g(R-X).  The last argument n = 2 evaluates the resulting polynomial in n at
// 2: the class J then carries the inverse of g_0, and its value is an integer that is not a count (section 10 of the note).
// Integer range, three cosets: a class value is a sum of at most 3^7 terms.  A term is 2 to the number of monochromatic
// edges plus twice the number of monochromatic components without terminal, and this exponent is largest when all edges
// are present and monochromatic, 21 + 21 = 42.  So class values are below 2^54; the rows have absolute coefficient sums
// below 2^9 (checked), and every sum stays below 2^63.  With two cosets the bound is checked while running.
//
// rows.txt: the number of rows, then rows of 12 integers in the order E FAB FAC FBC O GAB GAC GBC HAB HAC HBC J.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
enum { MX = 7, NS = 1 << MX };
static int m, ns, np, pairs, cosets = 3, pu[21], pv[21], eid[MX][MX], perm[5040][MX];
static int nrow, row[512][12];
static int esub[NS], comp[NS][MX], ncomp[NS];
static signed char zz[NS][NS], nn[NS][NS];
static unsigned char con[NS][NS][NS];                 // con[x][y][S]: some component of H[S] meets both x and y
static ll g[NS][NS];                                  // g[x][S]
static ll h[NS][NS], h0[NS], j1[NS][NS];              // g_x g_0^(cosets-2), g_0^(cosets-1), g_x g_0^(cosets-3)
static ll pr[NS][NS], G2[NS][NS][NS], G2n[NS][NS][NS];

static void permute(int *p, int k) {
  if (k == m) { memcpy(perm[np++], p, sizeof(int) * m); return; }
  for (int i = k; i < m; i++) { int t = p[k]; p[k] = p[i]; p[i] = t; permute(p, k + 1); t = p[k]; p[k] = p[i]; p[i] = t; }
}
static int image(int mask, const int *q) {
  int r = 0; for (int e = 0; e < pairs; e++) if (mask >> e & 1) r |= 1 << eid[q[pu[e]]][q[pv[e]]]; return r;
}
static int connected(const int *adj) {
  int s = 1, f = 1;
  while (f) { int x = 0; for (int t = f; t; t &= t - 1) x |= adj[__builtin_ctz(t)]; x &= ~s; s |= x; f = x; }
  return s == ns - 1;
}
static void tables(int mask, const int *adj) {
  for (int S = 0; S < ns; S++) {
    int e = 0; for (int i = 0; i < pairs; i++) if ((mask >> i & 1) && (S >> pu[i] & 1) && (S >> pv[i] & 1)) e++;
    esub[S] = e; ncomp[S] = 0;
    for (int rem = S; rem;) {
      int c = rem & -rem, f = c;
      while (f) { int x = 0; for (int t = f; t; t &= t - 1) x |= adj[__builtin_ctz(t)]; x &= S & ~c; c |= x; f = x; }
      comp[S][ncomp[S]++] = c; rem &= ~c;
    }
    for (int x = 0; x < ns; x++) {
      int z = 0; for (int i = 0; i < ncomp[S]; i++) z += !(comp[S][i] & x);
      zz[x][S] = z; nn[x][S] = __builtin_popcount(x & S); g[x][S] = 1LL << (e + nn[x][S] + 2 * z);
    }
  }
  for (int x = 0; x < ns; x++) for (int y = 0; y < ns; y++) for (int S = 0; S < ns; S++) {
    int c = 0; for (int i = 0; i < ncomp[S]; i++) if ((comp[S][i] & x) && (comp[S][i] & y)) { c = 1; break; }
    con[x][y][S] = c;
    // two terminals x, y in one coset together with S: all, and with x, y in different components
    ll w = 1LL << (esub[S] + nn[x][S] + nn[y][S] + 2 * zz[x | y][S]);
    G2[x][y][S] = w; G2n[x][y][S] = c ? 0 : w;
  }
  static ll inv[NS];                                    // inverse of g_0, used for two cosets only
  inv[0] = 1; for (int R = 1; R < ns; R++) { ll s = 0; for (int X = R; X; X = (X - 1) & R) s += g[0][X] * inv[R & ~X]; inv[R] = -s; }
  for (int x = 0; x < ns; x++) for (int R = 0; R < ns; R++) {
    ll s = 0, t = 0; for (int X = R;; X = (X - 1) & R) { s += g[x][X] * g[0][R & ~X]; t += g[x][X] * inv[R & ~X]; if (!X) break; }
    h[x][R] = cosets == 3 ? s : g[x][R]; j1[x][R] = cosets == 3 ? g[x][R] : t;
    if (!x) h0[R] = cosets == 3 ? s : g[0][R];
  }
}
int main(int ac, char **av) {
  if (ac < 3) return 2;
  m = atoi(av[1]); if (m < 1 || m > MX) return 2;
  ns = 1 << m;
  FILE *f = fopen(av[2], "r"); if (!f || fscanf(f, "%d", &nrow) != 1 || nrow > 512) return 2;
  for (int i = 0; i < nrow; i++) for (int k = 0; k < 12; k++) if (fscanf(f, "%d", &row[i][k]) != 1) return 2;
  fclose(f);
  for (int i = 0; i < nrow; i++) { int t = 0; for (int k = 0; k < 12; k++) t += abs(row[i][k]); if (t >= 512) return 2; }
  long first = ac > 4 ? atol(av[3]) : 0, last = ac > 4 ? atol(av[4]) : 1000000000L;
  if (ac > 5) cosets = atoi(av[5]);
  if (cosets != 2 && cosets != 3) return 2;
  for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) { pu[pairs] = i; pv[pairs] = j; eid[i][j] = eid[j][i] = pairs++; }
  int p0[MX]; for (int i = 0; i < m; i++) p0[i] = i;
  permute(p0, 0);
  char *seen = calloc(1L << pairs, 1);
  long classes = 0; ll labelled = 0, pieces = 0, bad = 0, top = 0, ties = 0;
  for (long gm = 0; gm < 1L << pairs; gm++) if (!seen[gm]) {
    static int aut[5040]; int na = 0; long orb = 0;
    for (int q = 0; q < np; q++) { int t = image((int)gm, perm[q]); if (!seen[t]) { seen[t] = 1; orb++; } if (t == gm) aut[na++] = q; }
    int adj[MX] = {0}; for (int e = 0; e < pairs; e++) if (gm >> e & 1) { adj[pu[e]] |= 1 << pv[e]; adj[pv[e]] |= 1 << pu[e]; }
    if (!connected(adj)) continue;
    long id = classes++;
    labelled += orb;
    if (id < first || id >= last) continue;
    tables((int)gm, adj);
    char least[NS]; memset(least, 0, sizeof least);
    for (int x = 1; x < ns; x++) {
      int ok = 1;
      for (int q = 0; q < na && ok; q++) { int t = 0; for (int i = 0; i < m; i++) if (x >> i & 1) t |= 1 << perm[aut[q]][i]; if (t < x) ok = 0; }
      least[x] = ok;
    }
    const int full = ns - 1;
    double mj = 0; for (int x = 0; x < ns; x++) for (int S = 0; S < ns; S++) { double t = j1[x][S]; if (t < 0) t = -t; if (t > mj) mj = t; }
    for (int b = 1; b < ns; b++) {
      double mp = 0;
      for (int c = b; c < ns; c++) for (int R = 0; R < ns; R++) {   // terminals b and c alone in two different cosets
        ll s = 0; for (int X = R;; X = (X - 1) & R) { s += g[b][X] * g[c][R & ~X]; if (!X) break; }
        pr[c][R] = s; if (s > mp) mp = s;
      }
      if (cosets == 2 && mj * mp * ns * 512 > 9e18) { puts("integer range exceeded"); return 2; }
      for (int a = 1; a <= b; a++) if (least[a]) for (int c = b; c < ns; c++) {
        ll w[12] = {0}; const int u = a | b | c;
        for (int S = 0; S < ns; S++) {
          const int R = full & ~S, ab = con[a][b][S], acn = con[a][c][S], bc = con[b][c][S];
          const ll x = (1LL << (esub[S] + nn[a][S] + nn[b][S] + nn[c][S] + 2 * zz[u][S])) * h0[R];
          w[0] += x; w[1] += (acn | bc) ? 0 : x; w[2] += (ab | bc) ? 0 : x; w[3] += (ab | acn) ? 0 : x; w[4] += (ab | acn | bc) ? 0 : x;
          w[5] += G2[a][b][S] * h[c][R]; w[6] += G2[a][c][S] * h[b][R]; w[7] += G2[b][c][S] * h[a][R];
          w[8] += G2n[a][b][S] * h[c][R]; w[9] += G2n[a][c][S] * h[b][R]; w[10] += G2n[b][c][S] * h[a][R];
          w[11] += j1[a][S] * pr[c][R];
        }
        pieces++;
        for (int k = 0; k < 12; k++) if (w[k] > top) top = w[k];
        for (int i = 0; i < nrow; i++) {
          ll s = 0; for (int k = 0; k < 12; k++) s += row[i][k] * w[k];
          ties += s == 0;
          if (s < 0 && bad++ < 5) { printf("below zero: row %d, edge mask %ld, attachments %d %d %d, value %lld\n", i, gm, a, b, c, s); }
        }
      }
    }
  }
  printf("m=%d classes=%ld labelled=%lld pieces=%lld ties=%lld top=%lld negative=%lld\n", m, classes, labelled, pieces, ties, top, bad);
  const int code = bad || top >= 1LL << 54;
  puts(code ? "RESULT: FAILED" : "RESULT: as stated");      // as stated: no row is negative, every class value is below 2^54
  return code;
}
