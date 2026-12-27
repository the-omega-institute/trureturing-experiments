// Second enumeration of the pieces of radial-cone-lower-end-gluing.md, section 6, for up to seven hidden vertices.  It shares
// no code with radial-cone-lower-end-gluing-pieces.c.  Compiled and run by radial-cone-lower-end-gluing-second-reader-seven.py.
//
//   graphs m              the connected graphs with m vertices whose edge mask is the smallest among its relabellings
//   check m rows k parts  part k of these graphs: every multiset {a,b,c} of three nonempty attachment sets, all rows >= 0?
//   test m count seed     class values from the tables against direct sums over the twelve rays;
//                         count = 0 takes every piece, otherwise count random pieces
//
// No automorphisms are used: for every graph all (n+2 choose 3) multisets are visited, n = 2^m - 1.
// The program prints data only; the Python program draws the conclusions.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int64_t ll;
static int m, P, V, np, ng;                 // V = 2^m - 1, the set of all hidden vertices
static int eid[7][7], eu[21], ev[21], perm[5040][7];
static int graph[1024], aut[1024];

static void permute(int *p, int k) {
  if (k == m) { memcpy(perm[np++], p, sizeof(int) * m); return; }
  for (int i = k; i < m; i++) {
    int t = p[k]; p[k] = p[i]; p[i] = t;
    permute(p, k + 1);
    t = p[k]; p[k] = p[i]; p[i] = t;
  }
}
static int spread(int g, int set) {         // vertices reached from set along the edges of g
  for (;;) {
    int n = set;
    for (int e = 0; e < P; e++) if (g >> e & 1) {
      if (n >> eu[e] & 1) n |= 1 << ev[e];
      if (n >> ev[e] & 1) n |= 1 << eu[e];
    }
    if (n == set) return set;
    set = n;
  }
}
static void find_graphs(void) {
  for (int g = 0; g < 1 << P; g++) {
    if (spread(g, 1) != V) continue;
    int fixed = 0, smallest = 1;
    for (int q = 0; q < np && smallest; q++) {
      int h = 0;
      for (int e = 0; e < P; e++) if (g >> e & 1) h |= 1 << eid[perm[q][eu[e]]][perm[q][ev[e]]];
      if (h < g) smallest = 0;
      if (h == g) fixed++;
    }
    if (smallest) { graph[ng] = g; aut[ng++] = fixed; }
  }
}

// ---- tables for one graph.  S is the set of hidden vertices in one coset; an edge inside S forces equal labels and gives 2;
// a component of S whose label is not fixed by a terminal gives 4.
static int parts_of[128], edges_of[128], part[128][7];
static int hit[128][128], in[128][128], pop[128];
static ll free1[128], free2[128], one[128][128], oneFree[128][128];
static ll same[128][128][128], diff[128][128][128], oneOne[128][128][128];

static void tables(int g) {
  for (int S = 0; S <= V; S++) {
    int inside = 0, left = S;
    for (int e = 0; e < P; e++) if ((g >> e & 1) && (S >> eu[e] & 1) && (S >> ev[e] & 1)) inside |= 1 << e;
    edges_of[S] = pop[inside & 127] + pop[inside >> 7 & 127] + pop[inside >> 14 & 127];
    parts_of[S] = 0;
    while (left) { int c = spread(inside, left & -left); part[S][parts_of[S]++] = c; left &= ~c; }
    for (int x = 0; x <= V; x++) {
      hit[S][x] = 0;
      for (int k = 0; k < parts_of[S]; k++) if (part[S][k] & x) hit[S][x] |= 1 << k;
      in[S][x] = pop[S & x];
    }
    free1[S] = (ll)1 << (edges_of[S] + 2 * parts_of[S]);
  }
  for (int x = 0; x <= V; x++) for (int S = 0; S <= V; S++)
    one[x][S] = (ll)1 << (edges_of[S] + in[S][x] + 2 * (parts_of[S] - pop[hit[S][x]]));
  memset(free2, 0, sizeof free2);
  for (int U = 0; U <= V; U++) for (int S = U;; S = (S - 1) & U) { free2[U] += free1[S] * free1[U ^ S]; if (!S) break; }
  for (int x = 1; x <= V; x++) {
    for (int U = 0; U <= V; U++) {
      ll s = 0;
      for (int S = U;; S = (S - 1) & U) { s += one[x][S] * free1[U ^ S]; if (!S) break; }
      oneFree[x][U] = s;
    }
    for (int y = x; y <= V; y++) for (int S = 0; S <= V; S++) {
      ll w = (ll)1 << (edges_of[S] + in[S][x] + in[S][y] + 2 * (parts_of[S] - pop[hit[S][x] | hit[S][y]]));
      same[x][y][S] = w;
      diff[x][y][S] = hit[S][x] & hit[S][y] ? 0 : w;
      ll s = 0;
      for (int R = S;; R = (R - 1) & S) { s += one[x][R] * one[y][S ^ R]; if (!R) break; }
      oneOne[x][y][S] = s;
    }
  }
}
// twelve class values in the order E FAB FAC FBC O GAB GAC GBC HAB HAC HBC J, for a <= b <= c
static void values(int a, int b, int c, ll *w) {
  memset(w, 0, 12 * sizeof(ll));
  const ll *sab = same[a][b], *sac = same[a][c], *sbc = same[b][c], *dab = diff[a][b], *dac = diff[a][c], *dbc = diff[b][c];
  const ll *fa = oneFree[a], *fb = oneFree[b], *fc = oneFree[c], *ta = one[a], *tbc = oneOne[b][c];
  for (int S = 0; S <= V; S++) {
    int R = V ^ S, x = hit[S][a], y = hit[S][b], z = hit[S][c];
    ll t = free2[R] << (edges_of[S] + in[S][a] + in[S][b] + in[S][c] + 2 * (parts_of[S] - pop[x | y | z]));
    int xy = x & y, xz = x & z, yz = y & z;
    w[0] += t;
    if (!(xz | yz)) w[1] += t;
    if (!(xy | yz)) w[2] += t;
    if (!(xy | xz)) w[3] += t;
#ifdef BROKEN
    if (!(xy | xz)) w[4] += t;
#else
    if (!(xy | xz | yz)) w[4] += t;
#endif
    w[5] += sab[S] * fc[R]; w[6] += sac[S] * fb[R]; w[7] += sbc[S] * fa[R];
    w[8] += dab[S] * fc[R]; w[9] += dac[S] * fb[R]; w[10] += dbc[S] * fa[R];
    w[11] += ta[S] * tbc[R];
  }
}

// ---- the same twelve values by summing over the rays of the hidden vertices one after another
static const int rep[12][3] = {{0,0,0},{0,0,1},{0,1,0},{1,0,0},{0,1,2},{0,0,4},{0,4,0},{4,0,0},{0,1,4},{0,4,1},{4,0,1},{0,4,8}};
static int ray[7], att[3];
static int W(int r, int s) { return r == s ? 2 : r / 4 == s / 4 ? 0 : 1; }
static ll walk(int g, const int *t, int v) {
  if (v == m) return 1;
  ll s = 0;
  for (int r = 0; r < 12; r++) {
    ll w = 1;
    for (int k = 0; k < 3 && w; k++) if (att[k] >> v & 1) w *= W(r, t[k]);
    for (int u = 0; u < v && w; u++) if (g >> eid[u][v] & 1) w *= W(r, ray[u]);
    if (w) { ray[v] = r; s += w * walk(g, t, v + 1); }
  }
  return s;
}
static uint64_t seed;
static int draw(int n) { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return (int)((seed >> 20) % (uint64_t)n); }

int main(int argc, char **argv) {
  if (argc < 3) return 2;
  m = atoi(argv[2]);
  if (m < 1 || m > 7) return 2;
  for (int u = 0; u < m; u++) for (int v = u + 1; v < m; v++) { eu[P] = u; ev[P] = v; eid[u][v] = eid[v][u] = P++; }
  V = (1 << m) - 1;
  for (int x = 1; x < 128; x++) pop[x] = pop[x >> 1] + (x & 1);
  int p[7]; for (int i = 0; i < m; i++) p[i] = i;
  permute(p, 0);
  find_graphs();
  if (!strcmp(argv[1], "graphs")) {
    ll labelled = 0; for (int i = 0; i < ng; i++) labelled += np / aut[i];
    printf("%d %lld\n", ng, (long long)labelled);
    return 0;
  }
  if (!strcmp(argv[1], "test") && argc == 5) {
    int count = atoi(argv[3]); ll done = 0, wrong = 0; seed = 88172645463325252ull ^ (uint64_t)atoll(argv[4]) * 2654435761ull;
    for (int i = 0; count ? i < count : i < ng; i++) {
      int g = graph[count ? draw(ng) : i];
      tables(g);
      for (int a = 1; a <= V; a++) for (int b = a; b <= V; b++) for (int c = b; c <= V; c++) {
        if (count) {
          int x = 1 + draw(V), y = 1 + draw(V), z = 1 + draw(V), t;
          if (x > y) { t = x; x = y; y = t; }
          if (y > z) { t = y; y = z; z = t; }
          if (x > y) { t = x; x = y; y = t; }
          a = x; b = y; c = z;
        }
        ll w[12]; values(a, b, c, w);
        att[0] = a; att[1] = b; att[2] = c;
        int bad = 0; for (int k = 0; k < 12; k++) if (walk(g, rep[k], 0) != w[k]) bad = 1;
        wrong += bad; done++;
        if (count) { a = b = c = V; }
      }
    }
    printf("%lld %lld\n", (long long)done, (long long)wrong);
    return 0;
  }
  if (!strcmp(argv[1], "check") && argc == 6) {
    static int row[256][12]; int n = 0, k = atoi(argv[4]), parts = atoi(argv[5]);
    FILE *f = fopen(argv[3], "r"); if (!f) return 2;
    while (n < 256 && fscanf(f, "%d%d%d%d%d%d%d%d%d%d%d%d", row[n], row[n]+1, row[n]+2, row[n]+3, row[n]+4, row[n]+5, row[n]+6, row[n]+7, row[n]+8, row[n]+9, row[n]+10, row[n]+11) == 12) n++;
    fclose(f);
    ll done = 0, negative = 0, zero = 0, largest = 0; int graphs = 0;
    for (int i = k - 1; i < ng; i += parts) {
      tables(graph[i]); graphs++;
      for (int a = 1; a <= V; a++) for (int b = a; b <= V; b++) for (int c = b; c <= V; c++) {
        ll w[12]; values(a, b, c, w);
        for (int j = 0; j < 12; j++) if (w[j] > largest) largest = w[j];
        for (int q = 0; q < n; q++) {
          ll s = 0; for (int j = 0; j < 12; j++) s += row[q][j] * w[j];
          negative += s < 0; zero += s == 0;
        }
        done++;
      }
    }
    printf("%d %d %lld %lld %lld %lld\n", n, graphs, (long long)done, (long long)negative, (long long)zero, (long long)largest);
    return 0;
  }
  return 2;
}
