"""Exact tracking of the "bad" vertices of a polytope under successive halfspace cuts.

Polytope P_0 = [-tau,tau]^n (constraint l < n: x_l <= tau; n <= l < 2n: -x_{l-n} <= tau),
P_j = P_{j-1} ∩ {a_j . x <= b_j}.  A point is "good" if a given predicate holds; the predicate
must define a convex set (here: L_3(K(x)) positive definite, K affine in x).

Facts used (each proved in section 4.5 of the note):
  F1  every vertex of P_j is either a vertex of P_{j-1} lying in the new halfspace, or the
      crossing point of an edge [u,w] of P_{j-1} with a_j.u < b_j < a_j.w (or reversed);
  F2  a crossing point of an edge with two good ends is good (convexity);
  F3  at a simple vertex (exactly n tight constraints, independent) the edges are obtained by
      relaxing one tight constraint at a time; a crossing point in the open edge is again simple.
So it suffices to keep the list of bad vertices and to examine all edges at each of them
(also at those cut off by the new halfspace).  A bad vertex on the new hyperplane and a zero step raise
AssertionError, a singular system raises ZeroDivisionError; ties at the far end of an edge need no test
(see the note).
All arithmetic is exact (fmpq)."""
from flint import fmpq, fmpq_mat

class Tracker:
    def __init__(self, n, tau):
        self.n = n; self.tau = fmpq(tau)
        self.A = []; self.B = []; self.nz = []
        for m in range(n):
            a = [0] * n; a[m] = 1; self._add(a, self.tau)
        for m in range(n):
            a = [0] * n; a[m] = -1; self._add(a, self.tau)
    def _add(self, a, b):
        self.A.append(list(a)); self.B.append(fmpq(b)); self.nz.append([(i, v) for i, v in enumerate(a) if v])
    def dot(self, l, x):
        s = fmpq(0)
        for i, v in self.nz[l]: s += v * x[i]
        return s
    def box_vertex(self, bits):
        """vertex of the box: coordinate m is +tau if bit m of `bits` is set."""
        x = []; T = []
        for m in range(self.n):
            if (bits >> m) & 1: x.append(self.tau); T.append(m)
            else: x.append(-self.tau); T.append(self.n + m)
        return (x, tuple(sorted(T)))
    def edges(self, x, T):
        n = self.n; ncons = len(self.A); Tset = set(T)
        Fc = {}; NB = []
        for c in T:
            if c < n: Fc[c] = 1
            elif c < 2 * n: Fc[c - n] = -1
            else: NB.append(c)
        assert len(Fc) + len(NB) == n, 'tight set must have n members'
        J = [m for m in range(n) if m not in Fc]
        k = len(NB); assert len(J) == k, 'tight set inconsistent'
        if k:
            CJi = fmpq_mat(k, k, [fmpq(self.A[c][j]) for c in NB for j in J]).inv()  # raises if singular
        out = []
        slack = [self.B[l] - self.dot(l, x) for l in range(ncons)]
        for c in T:
            assert slack[c] == 0, 'listed constraint not tight'
        for i, c in enumerate(T):
            d = [fmpq(0)] * n
            if c < 2 * n:
                m = c if c < n else c - n; sg = Fc[m]
                d[m] = fmpq(-sg)
                if k:
                    dJ = CJi * fmpq_mat(k, 1, [fmpq(sg * self.A[cc][m]) for cc in NB])
                    for r, j in enumerate(J): d[j] = dJ[r, 0]
            else:
                r0 = NB.index(c)
                for r, j in enumerate(J): d[j] = -CJi[r, r0]
            best = None
            for l in range(ncons):
                if l in Tset: continue
                ad = fmpq(0)
                for jj, v in self.nz[l]: ad += v * d[jj]
                if ad > 0:
                    s = slack[l] / ad
                    if best is None or s < best: best = s
            assert best is not None and best > 0, 'degenerate vertex or unbounded edge'
            out.append((i, d, best))
        return out
    def cut(self, bad, a_new, b_new, good):
        """Add the halfspace a_new.x <= b_new.  `bad`: list of (x,T), all bad vertices of the
        current polytope.  Returns (new bad list, statistics)."""
        n = self.n; newidx = len(self.A)
        nz = [(i, v) for i, v in enumerate(a_new) if v]
        def val(x):
            s = -fmpq(b_new)
            for i, v in nz: s += v * x[i]
            return s
        keep = []; newbad = []; seen = set(); nev = 0; nrem = 0
        for (x, T) in bad:
            v0 = val(x)
            assert v0 != 0, 'degenerate: a bad vertex lies on the new hyperplane'
            if v0 < 0: keep.append((x, T))
            else: nrem += 1
            for (i, d, s) in self.edges(x, T):
                ad = fmpq(0)
                for jj, v in nz: ad += v * d[jj]
                vw = v0 + s * ad
                if (v0 > 0 and vw < 0) or (v0 < 0 and vw > 0):
                    Ty = tuple(sorted([u for u in T if u != T[i]] + [newidx]))
                    if Ty in seen: continue
                    seen.add(Ty)
                    lam = v0 / (v0 - vw) * s
                    y = [xi + lam * di for xi, di in zip(x, d)]
                    nev += 1
                    if not good(y): newbad.append((y, Ty))
        self._add(a_new, b_new)
        return keep + newbad, {'removed': nrem, 'kept': len(keep), 'checked': nev, 'new_bad': len(newbad)}
