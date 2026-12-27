"""Second reader: own bad-vertex tracking, integer homogeneous arithmetic, pure Python.

Written before reading the author's polytrack.py / cert_exact.py.

Variables e in [-1,1]^n (eps = tau * e).  Half-spaces are integer rows (alpha, beta): alpha.e <= beta.
A simple vertex is identified by its signature (sigma, C):
   sigma in {-1,0,1}^n  (0 = strictly inside the box in this coordinate), C = sorted tuple of tight half-spaces,
   #zeros = |C| = k, and the k x k matrix alpha[C, F] is invertible (F = zeros of sigma).
The coordinates are always recomputed from the signature alone (Cramer / fraction-free elimination).

What is relied on (proved in section 4.5 of the note):
  * a vertex of P cut by H that is not a vertex of P is an inner point of an edge of P whose ends are strictly
    separated by H;
  * if both ends are good (criterion concave) the point is good;
  * at a simple vertex the edges are obtained by releasing exactly one tight constraint, and an inner point of
    such an edge has exactly the other tight constraints.
Any coincidence that would break simplicity of a bad vertex raises Degenerate.
"""
from fractions import Fraction


class Degenerate(Exception):
    pass


def solve_ff(M, k):
    """fraction-free Gauss-Jordan on an integer k x (k+r) matrix.  Returns (det>0, X) with
    A X = det * RHS, i.e. X integer k x r.  Raises Degenerate if singular."""
    M = [row[:] for row in M]
    w = len(M[0]) if k else 0
    prev = 1
    for c in range(k):
        p = next((r for r in range(c, k) if M[r][c] != 0), None)
        if p is None:
            raise Degenerate("singular system")
        if p != c:
            M[c], M[p] = M[p], M[c]
            M[c] = [-x for x in M[c]]
        Mc = M[c]
        piv = Mc[c]
        for r in range(k):
            if r == c:
                continue
            Mr = M[r]
            f = Mr[c]
            for j in range(w):
                v = piv * Mr[j] - f * Mc[j]
                Mr[j] = v // prev
        prev = piv
    det = prev
    X = [row[k:] for row in M]
    if det < 0:
        det = -det
        X = [[-x for x in row] for row in X]
    return det, X


class Poly:
    def __init__(self, n, rows):
        """rows: dict name -> (alpha list of ints, beta int) meaning alpha.e <= beta"""
        self.n = n
        self.rows = rows

    def point(self, sig):
        """homogeneous integer coordinates (N, den>0) of a signature, from the tight constraints only"""
        sigma, C = sig
        F = [m for m in range(self.n) if sigma[m] == 0]
        k = len(F)
        if k != len(C):
            raise Degenerate("signature is not square")
        if k == 0:
            return list(sigma), 1
        M = []
        for c in C:
            al, be = self.rows[c]
            rhs = be - sum(al[m] * sigma[m] for m in range(self.n) if sigma[m])
            M.append([al[m] for m in F] + [rhs])
        det, X = solve_ff(M, k)
        N = [s * det for s in sigma]
        for i, m in enumerate(F):
            N[m] = X[i][0]
        return N, det

    def edges(self, sig):
        """yield (name of released constraint, direction as sparse dict m->int, signature of the edge)"""
        sigma, C = sig
        n = self.n
        F = [m for m in range(n) if sigma[m] == 0]
        k = len(F)
        fixed = [m for m in range(n) if sigma[m] != 0]
        # unknown X:  alpha[C,F] X = det * [ alpha[C,fixed] | I ]
        if k:
            M = []
            for r, c in enumerate(C):
                al = self.rows[c][0]
                M.append([al[m] for m in F] + [al[m] for m in fixed] + [1 if s == r else 0 for s in range(k)])
            det, X = solve_ff(M, k)
        else:
            det, X = 1, []
        for idx, i in enumerate(fixed):
            # move coordinate i inward: d_i = -sigma_i det, and alpha[C,F] d_F = -alpha[C,i] d_i
            d = {i: -sigma[i] * det}
            for r, m in enumerate(F):
                v = sigma[i] * X[r][idx]
                if v:
                    d[m] = v
            s2 = list(sigma)
            s2[i] = 0
            yield ("box", i), d, (tuple(s2), C)
        for r0, c in enumerate(C):
            # leave the hyperplane c towards its inside: alpha_c d = -det, alpha_c' d = 0
            d = {}
            for r, m in enumerate(F):
                v = -X[r][len(fixed) + r0]
                if v:
                    d[m] = v
            C2 = tuple(x for x in C if x != c)
            yield ("cut", c), d, (sigma, C2)


def slack(row, N, den):
    al, be = row
    return be * den - sum(a * x for a, x in zip(al, N) if a)


def add_halfspace(P, active, bad, name, is_good, stats=None, audit=True):
    """bad: dict signature -> (N, den) of ALL non-good vertices of the polytope box cut by the active half-spaces, all simple.
    Returns the same for the polytope with half-space `name` added."""
    n = P.n
    H = P.rows[name]
    keep = {}
    cut = 0
    cand = {}
    both = 0
    edges_seen = 0
    for sig, (N, den) in bad.items():
        sl = slack(H, N, den)
        if sl == 0:
            raise Degenerate("bad vertex on the new hyperplane")
        if sl > 0:
            keep[sig] = (N, den)
        else:
            cut += 1
        sigma, C = sig
        inact = [c for c in active if c not in C]
        sls = {c: slack(P.rows[c], N, den) for c in inact}
        if any(v <= 0 for v in sls.values()):
            raise Degenerate("tight or violated constraint missing from the signature")
        for rel, d, esig in P.edges(sig):
            edges_seen += 1
            rate = sum(H[0][m] * v for m, v in d.items())
            # crossing at s = sl/rate (in units where e = N/den + (s/den) d ... keep the common factor 1/den out)
            if rate == 0 or (sl > 0) != (rate > 0):
                continue
            # maximal step: box and inactive cuts;  all steps are measured as fraction num/dn with the same unit
            # box: |N_m + s d_m| <= den ;  cut: alpha.(N + s d) <= beta den
            num, dn = None, None
            for m, v in d.items():
                a = den - N[m] if v > 0 else den + N[m]
                b = v if v > 0 else -v
                if a <= 0:
                    raise Degenerate("zero step (box)")
                if num is None or a * dn < num * b:
                    num, dn = a, b
            for c in inact:
                al = P.rows[c][0]
                r = sum(al[m] * v for m, v in d.items())
                if r > 0:
                    a = sls[c]
                    if a * dn < num * r:
                        num, dn = a, r
            # crossing strictly before the other end?
            a, b = (sl, rate) if sl > 0 else (-sl, -rate)
            if a * dn >= num * b:
                continue
            nsig = (esig[0], tuple(sorted(esig[1] + (name,))))
            if nsig in cand:
                both += 1
                continue
            Q, qd = P.point(nsig)
            if audit:
                # the point computed from its tight constraints is the point found on the edge
                # e = (N + (a/b) d)/den  -> compare with Q/qd
                dd = d
                for m in range(n):
                    lhs = (N[m] * b + a * dd.get(m, 0)) * qd
                    if lhs != Q[m] * den * b:
                        raise AssertionError("point mismatch")
                # exact list of tight constraints
                for m in range(n):
                    if nsig[0][m] == 0 and not (-qd < Q[m] < qd):
                        raise Degenerate("free coordinate on the box")
                for c in active:
                    s3 = slack(P.rows[c], Q, qd)
                    if (c in nsig[1]) != (s3 == 0) or s3 < 0:
                        raise Degenerate("tight set mismatch")
                if slack(H, Q, qd) != 0:
                    raise AssertionError
            cand[nsig] = (Q, qd)
    newbad = {}
    for nsig, (Q, qd) in cand.items():
        if not is_good(Q, qd):
            newbad[nsig] = (Q, qd)
    out = dict(keep)
    for s, v in newbad.items():
        assert s not in out
        out[s] = v
    if stats is not None:
        stats.append(dict(name=name, cut=cut, kept=len(keep), crossings=len(cand), found_twice=both,
                          new_bad=len(newbad), total=len(out), edges=edges_seen))
    return out


def frac_point(N, den):
    return [Fraction(x, den) for x in N]
