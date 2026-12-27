"""second verification of cert_I.json and cert_II.json with a different arithmetic and a different argument.

No computer algebra package: plain Python integers only.  A homogeneous polynomial of degree D in a, b, c, d that vanishes at all
points (1, b, c, d) with b, c, d in {0, ..., D} is zero (in the chart a = 1 its degree in each variable is at most D).
For the two representatives  I: h = i g i^-1  and  II: h = i g i^-1 j  (the other seven maps are conjugate, see check_cert.py)
  * F_g(x conj(y)) is homogeneous in g of degree at most 2K + 12: tested on the full grid of (2K+13)^3 points, for all 100 addresses;
  * SCALE * int F_g - C |g|^(2K-6) (|g|^6 - perm(|g|^2 R_g)) is homogeneous of degree 2K: tested on the same grid.
Control: the same test with one coefficient of the certificate changed must find a nonzero value.
Exit code 0 iff everything is as stated."""
import json
import sys
import time
from math import factorial

T0 = time.time()
CONST = {'I': 3225678685478254560, 'II': 4308480}
SCALE = 15360


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


I, J = (0, 1, 0, 0), (0, 0, 1, 0)
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]


def partner(typ, g):
    h = mul(mul(I, g), conj(I))
    return h if typ == 'I' else mul(h, J)


def haar(m):
    if any(x % 2 for x in m):
        return 0
    num, den = SCALE, 64 * 24
    for x in m:
        num *= factorial(x)
        den *= factorial(x // 2)
    assert num % den == 0
    return num // den


def perm_rot(g):
    cols = [mul(mul(g, u), conj(g))[1:] for u in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    s = 0
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        s += cols[0][i] * cols[1][j] * cols[2][k]
    return s


def load(typ):
    d = json.load(open(f'cert_{typ}.json'))
    return d['K'], {tuple(e['m']): [(int(t[0]), *t[1:]) for t in e['terms']] for e in d['phi']}


def run(typ, K, phi, first_only=False):
    """number of grid points with a nonzero value on some address, number with a wrong integral, number of points"""
    D = 2 * K + 12
    pw = [[x**e for e in range(2 * K + 1)] for x in range(D + 1)]
    ms = sorted(phi)
    hm = [haar(m) for m in ms]
    assert all(sum(t[1:]) == 2 * K for l in phi.values() for t in l) and all(sum(m) == 6 for m in ms)
    # monomials in the chart a = 1, collected by the exponents of (b, c), then by the exponent of d
    by = [{} for _ in ms]
    for n, m in enumerate(ms):
        for c, ea, eb, ec, ed in phi[m]:
            by[n].setdefault((eb, ec), []).append((ed, c))
    bad = wrong = pts = 0
    for b in range(D + 1):
        for c in range(D + 1):
            lines = []
            for l in by:
                poly = [0] * (2 * K + 1)
                for (eb, ec), v in l.items():
                    f = pw[b][eb] * pw[c][ec]
                    if f:
                        for ed, co in v:
                            poly[ed] += co * f
                lines.append([(e, x) for e, x in enumerate(poly) if x])
            for d in range(D + 1):
                pd = pw[d]
                val = [sum(x * pd[e] for e, x in l) for l in lines]
                g = (1, b, c, d)
                h = partner(typ, g)
                lab = OLD + [g, h]
                pts += 1
                seen = {}
                for x in lab:
                    for y in lab:
                        q = mul(x, conj(y))
                        if q in seen:
                            continue
                        seen[q] = 1
                        p0, p1, p2, p3 = [(1, z, z*z, z**3, z**4, z**5, z**6) for z in q]
                        s = 0
                        for v, m in zip(val, ms):
                            s += v * p0[m[0]] * p1[m[1]] * p2[m[2]] * p3[m[3]]
                        if s:
                            bad += 1
                            if first_only:
                                return bad, wrong, pts
                N = 1 + b*b + c*c + d*d
                if sum(v * w for v, w in zip(val, hm)) != CONST[typ] * N**(K - 3) * (N**3 - perm_rot(g)):
                    wrong += 1
    return bad, wrong, pts


ok = True
for typ in ('II', 'I'):
    K, phi = load(typ)
    m0 = sorted(phi)[5]
    bent = dict(phi)
    bent[m0] = [(bent[m0][0][0] + 1, *bent[m0][0][1:])] + bent[m0][1:]
    b2, _, p2 = run(typ, K, bent, True)
    print(f'type {typ}: control, one coefficient changed by 1: nonzero value found after {p2} points:', 'PASS' if b2 else 'FAIL', flush=True)
    bad, wrong, pts = run(typ, K, phi)
    good = bad == 0 and wrong == 0 and pts == (2 * K + 13)**3
    ok &= good and b2 > 0
    print(f'type {typ}: grid of {pts} points, all addresses: nonzero values {bad}, wrong integrals {wrong}:', 'PASS' if good else 'FAIL', flush=True)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
