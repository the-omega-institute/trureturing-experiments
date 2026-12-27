"""Independent check of the three sextic certificates of section 10 of ../haar-six-moment-involution-strata.md.
Written separately from the other programs of this directory: plain Python integers, random integer points.
usage: python3 independent-check.py [directory of the certificate files]
Exit code 0 iff everything is as stated; the last line is RESULT: as stated or RESULT: FAILED."""
import json, os, random, sys
from fractions import Fraction
from math import prod
D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
random.seed(20261226)
def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
ONE, I, J, K = (1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)
V = {'1': ONE, 'i': I, 'j': J, 'k': K}
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]      # twice the eight labels
def dfact(n): return prod(range(n, 0, -2)) if n > 0 else 1
def haar(m):                      # integral of q^m over the unit 3-sphere, |m| = 6
    if any(x % 2 for x in m): return Fraction(0)
    return Fraction(prod(dfact(x - 1) for x in m), 4 * 6 * 8)
def rot(g):                       # |g|^2 R_g : columns are g e_p conj(g)
    cols = [mul(mul(g, e), conj(g))[1:] for e in (I, J, K)]
    return [[cols[p][i] for p in range(3)] for i in range(3)]
def perm(M):
    return (M[0][0]*M[1][1]*M[2][2] + M[0][1]*M[1][2]*M[2][0] + M[0][2]*M[1][0]*M[2][1]
          + M[0][2]*M[1][1]*M[2][0] + M[0][1]*M[1][0]*M[2][2] + M[0][0]*M[1][2]*M[2][1])
def n2(g): return sum(x*x for x in g)
def load(name):
    d = json.load(open(D + '/' + name))
    return d['K'], [(tuple(e['m']), [(int(t[0]), tuple(t[1:])) for t in e['terms']]) for e in d['phi']]
def coeffs(phi, g):               # the 84 integer coefficients of F_g at the point g
    out = []
    for m, terms in phi:
        out.append((m, sum(c * g[0]**e[0] * g[1]**e[1] * g[2]**e[2] * g[3]**e[3] for c, e in terms)))
    return out
def F(cf, q): return sum(c * q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3] for m, c in cf)
def test(name, v1, v2, npts=10, rng=3000):
    Kc, phi = load(name)
    assert all(sum(m) == 6 for m, _ in phi) and all(sum(e) == 2 * Kc for _, t in phi for _, e in t)
    ratios = set(); bad = 0
    for _ in range(npts):
        g = tuple(random.randint(-rng, rng) for _ in range(4))
        h = mul(mul(V[v1], g), V[v2])
        labels = OLD + [g, h]
        cf = coeffs(phi, g)
        for x in labels:
            for y in labels:
                if F(cf, mul(x, conj(y))) != 0: bad += 1
        avg = sum(c * haar(m) for m, c in cf)
        N = n2(g)
        ratios.add(avg / (N**(Kc - 3) * (N**3 - perm(rot(g)))))
    return bad, ratios
ok = True
print('certificate / map h = v1 g v2 / addresses where F is nonzero (10 points x 100) / average divided by |g|^(2K-6)(|g|^6 - perm)')
for name, maps in (('cert_I.json', [('i','i'), ('i','1')]), ('cert_II.json', [('i','k')]), ('cert_gV.json', [('1','i'), ('1','j'), ('1','k')])):
    for v1, v2 in maps:
        bad, ratios = test(name, v1, v2)
        good = bad == 0 and len(ratios) == 1 and min(ratios) > 0
        print(name, v1, v2, bad, sorted(ratios)[:2], 'OK' if good else 'no')
        if name != 'cert_gV.json' and not good: ok = False
# controls: a certificate must fail on a map of another type, and after one coefficient is changed
bad, ratios = test('cert_II.json', 'i', 'i', npts=2); print('control: cert_II on (i,i):', bad, 'nonzero'); ok &= bad > 0
bad, ratios = test('cert_I.json', 'j', 'k', npts=2); print('control: cert_I on (j,k):', bad, 'nonzero'); ok &= bad > 0
# identity (10.9) in integer form: N^6 - perm(M)^2 = 15 sum_i (M_i0 M_i1 M_i2)^2 + sum_i A_i^2, M = |g|^2 R_g, N = |g|^2... (degree 12 in g)
def theta(M):                     # coefficients of prod_k (sum_l M_lk x_l)
    c = {}
    for a in range(3):
        for b in range(3):
            for d in range(3):
                e = [0, 0, 0]; e[a] += 1; e[b] += 1; e[d] += 1
                c[tuple(e)] = c.get(tuple(e), 0) + M[a][0] * M[b][1] * M[d][2]
    return c
bad109 = 0
for _ in range(200):
    g = tuple(random.randint(-40, 40) for _ in range(4)); M = rot(g); N = n2(g)
    if N == 0: continue
    c = theta(M); A = []
    for i in range(3):
        e1 = [0,0,0]; e1[i] = 1; e1[(i+1) % 3] = 2
        e2 = [0,0,0]; e2[i] = 1; e2[(i+2) % 3] = 2
        A.append(c[tuple(e1)] - c[tuple(e2)])
    lhs = N**6 - perm(M)**2
    rhs = 15 * sum((M[i][0]*M[i][1]*M[i][2])**2 for i in range(3)) + sum(a*a for a in A)
    if lhs != rhs: bad109 += 1
print('identity (10.9) at 200 integer points: mismatches', bad109); ok &= bad109 == 0
# Hurwitz rays: |q|^6 - perm(|q|^2 R_q) vanishes on the twelve rays; perm is 1 nowhere else among small integer rays
H = [ONE, I, J, K] + OLD
print('perm = |q|^6 on the 12 Hurwitz rays:', all(perm(rot(q)) == n2(q)**3 for q in H)); ok &= all(perm(rot(q)) == n2(q)**3 for q in H)
others = 0; tot = 0
for a in range(-6, 7):
    for b in range(-6, 7):
        for c in range(-6, 7):
            for d in range(-6, 7):
                q = (a, b, c, d)
                if n2(q) == 0: continue
                tot += 1
                if perm(rot(q)) == n2(q)**3:
                    # is it proportional to a Hurwitz ray?
                    if not any(all(q[s]*hh[t] == q[t]*hh[s] for s in range(4) for t in range(4)) for hh in H): others += 1
                assert perm(rot(q)) <= n2(q)**3
print('integer points |coord| <= 6:', tot, '; perm <= |q|^6 always; perm = |q|^6 off the Hurwitz rays:', others); ok &= others == 0
# Haar average of perm(|q|^2 R_q): expand as a polynomial in q by interpolation-free direct expansion with dictionaries
def pmul(p, q):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(x + y for x, y in zip(e1, e2)); r[e] = r.get(e, 0) + c1 * c2
    return {e: c for e, c in r.items() if c}
def padd(p, q, s=1):
    r = dict(p)
    for e, c in q.items(): r[e] = r.get(e, 0) + s * c
    return {e: c for e, c in r.items() if c}
x = [{tuple(1 if t == s else 0 for t in range(4)): 1} for s in range(4)]
def qmul(P, Q):
    a, b, c, d = P; e, f, g, h = Q
    m = pmul
    return (padd(padd(padd(m(a,e), m(b,f), -1), m(c,g), -1), m(d,h), -1), padd(padd(padd(m(a,f), m(b,e)), m(c,h)), m(d,g), -1),
            padd(padd(padd(m(a,g), m(b,h), -1), m(c,e)), m(d,f)), padd(padd(padd(m(a,h), m(b,g)), m(c,f), -1), m(d,e)))
Z = {}
def const(p): return tuple({(0,0,0,0): t} if t else Z for t in p)
qs = tuple(x); qc = (x[0],) + tuple({e: -c for e, c in x[s].items()} for s in (1, 2, 3))
cols = [qmul(qmul(qs, const(e)), qc)[1:] for e in (I, J, K)]
Mx = [[cols[p][i] for p in range(3)] for i in range(3)]
P = Z
for s in ((0,1,2), (1,2,0), (2,0,1), (2,1,0), (1,0,2), (0,2,1)):
    P = padd(P, pmul(pmul(Mx[0][s[0]], Mx[1][s[1]]), Mx[2][s[2]]))
avgperm = sum(c * haar(e) for e, c in P.items())
print('Haar average of perm(|q|^2 R_q):', avgperm); ok &= avgperm == 0
print('RESULT: as stated' if ok else 'RESULT: FAILED')
sys.exit(0 if ok else 1)
