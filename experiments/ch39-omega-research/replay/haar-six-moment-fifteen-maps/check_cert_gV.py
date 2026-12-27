"""exact verification of cert_gV.json: the twelve labels  old + {g, g i, g j, g k}.

Claim.  For every real quaternion g != 0 no real law on these twelve labels has the Haar sixth moments.  In particular none on the
ten labels old + {g, g v}, v in {i, j, k}.
F_g(q) = sum_m Phi_m(a,b,c,d) q^m, Phi_m integer polynomials of degree 6 in g.  Verified:
  (1) F_g(x conj(y)) = 0 for all 144 addresses, by full expansion (python-flint) and again on a grid with plain Python integers:
      a homogeneous polynomial of degree D in a, b, c, d that vanishes at all (1, b, c, d), 0 <= b, c, d <= D, is zero;
  (2) int F_g dHaar = C (|g|^6 - perm(|g|^2 R_g)), C > 0, by both methods.
The inequality perm R_g <= 1 with equality only for g in T, and the case g in T, are items (3) and (4) of check_cert.py.
Controls: a changed coefficient; the label set old + {g, i g, j g, k g} at g = 2+i+j+k, which carries a law.
Exit code 0 iff everything is as stated."""
import json
import sys
from math import factorial
from flint import fmpz_mpoly_ctx, Ordering

OK = True


def check(name, cond):
    global OK
    OK &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


V = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
SCALE = 15360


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
    c = [mul(mul(g, u), conj(g))[1:] for u in V[1:]]
    return sum((c[0][i] * c[1][j] * c[2][k] for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))), 0 * c[0][0])


def value(Ph, q, one=1):
    pw = []
    for x in q:
        l = [one]
        for _ in range(6):
            l.append(l[-1] * x)
        pw.append(l)
    s = 0 * one
    for m, p in Ph.items():
        s += p * (pw[0][m[0]] * pw[1][m[1]] * (pw[2][m[2]] * pw[3][m[3]]))
    return s


D = json.load(open('cert_gV.json'))
PHI = {tuple(e['m']): [(int(t[0]), tuple(t[1:])) for t in e['terms']] for e in D['phi']}
check(f'{len(PHI)} polynomials of degree 6 in g, {sum(map(len, PHI.values()))} terms, largest coefficient {max(abs(c) for l in PHI.values() for c, _ in l)}; '
      'every monomial has q0^2 as a factor',
      all(sum(e) == 6 for l in PHI.values() for _, e in l) and all(sum(m) == 6 and m[0] >= 2 for m in PHI))
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), Ordering.lex)
G = CTX.gens()
ONEP = CTX.constant(1)
Ph = {m: CTX.from_dict({e: c for c, e in l}) for m, l in PHI.items()}
lift = lambda q: tuple(x * ONEP for x in q)


def nonzero(Ph, labels):
    return [(i, j) for i, x in enumerate(labels) for j, y in enumerate(labels) if value(Ph, mul(x, conj(y)), ONEP) != 0]


LAB = [lift(o) for o in OLD] + [mul(G, v) for v in V]
check('F_g = 0 on all 144 addresses of old + g V, as polynomials in a, b, c, d', not nonzero(Ph, LAB))
N = G[0]**2 + G[1]**2 + G[2]**2 + G[3]**2
I = sum((p * haar(m) for m, p in Ph.items()), CTX.constant(0))
q, r = divmod(I, N**3 - perm_rot(G))
C = int(q.leading_coefficient()) if q != 0 and q.is_constant() else 0
check(f'int F_g = ({C}/{SCALE}) (|g|^6 - perm(|g|^2 R_g))', r == 0 and C > 0)


def grid(phi, stop=False):
    """plain integers, all (1, b, c, d) with 0 <= b, c, d <= 18 = 6 + 12"""
    bad = wrong = pts = 0
    ms = sorted(phi)
    for b in range(19):
        for c in range(19):
            for d in range(19):
                g = (1, b, c, d)
                val = {m: sum(co * b**e[1] * c**e[2] * d**e[3] for co, e in phi[m]) for m in ms}
                lab = OLD + [mul(g, v) for v in V]
                pts += 1
                for z in {mul(x, conj(y)) for x in lab for y in lab}:
                    if value(val, z):
                        bad += 1
                        if stop:
                            return bad, wrong, pts
                n = 1 + b*b + c*c + d*d
                wrong += sum(v * haar(m) for m, v in val.items()) != C * (n**3 - perm_rot(g))
    return bad, wrong, pts


bad, wrong, pts = grid(PHI)
check(f'grid of {pts} points with plain integers: nonzero values {bad}, wrong integrals {wrong}', (bad, wrong, pts) == (0, 0, 19**3))
print('controls (each must be refused):')
bent = dict(PHI)
k = sorted(bent)[4]
bent[k] = [(bent[k][0][0] + 1, bent[k][0][1])] + bent[k][1:]
check('control: one coefficient changed by 1: nonzero by expansion and on the grid',
      nonzero({m: CTX.from_dict({e: c for c, e in l}) for m, l in bent.items()}, LAB) and grid(bent, True)[0] > 0)
g0 = (2, 1, 1, 1)
num = {m: sum(co * g0[0]**e[0] * g0[1]**e[1] * g0[2]**e[2] * g0[3]**e[3] for co, e in l) for m, l in PHI.items()}
lab = OLD + [mul(v, g0) for v in V]
check('control: g = 2+i+j+k: the integral is positive and F_g is nonzero on some address of old + V g',
      sum(v * haar(m) for m, v in num.items()) > 0 and any(value(num, mul(x, conj(y))) for x in lab for y in lab))
print('RESULT:', 'as stated' if OK else 'FAILED')
sys.exit(0 if OK else 1)
