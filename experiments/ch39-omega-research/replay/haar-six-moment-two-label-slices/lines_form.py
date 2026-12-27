"""Check, added at archiving, of the explicit form of the two-dimensional spaces Y_s (sixteen lines (R + R s) w) and of the
Haar pairing 192 <A, A'> = 2 (e.e') (p.p').  Exact, sympy polynomials and the sixth moments of the 3-sphere."""
import itertools, sys
import sympy as sp
x = sp.symbols('x0:4')
p = sp.symbols('p1:4'); pp = sp.symbols('r1:4')
X, Y = sp.symbols('X Y')

def haar(poly):
    """192 times the average over the unit 3-sphere of a sextic form."""
    tot = 0
    for mon, c in sp.Poly(sp.expand(poly), *x).terms():
        if any(m % 2 for m in mon):
            continue
        s = sorted(mon, reverse=True)
        val = {(6, 0, 0, 0): 15, (4, 2, 0, 0): 3, (2, 2, 2, 0): 1}[tuple(s)]
        tot += c * val
    return sp.expand(tot)

def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)

def form(e, q):
    lin = sum(q[m] * e[m] * x[m + 1] for m in range(3))
    quad = x[0]**2 + sum(e[m] * e[n] * x[m + 1] * x[n + 1] for m in range(3) for n in range(m + 1, 3))
    return sp.expand(lin * quad)

ok = True
signs = [e for e in itertools.product((1, -1), repeat=3)]
Vq = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
for e in signs:
    A = form(e, p).subs(p[2], -p[0] - p[1])
    for w in Vq:
        pt = qmul((X, Y * e[0], Y * e[1], Y * e[2]), w)
        ok &= sp.expand(A.subs(dict(zip(x, pt)), simultaneous=True)) == 0
    # odd under conjugation: total degree in x1,x2,x3 is odd
    ok &= all(sum(m[1:]) % 2 == 1 for m, c in sp.Poly(A, *x).terms())
print("the forms vanish identically on the four lines L_s V, for all 8 sign vectors:", ok)
n = 0
for e in signs:
    for f in signs:
        lhs = haar(form(e, p) * form(f, pp))
        lhs = lhs.subs({p[2]: -p[0] - p[1], pp[2]: -pp[0] - pp[1]})
        rhs = 2 * sum(a * b for a, b in zip(e, f)) * (p[0]*pp[0] + p[1]*pp[1] + (p[0] + p[1]) * (pp[0] + pp[1]))
        good = sp.expand(lhs - rhs) == 0
        ok &= good; n += 1
        ok &= sum(a * b for a, b in zip(e, f)) != 0
print("192 <A,A'> = 2 (e.e')(p.p') on all", n, "pairs of sign vectors, and e.e' is never zero:", ok)
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
