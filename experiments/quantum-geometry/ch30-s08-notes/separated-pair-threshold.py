#!/usr/bin/env python3
"""Noise needed to confuse two separated heights just below the four-prime threshold.

Needs python-flint 0.9.0 (ball arithmetic).  See separated-pair-threshold.md.
"""
from itertools import permutations
from flint import arb, arb_series, ctx

ctx.prec = 224
ctx.cap = 6
checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def near(x, text):
    """The ball x begins with the decimals in text (also for negative numbers)."""
    if text[0] == "-":
        return near(-x, text[1:])
    unit = arb(10)**(-len(text.split(".")[1]))
    return arb(text) <= x and x < arb(text)+unit


def hull(a, b):
    return (a+b)/2+arb(0, (b-a)/2)


P = (2, 3, 5, 7)
L = {p: arb(p).log() for p in P}
h = {p: arb.pi()/(2*L[p]) for p in P}
C0 = arb(1000)
M = 1239*h[7]
x, y = M-h[5], M+h[5]
r0 = y-C0
EPS = arb(10)**-5
ETA = arb(1)/2**18
SHORT = arb(1)/1024


def block(p, g):
    t = 2*L[p]*g
    s, c = abs(t.sin()), t.cos()
    return 15*s/(34+16*c), 15*s/(34-16*c)


def speed(p, g):
    c = (2*L[p]*g).cos()
    return [30*L[p]*abs(34*c+16*s)/(34+16*s*c)**2 for s in (1, -1)]


check("r_0 = 1.133500394459...", near(r0, "1.133500394459"))
aliases = []
for p, q in permutations(P, 2):
    for k in range(1, 4):
        for j in range(400, 1300):
            need = k*h[p]+abs(j*h[q]-C0)
            if not need > r0:
                aliases.append((p, q, j, k))
check("the closed window of half-width r_0 has one exact separated pair, x and y",
      aliases == [(5, 7, 1239, 1)])

# ---- boxes in [998.8,1001.2]^2, bisected in turn
memo = {}


def cell(i, l):
    if (i, l) not in memo:
        a = C0-arb(6)/5+arb(12*i)/(5*2**l)
        b = C0-arb(6)/5+arb(12*(i+1))/(5*2**l)
        memo[i, l] = a, b, {p: block(p, hull(a, b)) for p in P}
    return memo[i, l]


def far(u, v):
    return sum(any(abs(s-t) > 2*EPS for s, t in zip(u[p], v[p])) for p in P) >= 3


def cover(dmin, dmax, local):
    """Boxes that may contain g<z in the critical window, dmin <= z-g <= dmax,
    whose second smallest block difference may be <= 2*EPS."""
    todo, nodes, left = [(0, 0, 0, 0)], 0, 0
    while todo:
        i, l, j, m = todo.pop()
        nodes += 1
        a, b, F = cell(i, l)
        c, d, G = cell(j, m)
        if (a > C0+r0 or b < C0-r0 or c > C0+r0 or d < C0-r0 or d-a < dmin
                or (dmax is not None and c-b > dmax)):
            continue
        if local and a > x-local and b < x+local and c > y-local and d < y+local:
            left += 1
            continue
        if far(F, G):
            continue
        assert max(l, m) < 30
        if l <= m:
            todo += [(2*i, l+1, j, m), (2*i+1, l+1, j, m)]
        else:
            todo += [(i, l, 2*j, m+1), (i, l, 2*j+1, m+1)]
    return nodes, left


RAD = arb(1)/512
n, left = cover(h[5], None, RAD)
check(f"{n} boxes: heights at least h_5 apart need noise above 1e-5, except near (x,y)", left > 0)
X, Y = x+arb(0, RAD), y+arb(0, RAD)
check("near (x,y) the blocks of 2 and 3 differ by more than 2e-5",
      all(any(abs(s-t) > 2*EPS for s, t in zip(block(p, X), block(p, Y))) for p in (2, 3)))


# ---- the two dominant coordinates, oriented to increase
def phi(p, g):
    return -block(p, g)[0 if p == 5 else 1]


def dphi(p, g):
    t = 2*L[p]*g
    s = 16 if p == 5 else -16
    assert t.sin() > 0 or t.sin() < 0
    sg = 1 if t.sin() > 0 else -1
    return -30*L[p]*sg*(34*t.cos()+s)/(34+s*t.cos())**2


s5, s7 = dphi(5, X), dphi(7, X)
check("on x +- 1/512: phi_7' > phi_5' > 0 and phi_7' > 1", s7 > s5 and s5 > 0 and s7 > 1)
check("on x +- 1/512 the other coordinate of each block has a smaller derivative",
      speed(5, X)[1] < s5 and speed(7, X)[0] < s7)


def solve(f, lo, hi, steps=170):
    """Zero of f, whose derivative exceeds 1 on [lo,hi], enclosed by bisection."""
    assert f(lo) < 0 and f(hi) > 0
    for _ in range(steps):
        m = (lo+hi)/2
        v = f(m)
        if v < 0:
            lo = m
        elif v > 0:
            hi = m
        else:                       # sign undecided: |zero - m| <= |f(m)|
            return m+arb(0, abs(v).upper())
    return hull(lo, hi)


def balance(eta, steps=170):
    f5, f7 = phi(5, x-eta), phi(7, x+eta)
    u = solve(lambda u: phi(5, x+u)+phi(7, x+u)-f5-f7, -eta, eta, steps)
    return u, (phi(5, x+u)-f5)/2


def series(p):
    t = 2*L[p]*arb_series([x, 1])
    sg = 1 if t[0].sin() > 0 else -1
    return -15*sg*t.sin()/(34+(16 if p == 5 else -16)*t.cos())


a, b = series(5), series(7)
T = a[1]+b[1]
k = (b[1]-a[1])/T
v = (1-k*k)*(a[2]+b[2])/T
w = ((1-k**3)*b[3]-(1+k**3)*a[3]-2*k*v*(a[2]+b[2]))/T
c1 = a[1]*(1+k)/2
c2 = (a[1]*v+a[2]*(k*k-1))/2
c3 = (a[1]*w+2*a[2]*k*v+a[3]*(1+k**3))/2
check(f"linear coefficient 0.56444949... ({c1.str(20)})", near(c1, "0.56444949") and (c1-a[1]*b[1]/T).contains(0))
check(f"quadratic coefficient 1.44858987... ({c2.str(20)})", near(c2, "1.44858987"))
check(f"cubic coefficient -1.25758502... ({c3.str(20)})", near(c3, "-1.25758502"))
for e in (16, 22, 28):
    eta = arb(1)/2**e
    _, E = balance(eta)
    q = (E-c1*eta-c2*eta**2)/eta**3
    check(f"direct solution at eta = 2^-{e}: cubic quotient {q.str(10)}", abs(q-c3) < 300*eta)

# ---- beyond the first threshold, eta = 2^-18
u0, E = balance(ETA)
check(f"E(2^-18) = 2.1532250...e-6 ({E.str(18)}) < 1e-5", near(E*10**6, "2.1532250") and E < EPS)
Hh = (phi(7, x+ETA)-phi(7, x-ETA))/2
check(f"the error reaches h_5 at 5.3488447...e-6 ({Hh.str(18)}) < 1e-5", near(Hh*10**6, "5.3488447") and Hh < EPS)
check("g_* stays within 1/1024 of x for all eta <= 2^-18, eps <= 1e-5, inside the window",
      phi(7, x)-2*EPS > phi(7, x-RAD/2) and phi(7, x+ETA) < phi(7, x+RAD/2) and x-RAD/2 > C0-r0+ETA)


def error(eta, eps):
    target = phi(7, x+eta)-2*eps
    g = solve(lambda u: phi(7, x+u)-target, -RAD/2, RAD/2)
    # both blocks must fit, checked on the original readings
    for p in (5, 7):
        assert not any(abs(s-t) > 2*eps for s, t in zip(block(p, x+g), block(p, y-eta)))
    return (y-eta-x-g)/2


r1, r2, r3 = error(ETA, E), error(ETA, Hh), error(ETA, EPS)
check(f"errors at E, at the second value and at 1e-5: {r1.str(12)}, {r2.str(12)}, {r3.str(12)}",
      r1 < h[5] and (r2-h[5]).contains(0) and r3 > h[5] and near(h[5], "0.97599063"))

# ---- below the threshold: error at most 3 eps
n, left = cover(SHORT, h[5], None)
check(f"{n} boxes: heights between 1/1024 and h_5 apart need noise above 1e-5", left == 0)
N = 4096
for j in range(N):
    lo, hi = C0-r0+2*r0*j/N, C0-r0+2*r0*(j+1)/N
    slab = hull(lo, hi+SHORT)
    good = 0
    for p in P:
        s = (2*L[p]*slab).sin()
        if (s > 0 or s < 0) and any(q > arb(1)/3 for q in speed(p, slab)):
            good += 1
    assert good >= 3
    assert sum(any(q > arb(2)/5 for q in speed(p, hull(lo, hi))) for p in P) >= 3
check(f"{N} slabs: three blocks have a coordinate of slope above 1/3 of fixed sign along every short chord", True)
check("on the same cells at least three speeds exceed 2/5", True)
folds = {}
for p in P:
    a0, b0 = int(((C0-r0)/h[p]).ceil().unique_fmpz()), int(((C0+r0)/h[p]).floor().unique_fmpz())
    for j in range(a0, b0+1):
        g = j*h[p]
        assert C0-r0+ETA < g and g < C0+r0-ETA
        vals = []
        for q in P:
            if q != p:
                s, t = speed(q, g)
                vals.append(s if s > t else t)
                assert s > t or t > s
        folds[p, j] = min(vals, key=lambda z: float(z.mid()))
        assert all(folds[p, j] <= z or (folds[p, j]-z).contains(0) for z in vals)
low = folds[5, 1025]
check("eight folds in the window; number 1025 of prime 5 gives the least speed",
      len(folds) == 8 and all(low < z for f, z in folds.items() if f != (5, 1025)) and low < arb(2)/5)
check(f"limit of error over noise: 2.96365061... ({(1/low).str(20)})", near(1/low, "2.96365061"))
print(f"PASS {checks} checks")
