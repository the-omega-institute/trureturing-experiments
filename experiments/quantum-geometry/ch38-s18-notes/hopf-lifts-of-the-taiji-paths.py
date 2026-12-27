"""Checks for hopf-lifts-of-the-taiji-paths.md in double precision.

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/hopf-lifts-of-the-taiji-paths.py
"""

from cmath import exp as cexp
from math import acos, atan2, cos, degrees, pi, sin, sqrt

from notes_common import SIGNS, check, close, conj, dot, finish, qmul, simpson

alpha = pi/2*(1 - 1/sqrt(2))


def outer(t):
    z = cexp(1j*pi*(1 - t))
    return z, -1j*pi*z


def spath(t):
    if t <= 0.5:
        e = cexp(1j*pi*(1 - 2*t))
        return (e - 1)/2, -1j*pi*e
    e = cexp(1j*pi*(2*t - 2))  # lower arc from 0 to 1
    return (1 + e)/2, 1j*pi*e


def phase(path, a, b):
    """exponent -int A of the horizontal lift between times a and b."""
    return -simpson(lambda t: (path(t)[0].conjugate()*path(t)[1]).imag/(1 + abs(path(t)[0])**2), a, b)


close("outer phase at half way", phase(outer, 0, 0.5), pi/4)
close("outer phase at the end", phase(outer, 0, 1), pi/2)
close("S phase at half way", phase(spath, 0, 0.5), alpha)
close("S phase over the second half", phase(spath, 0.5, 1), -alpha)


def lift(z, ph):
    n = sqrt(1 + abs(z)**2)
    return qmul((1/n, 0, z.real/n, -z.imag/n), (cos(ph), sin(ph), 0, 0))


r2 = 1/sqrt(2)
O = [lift(-1 + 0j, 0), lift(1j, pi/4), lift(1 + 0j, pi/2)]
Sq = [lift(-1 + 0j, 0), lift(0j, alpha), lift(1 + 0j, 0)]
want_o = [(r2, 0, -r2, 0), (.5, .5, -.5, -.5), (0, r2, 0, -r2)]
want_s = [(r2, 0, -r2, 0), (cos(alpha), sin(alpha), 0, 0), (r2, 0, r2, 0)]
check("closed forms of the six lifts",
      all(abs(x - y) < 1e-14 for p, q in zip(O + Sq, want_o + want_s) for x, y in zip(p, q)))


def principal(x, y):
    return 2*acos(min(1, abs(dot(x, y))))


bo, bs = principal(O[0], O[1]), principal(Sq[0], Sq[1])
close("outer angle in degrees", degrees(bo), 90)
close("S angle in degrees", degrees(bs), 101.370352, 1e-6)
close("S angle closed form", cos(bs), (cos(2*alpha) - 1)/2)
eps = (bs - bo)/4
close("two-report threshold in degrees", degrees(eps), 2.842588, 1e-6)


def unit(v):
    n = sqrt(dot(v, v))
    return tuple(x/n for x in v)


def turn(axis, ang):
    return (cos(ang/2),) + tuple(sin(ang/2)*x for x in axis)


# Proposition 1: search the eight right trigrams for phases giving a common axis, then build common reports.
s = sin(alpha)
target = (-1/sqrt(1 + s*s), s/sqrt(1 + s*s), 0)
found = {}
for name, q in (("outer", O), ("S", Sq)):
    rel = qmul(conj(q[0]), q[1])
    for sg in SIGNS:
        b = (.5,) + tuple(x/2 for x in sg)
        # wanted axis before the gate, then the phase that turns the relative axis onto it
        pre = qmul(qmul(conj(b), (0,) + target), b)[1:]
        ax = unit(rel[1:])
        if abs(pre[0] - ax[0]) > 1e-12:
            continue
        ang = atan2(pre[2], pre[1]) - atan2(ax[2], ax[1])
        r = qmul(turn((1, 0, 0), -ang), conj(b))  # right factor exp(i phi) conj(b), phi = -ang/2
        frames = [qmul(x, r) for x in q]
        g = qmul(turn(target, 0 if name == "outer" else -2*eps), conj(frames[0]))
        found[name] = [qmul(g, x) for x in frames]
        break
check("a trigram exists for each path", len(found) == 2)
reports = [turn(target, -eps), turn(target, bo + eps)]
for name in found:
    for k in (0, 1):
        close("common report %d within the threshold, %s" % (k, name), principal(found[name][k], reports[k]), eps, 1e-9)

# Proposition 2.
c = cos(alpha)
lo, hi = 0.0, alpha
for _ in range(80):
    mid = (lo + hi)/2
    lo, hi = (mid, hi) if cos(alpha - mid) < (1 + cos(mid))/2 else (lo, mid)
tau = lo
close("tangent form of tau", sin(tau/2)/cos(tau/2), (1 - c)/(s + sqrt(1 - c)))
eta = alpha - tau
close("three-report threshold in degrees", degrees(eta), 10.909103, 1e-6)
check("eta < alpha/2 < pi/8 and end angle below pi/3", eta < alpha/2 < pi/8 and acos(c/sqrt(2)) < pi/3)
m0 = O[1]
n0 = tuple((x - y)/sqrt(2) for x, y in zip(O[2], O[0]))
check("conj(m0) n0 = -k", all(abs(x - y) < 1e-14 for x, y in zip(qmul(conj(m0), n0), (0, 0, 0, -1))))
aim = qmul((cos(tau), -sin(tau), 0, 0), (0, 0, 1, 0))
# -k exp(2 i phi) = -k cos(2 phi) - j sin(2 phi)
phi = atan2(-aim[2], -aim[3])/2
ph = (cos(phi), sin(phi), 0, 0)
left = qmul((cos(tau), sin(tau), 0, 0), conj(qmul(m0, ph)))
moved = [qmul(qmul(left, x), ph) for x in O]
for sg in SIGNS:
    b = (.5,) + tuple(x/2 for x in sg)
    ok = True
    for x, y in zip(moved, Sq):
        x, y = qmul(qmul(b, x), conj(b)), qmul(qmul(b, y), conj(b))
        if dot(x, y) < 0:
            y = tuple(-v for v in y)
        mid = unit(tuple(v + w for v, w in zip(x, y)))
        ok = ok and abs(principal(mid, x) - eta) < 1e-9 and abs(principal(mid, y) - eta) < 1e-9
    check("three common reports with gate %s on both sides" % (sg,), ok)
# A coarse search over calibrations finds nothing better than eta.
best = 9
N = 12
for i in range(N + 1):
    for j in range(N):
        for k in range(N):
            for u in range(2*N):
                th, p1, p2, om = pi/2*i/N, pi*j/N, 2*pi*k/N, pi*u/N
                m = (cos(th), sin(th)*cos(p1), sin(th)*sin(p1)*cos(p2), sin(th)*sin(p1)*sin(p2))
                n = qmul(m, (0, 0, cos(om), sin(om)))
                oo = [tuple((x - y)*r2 for x, y in zip(m, n)), m, tuple((x + y)*r2 for x, y in zip(m, n))]
                best = min(best, max(principal(x, y)/2 for x, y in zip(oo, Sq)))
check("grid search: best %.6f >= eta = %.6f" % (best, eta), best >= eta - 1e-12)

# Proposition 3.


def Phi(d):
    """int over boundary of the translated region of A: S path minus outer path."""
    def f(path):
        return lambda t: ((path(t)[0] + d).conjugate()*path(t)[1]).imag/(1 + abs(path(t)[0] + d)**2)
    return simpson(f(spath), 0, .5, 400) + simpson(f(spath), .5, 1, 400) - simpson(f(outer), 0, 1, 400)


close("Phi(0)", Phi(0), pi/2, 1e-9)
h = 1e-4
close("dPhi/da", (Phi(h) - Phi(-h))/(2*h), -pi/(2*sqrt(2)), 1e-6)
close("dPhi/db", (Phi(1j*h) - Phi(-1j*h))/(2*h), -1, 1e-6)
sc = sqrt(1 + pi*pi/8)
rad = sc/(8*sqrt(2)*pi)
close("radius", rad, 0.04204919, 1e-8)
check("Hessian eigenvalue bound on a grid", all(abs(5*t - 1) <= (1 + t)**4 for t in (k/1000 for k in range(20000))))
pts = [rad*r*cexp(2j*pi*k/8) for r in (.5, 1) for k in range(8)] + [0]
G = [(Phi(d), Phi(-1j*d)) for d in pts]
rat = [sqrt((G[i][0] - G[j][0])**2 + (G[i][1] - G[j][1])**2)/abs(pts[i] - pts[j])/sc
       for i in range(len(pts)) for j in range(i)]
check("ratios lie in [1/2, 3/2]: %.4f .. %.4f" % (min(rat), max(rat)), .5 <= min(rat) and max(rat) <= 1.5)
finish()
