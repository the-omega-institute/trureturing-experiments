"""Checks for equal-length-taiji-paths.md: exact rational data and double-precision quadrature.

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/equal-length-taiji-paths.py
"""

from fractions import Fraction as F
from math import asin, atan2, cos, exp, hypot, pi, sin, sqrt

from notes_common import check, close, finish, simpson

# Section 0: positions with D = 1; sigma in [0, 1] is normalised arclength.


def outer(t):
    return (0.5*(1 - cos(pi*t)), 0.5*sin(pi*t))


def spath(t):
    return ((1 - cos(2*pi*t))/4, sin(2*pi*t)/4) if t <= 0.5 else ((3 + cos(2*pi*t))/4, sin(2*pi*t)/4)


# Section 1.
c = 2/pi


def reading(theta, s):
    x, y = spath(0.5 + 2*s/pi)
    return cos(theta)*(x - 0.5) - sin(theta)*y


def tangent(s):
    a = 4*abs(s)
    return (sin(a), -cos(a))


worst = 9
for lo, hi in ((0.2, 0.9), (0.5, 0.6), (0.0, 1.5), (0.7, 1.2)):
    mu = min(sin(lo), c*cos(hi))
    grid = [-pi/4 + pi/2*k/40 for k in range(41)]
    for th in (lo, (lo + hi)/2, hi):
        for tp in (lo, (lo + hi)/2, hi):
            for s in grid:
                for sp in grid:
                    if s != sp:
                        a, b = tangent(s), tangent(sp)
                        d = max(hypot(a[0] - b[0], a[1] - b[1])/4, abs(reading(th, s) - reading(tp, sp)))
                        worst = min(worst, d - mu*abs(s - sp))
check("Proposition 1 on a grid of angles and points", worst > -1e-12)
close("reading per length near the join", reading(0.4, 1e-6)/1e-6, sin(0.4), 1e-5)
close("reading per length at the end", reading(0.4, pi/4)/(pi/4), c*cos(0.4))
for eta in (0, 0.1, 0.3, 0.7):
    th = atan2(c*cos(eta) + sin(eta), cos(eta) + c*sin(eta))
    mu = c*cos(2*eta)/sqrt(1 + c*c + 2*c*sin(2*eta))
    close("balanced ruler, first term, eta=%g" % eta, sin(th - eta), mu)
    close("balanced ruler, second term, eta=%g" % eta, c*cos(th + eta), mu)

# Section 2.
err = 0
for n in range(1, 60):
    h = n/60
    x = pi*h
    for m in range(61):
        t = (1 - h)*m/60
        sq = [(p(t + h)[0] - p(t)[0])**2 + (p(t + h)[1] - p(t)[1])**2 for p in (outer, spath)]
        y = 2*pi*(t - (1 - h)/2)
        inside = t + h <= 0.5 or t >= 0.5
        diff = sin(x/2)**4 if inside else (1 - cos(y))*(1 + cos(y) - 2*cos(x))/4
        err = max(err, abs(sq[0] - sin(x/2)**2), abs(sq[0] - sq[1] - diff))
check("Proposition 2 for 3599 windows", err < 1e-14)
for h, want in ((0.25, 0.128755861787386), (0.5, 0.375), (0.75, 0.772887357729738)):
    x = pi*h
    b = min(x, pi - x)
    formula = (max(pi - 2*x, 0)*sin(x)**2 + 1.5*b - 2*cos(x)*sin(b) + sin(2*b)/4)/(4*(pi - x))

    def sq(t):
        return (spath(t + h)[0] - spath(t)[0])**2 + (spath(t + h)[1] - spath(t)[1])**2
    cuts = [0, 0.5 - h, 0.5, 1 - h] if h < 0.5 else [0, 1 - h]
    mean = sum(simpson(sq, a, b2) for a, b2 in zip(cuts, cuts[1:]))/(1 - h)
    close("mean at lag %g, formula" % h, formula, want, 1e-13)
    close("mean at lag %g, direct integral" % h, mean, want)
eta = 0.01
hits = sum(sin(pi*((k + 0.5)/200000 - 0.5))**2 <= 8*eta for k in range(200000))/200000
close("probability of a compatible report at eta = 0.01", hits, 2/pi*asin(sqrt(8*eta)), 2e-5)

# Section 3: exact numbers, and Fermi-Walker transport integrated numerically.
v1, v2, g1, g2 = F(3, 5), F(5, 13), F(5, 4), F(13, 12)
check("Lorentz factors 5/4 and 13/12", g1**2*(1 - v1**2) == 1 and g2**2*(1 - v2**2) == 1)
check("coordinate time 32/15", (1/v1 + 1/v2)/2 == F(32, 15))
check("proper time 28/15", (1/(g1*v1) + 1/(g2*v2))/2 == F(28, 15))
I1, I2 = (g1 - 1)/2, (g2 - 1)/2  # units of L; an angle I/rho equals pi*I
check("I1 = 3 I2, final angles pi/6, half-way angles pi/8 and pi/4",
      I1 == 3*I2 and I1 + I2 == 2*(I1 - I2) == F(1, 6) and I1 == F(1, 8) and 2*I1 == F(1, 4))
check("time density at 1/4 and 1/12", F(5, 4)**2/(F(1, 4)*F(9, 4)) == F(5, 3)**2
      and F(13, 12)**2/(F(1, 12)*F(25, 12)) == F(13, 5)**2)


def transported_angle(legs, steps=4000):
    """Integrate de/dt = u (a.e) - a (u.e) for one spatial axis; legs = (speed, signed turn)."""
    phi = 0.0

    def boost(w, ph):
        g = 1/sqrt(1 - w*w)
        n = (cos(ph), sin(ph))
        return [[g, g*w*n[0], g*w*n[1]]] + [[g*w*n[i]] + [(i == j) + (g - 1)*n[i]*n[j] for j in range(2)] for i in range(2)]
    angle = 0.0
    for w, turn in legs:
        g = 1/sqrt(1 - w*w)
        b0 = boost(w, phi)
        # carry the current gyro angle into this leg (collinear boosts do not rotate)
        vec = [b0[r][1]*cos(angle) + b0[r][2]*sin(angle) for r in range(3)]

        def rhs(ph, vec):
            u = (g, g*w*cos(ph), g*w*sin(ph))
            a = (0.0, -g*w*sin(ph), g*w*cos(ph))  # du/dphi
            ae = a[1]*vec[1] + a[2]*vec[2]
            ue = -u[0]*vec[0] + u[1]*vec[1] + u[2]*vec[2]
            return [u[r]*ae - a[r]*ue for r in range(3)]
        h = turn/steps
        for _ in range(steps):
            k1 = rhs(phi, vec)
            k2 = rhs(phi + h/2, [v + h/2*k for v, k in zip(vec, k1)])
            k3 = rhs(phi + h/2, [v + h/2*k for v, k in zip(vec, k2)])
            k4 = rhs(phi + h, [v + h*k for v, k in zip(vec, k3)])
            vec = [v + h/6*(p + 2*q + 2*r + s) for v, p, q, r, s in zip(vec, k1, k2, k3, k4)]
            phi += h
        back = boost(-w, phi)
        lab = [sum(back[r][q]*vec[q] for q in range(3)) for r in range(3)]
        angle = atan2(lab[2], lab[1])
    return angle


close("gyroscope on the outer path", transported_angle([(0.6, -pi/2), (5/13, -pi/2)]), pi/6, 1e-9)
close("gyroscope on the S path", transported_angle([(0.6, -pi), (5/13, pi)]), pi/6, 1e-9)
close("gyroscope half way, outer", transported_angle([(0.6, -pi/2)]), pi/8, 1e-9)
close("gyroscope half way, S", transported_angle([(0.6, -pi)]), pi/4, 1e-9)

# Section 4: D = 1.
L = pi/2


def shortest(k, A, V):
    """The formula of Proposition 5, with u = x^2 in the integral."""
    m = min(V*V, A/k)
    th = asin(min(1, k*m/A))
    q = simpson(lambda x: 2/sqrt(sin(x*x)/(x*x)) if x else 2.0, 0, sqrt(th))
    return q/sqrt(A*k) + (L - th/k)/sqrt(m)


def simulated(k, A, V, n=100000):
    """Direct sum of ds/sqrt(E) with s = r^2 near the ends."""
    def E(s):
        s = min(s, L - s)
        return min(V*V, A/k) if 2*k*s >= asin(min(1, k*min(V*V, A/k)/A)) else A/k*sin(2*k*s)
    top = sqrt(L/2)
    return 2*sum(2*(top*(j + 0.5)/n)/sqrt(E((top*(j + 0.5)/n)**2)) for j in range(n))*top/n


for A in (0.01, 1, 2, 3, 4, 10, 1000):
    to, ts = shortest(2, A, 1), shortest(4, A, 1)
    check("S path slower at A = %g: %.10g > %.10g" % (A, ts, to), ts > to)
for A in (1, 3, 10):
    close("Proposition 5 against a direct sum, A = %g" % A, simulated(4, A, 1), shortest(4, A, 1), 2e-5)


def excess(k, A):
    return 2/A*simpson(lambda v: (1 - v)/sqrt(1 - (k*v*v/A)**2), 0, 1)


for A in (5, 10, 100):
    close("large-A form, A = %g" % A, L + excess(4, A), shortest(4, A, 1), 1e-9)
for A in (30, 100):
    close("A^3 (T_S - T_O) at A = %g" % A, A**3*(excess(4, A) - excess(2, A)), 0.4, 2.5/A**2)

# Section 5.
g = simpson(lambda x: (4*x*(1 - x))**1.5, 0, 1)
close("integral of the profile", g, 3*pi/16, 1e-7)
for lam in (1/(4*14.134725141734695**2), 0.3, 5):
    prof = [simpson(lambda x: a*(4*x*(1 - x))**1.5*exp(-lam*(x + j)/2), 0, 1) for j, a in ((0, 3/12), (1, 1/12))]
    diff = pi*(3*prof[1] - prof[0])/2
    close("final angle difference, lambda = %.6g" % lam, diff, -(1 - exp(-lam/2))*pi*prof[0]/2, 1e-12)
    check("it lies in (-pi/8, 0)", -pi/8 < diff < 0)
finish()
