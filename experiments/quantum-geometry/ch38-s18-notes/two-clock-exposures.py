"""Interval certificates for the two shortest exposure plans of moving-axis-route-readings.md, section 5.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/two-clock-exposures.py

Lengths are measured in x = 8 h log 2.  The four frequencies are 1, 2, r, 2r with r = log 3/log 2.
"""

from flint import arb, arb_mat, ctx

from notes_common import check, finish

ctx.prec = 192
R = arb(3).log()/arb(2).log()
FREQ = [arb(1), arb(2), R, 2*R]
OMEGA = 8*arb(2).log()
RADIUS = arb(2)**-120


def moments(x, order, drift):
    """Values (order 0), first or second derivatives of the moment functions cos(k x) and, with drift, x sin(k x)."""
    c, s = [(k*x).cos() for k in FREQ], [(k*x).sin() for k in FREQ]
    if order == 0:
        out, extra = c, [x*v for v in s]
    elif order == 1:
        out, extra = [-k*v for k, v in zip(FREQ, s)], [v + k*x*u for k, u, v in zip(FREQ, c, s)]
    else:
        out, extra = [-k*k*v for k, v in zip(FREQ, c)], [2*k*u - k*k*x*v for k, u, v in zip(FREQ, c, s)]
    return out + (extra if drift else [])


def solve(start, drift):
    """Krawczyk test: positions a_j and pair masses w_j with mass 1 - sum w_j at 0 for which all moments vanish."""
    n = len(start)
    half, zero = n//2, moments(arb(0), 0, drift)

    def value(v):
        cols = [moments(x, 0, drift) for x in v[:half]]
        return arb_mat([[zero[j] + sum(w*(c[j] - zero[j]) for w, c in zip(v[half:], cols))] for j in range(n)])

    def jacobian(v):
        cols = [moments(x, 0, drift) for x in v[:half]]
        ders = [moments(x, 1, drift) for x in v[:half]]
        return arb_mat([[w*d[j] for w, d in zip(v[half:], ders)] + [c[j] - zero[j] for c in cols] for j in range(n)])

    v = [arb(x).mid() for x in start]
    for _ in range(3):
        step = jacobian(v).solve(value(v))
        v = [(x - step[i, 0]).mid() for i, x in enumerate(v)]
    around = [x + arb(0, RADIUS) for x in v]
    y = jacobian(v).inv().mid()
    a = arb_mat([[int(i == j) for j in range(n)] for i in range(n)]) - y*jacobian(around)
    e = y*value(v)
    shrink = max(sum(abs(a[i, j]) for j in range(n)).upper() for i in range(n))
    rest = max(abs(e[i, 0]).upper() for i in range(n))
    assert not y.det().contains(0) and shrink < 1 and rest + shrink*RADIUS < RADIUS
    return around[:half], around[half:]


def signed(fun, lo, hi, order, sign):
    """Bisection proof that sign * (derivative of the given order) > 0 on [lo, hi]."""
    todo = [(lo, hi)]
    while todo:
        x, y = todo.pop()
        if not sign*fun(x.union(y), order) > 0:
            if not y - x > arb(2)**-35:
                return False
            m = ((x + y)/2).mid()
            todo += [(x, m), (m, y)]
    return True


def certificate(a, drift, margin):
    """The test function g with g(0) = g(a_j) = g'(a_j) = 0 for all but the last a_j is >= 0 on [0, a_last]."""
    rows = [moments(arb(0), 0, drift)] + [moments(x, d, drift) for d in (0, 1) for x in a[:-1]]
    n = len(rows) + 1
    c = arb_mat([r[:-1] for r in rows]).solve(arb_mat([[-r[-1]] for r in rows]))
    coef = [c[i, 0] for i in range(n - 1)] + [arb(1)]

    def g(x, order):
        return sum(u*v for u, v in zip(coef, moments(x, order, drift)))

    flip = 1 if g((a[0]/2).mid(), 0) > 0 else -1
    parts, left = [(arb(0), margin, 2, flip)], margin
    for x in a[:-1]:
        lo, hi = (x - margin).mid(), (x + margin).mid()
        parts += [(left, lo, 0, flip), (lo, hi, 2, flip)]
        left = hi
    lo = (a[-1] - margin).mid()
    parts += [(left, lo, 0, flip), (lo, (a[-1] + arb("0.001")).mid(), 1, -flip)]
    return all(signed(g, *p) for p in parts)


def near(x, text, tol="1e-19"):
    return abs(x - arb(text)) < arb(tol)


a, w = solve(["1.4582830513705896", "3.2544915707947735", ".50281377606989186", ".27770405693799366"], False)
rest = 1 - sum(w)
check("five exposures: positive masses", rest > 0 and all(x > 0 for x in w) and 0 < a[0] < a[1])
check("five exposures: shortest length 1.17380971245013916016", near(2*a[-1]/OMEGA, "1.17380971245013916016"))
check("times +-0.262982215803096, +-0.586904856225070 and masses",
      near(a[0]/OMEGA, "0.26298221580309630896") and near(a[1]/OMEGA, "0.58690485622506958008")
      and near(rest, "0.21948216699211457527") and near(w[0]/2, "0.25140688803494476680") and near(w[1]/2, "0.13885202846899794556"))
check("test function >= 0 with zeros only at 0, a1, a2", certificate(a, False, arb("0.05")))
check("a1 < 2 pi/3", a[0] < 2*arb.pi()/3)
check("sines at a1, a2 and their doubles are independent",
      not (a[0].sin()*(2*a[1]).sin() - a[1].sin()*(2*a[0]).sin()).contains(0))

b, u = solve(["1.5945535556923593", "3.0676508951423869", "4.6890118449818381", "6.4991649354667729",
              ".3534780598594707", ".2454314612277171", ".1436675395928439", ".0390394953951022"], True)
rest = 1 - sum(u)
check("nine exposures: positive masses", rest > 0 and all(x > 0 for x in u) and all(x < y for x, y in zip([arb(0)] + b, b)))
check("nine exposures: shortest length 2.34407825557933886712", near(2*b[-1]/OMEGA, "2.34407825557933886712"))
check("test function >= 0 with zeros only at 0, b1, ..., b4", certificate(b, True, arb("0.045")))
mass = arb_mat([[arb(1)]*5] + [[(k*x).cos() for x in [arb(0)] + b] for k in FREQ])
skew = arb_mat([[x*(k*x).cos() for x in b] for k in FREQ])
check("masses and their symmetry are determined", not mass.det().contains(0) and not skew.det().contains(0))
finish()
