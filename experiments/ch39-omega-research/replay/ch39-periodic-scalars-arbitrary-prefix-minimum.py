#!/usr/bin/env python3
"""Certify the scalar vacuum choice on every prefix containing ordinal 138053051."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
KK, MU0 = 2*10**16, 1000
ORDINAL, LIFT, DYADIC = 138053051, 511300, 272484994476216823188820224579
RADIUS = Fraction("1.874e-9")
TIME = Fraction("26.90320645")
FLOOR = Fraction(".248")
TOP = ("0.8573", "0.8659")
GAUGE = ("0.467453", "0.63811", "1.0583")


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(number):
    value = Fraction(number)
    return arb(value.numerator)/value.denominator


def load(name, digest):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def witness():
    lo, hi = (arb(DYADIC+i)*arb(2)**-72 for i in (0, 3))
    require(lo.is_exact() and hi.is_exact(), "exact count endpoints")
    for endpoint, expected in ((lo, ORDINAL-1), (hi, ORDINAL)):
        count = endpoint.zeta_nzeros()
        require(count.is_exact() and count == expected, "full-strip ordinal count")

    def hardy(t):
        phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
        return (acb(0, phase).exp()*acb(arb(1)/2, t).zeta()).real

    left, right = hardy(lo), hardy(hi)
    require((left > 0 and right < 0) or (left < 0 and right > 0), "Hardy sign change")
    t = lo.union(hi)
    th244, th724, th804 = ((1-arb(j)/1734).acos() for j in (244, 724, 804))
    phase = (th724-th244)*t/(2*arb.pi())
    first_lift = phase.floor().unique_fmpz()
    require(first_lift is not None, "unique first-clock lift")
    u = phase-int(first_lift)
    d = LIFT-(th804-th724)*t/(2*arb.pi())
    require(-ball(RADIUS) < d < 0, "strict witness radius and nearest lift")
    require(ball(".47409") < u < ball(".47410") and
            all(abs(u-wall) > ball(".0259") for wall in (arb(0), arb(1)/2, arb(1))),
            "witness in the stable compact set")
    print("ordinal", ORDINAL, "gamma", t.str(30), "u", u.str(21), "d", d.str(21), flush=True)


def scalar_bounds():
    # Bound all windings above, and retain the four shortest charge-one terms below.
    multiplicities = tuple(w*c*n for _, w, c, n, _ in FIELDS)
    require(sum(multiplicities) == 168 and
            sum(n for n, row in zip(multiplicities, FIELDS, strict=True) if row[-1] == 0) == 15 and
            any(q == 1 and m == 0 for q, _, _, _, m in FIELDS), "scalar spectrum")
    moment = sum(row[0]**2*n for row, n in zip(FIELDS, multiplicities, strict=True))
    pi = arb.pi()
    lattice = 8*(20*arb(3).zeta()+10*arb(5).zeta())
    upper = 3*moment*lattice/(8*arb(5).sqrt()*pi**6)
    lower = 6*4*(1-(pi/6).cos())/(16*arb(5).sqrt()*pi**8*ball("0.8")**4)
    require(upper < ball("60.218") and upper*ball(RADIUS)**2 < ball("2.12e-16"),
            "upper bound at the witness")
    require(lower > ball("2.3124e-5"), "whole outer arc has higher scalar energy")
    print("scalar angle cost <= coefficient", upper.str(12), "times d^2")
    print("outer arc lower bound", lower.str(12), flush=True)


def dot(first, second):
    return sum(a*b for a, b in zip(first, second, strict=True))


class Flow:
    def __init__(self, source):
        unit = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        rows = (*unit, (1, -1, 0), (0, 1, -1))
        sm = (source["SM_BETA"], source["SM_MATRIX"])
        scalar = []
        for q, w, c, copies, _ in FIELDS:
            index, casimir = source["invariants"](q, w, c)
            scalar.append((tuple(Fraction(copies, 3)*x for x in index),
                           tuple(tuple(copies*ti*(4*cj + (Fraction(2, 3)*adj if i == j else 0))
                                       for j, cj in enumerate(casimir))
                                 for i, (ti, adj) in enumerate(zip(index, source["ADJOINT"], strict=True)))))
        norm = 8*arb.pi()**2

        def coefficients(sectors):
            return tuple(tuple(
                (ball(dot(row, beta))/(2*arb.pi()),
                 tuple(ball(dot(row, col))/norm for col in zip(*matrix, strict=True)))
                for beta, matrix in sectors) for row in rows)

        self.coeffs = coefficients((sm, *scalar))
        self.c = tuple(ball(dot(row, (Fraction(17, 10), Fraction(3, 2), 2)))/(32*arb.pi()**3)
                       for row in rows)
        self.d = tuple(ball(x)/(2*arb.pi()) for x in (".85", "2.25", "8"))
        self.self_top = ball("4.5")/norm
        gauge = tuple(4*arb.pi()/ball(g)**2 for g in GAUGE)
        self.initial = (*gauge, gauge[0]-gauge[1], gauge[1]-gauge[2],
                        2*ball(TOP[0]).union(ball(TOP[1])).log())
        self.eps = ball("1e-80")
        self.pad = arb(1)/8

        end = ball(TIME)
        a = (KK//MU0)**2*(-2*end).exp()
        shift = 6*arb(2).sqrt()*ball(RADIUS)
        require(shift < arb(".12").sqrt() and (arb(".12").sqrt()-shift)**2 > ball(".11999"),
                "shifted Dirac spectral gap")
        require((1-shift)**2 > ball(".99") and a > 5, "shifted scalar spectral bound")
        x = (-ball(".99")*a).exp()
        scalar_tail = 8*x*(1+x*x)/(1-x)**4
        dirac_tail = ball("4.1")*(-ball(".11999")*(a-5)).exp()
        family = tuple(row[:3] for row in FIELDS[:5])
        omitted = coefficients((*scalar, *(source["dirac_group"]((r,)) for r in family)))
        for row, rest, c_i in zip(self.coeffs, omitted, self.c, strict=True):
            weighted = sum(k*(abs(b)+sum(map(abs, matrix))/10)
                           for k, (b, matrix) in zip((scalar_tail,)*7+(dirac_tail,)*5, rest, strict=True))
            require(weighted < self.eps, "uniform full-tower forcing")
            require(sum(sum(map(abs, matrix)) for _, matrix in row)/100+abs(c_i) < ball(".25"),
                    "gauge row Lipschitz constant")
        require(self.self_top+sum(self.d)/100 < ball(".25"), "top row Lipschitz constant")
        print("terminal a", a.str(11), "scalar heat tail", scalar_tail.str(9),
              "Dirac heat tail", dirac_tail.str(9), flush=True)

    @staticmethod
    def weights(t, masses, order):
        x = tuple(m*(-2*t).exp() for m in masses)
        heat = [(-v.upper()).exp().union((-max(arb(0), v.lower())).exp()) for v in x]
        result = [(arb(1), *heat)]
        if order:
            first = (2*v*w for v, w in zip(x, heat, strict=True))
            result.append((arb(0), *(v.intersection(arb(0).union(arb(1))) for v in first)))
        if order == 2:
            second = (4*v*(v-1)*w for v, w in zip(x, heat, strict=True))
            result.append((arb(0), *(v.intersection(arb(-4).union(arb(4))) for v in second)))
        return result

    def derivatives(self, t, state, masses, order):
        inv = tuple(1/a for a in state[:3])
        z = state[-1].exp()
        weights = self.weights(t, masses, order)

        def row_values(level, inverse_derivatives, z_derivative):
            result = []
            for row, c in zip(self.coeffs, self.c, strict=True):
                value = -sum(w*(beta+dot(matrix, inv))
                             for w, (beta, matrix) in zip(weights[level], row, strict=True))
                for j, (multiplier, inv_j) in enumerate(inverse_derivatives):
                    value -= multiplier*sum(w*dot(matrix, inv_j)
                                            for w, (_, matrix) in zip(weights[j], row, strict=True))
                result.append(value+c*z_derivative)
            top_inverse = inverse_derivatives[0][1] if level else inv
            return (*result, self.self_top*z_derivative-dot(self.d, top_inverse))

        first = row_values(0, (), z)
        if order == 0:
            return (first,)
        inv1 = tuple(-v*r**2 for v, r in zip(first[:3], inv, strict=True))
        second = row_values(1, ((1, inv1),), z*first[-1])
        if order == 1:
            return first, second
        inv2 = tuple(2*v**2*r**3-a*r**2 for v, a, r in zip(first[:3], second[:3], inv, strict=True))
        third = row_values(2, ((1, inv2), (2, inv1)), z*(first[-1]**2+second[-1]))
        return first, second, third

    def end_state(self, lo, hi):
        # Exact mass-square endpoints cover every absolute angle in this cell.
        masses = tuple(ball(Fraction(m*m, MU0*MU0)+2*(q*(KK//MU0)*lo)**2).union(
                       ball(Fraction(m*m, MU0*MU0)+2*(q*(KK//MU0)*hi)**2))
                       for q, _, _, _, m in FIELDS)
        state = self.initial
        step = Fraction(1, 32)
        for i in range(TIME//step+1):
            start = i*step
            t = ball(start)
            h = ball(min(step, TIME-start))
            tube = tuple(v+arb(0, self.pad) for v in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical time tube")
            speed, second, third = self.derivatives(t.union(t+h), tube, masses, 2)
            require(all(h*(abs(v)+self.eps) < self.pad for v in speed), "first-exit tube")
            start_speed, = self.derivatives(t, state, masses, 0)
            # The midpoint state uses an Euler predictor with a second derivative remainder.
            mid = tuple(v+(h/2)*f+arb(0, (h*h*abs(s)/8).abs_upper())
                        for v, f, s in zip(state, start_speed, second, strict=True))
            require(all(a > 10 for a in mid[:3]) and mid[-1] < 0, "physical midpoint")
            mid_speed, = self.derivatives(t+h/2, mid, masses, 0)
            # Integrate the midpoint derivative and then add the full-tower forcing.
            force = self.eps*h*(h/4).exp()
            state = tuple(v+h*f+arb(0, (h**3*abs(s)/24+force).abs_upper())
                          for v, f, s in zip(state, mid_speed, third, strict=True))
        return state


def certify_flow(flow):
    edges = [Fraction(0), Fraction("1e-14")]
    while edges[-1]*2 < RADIUS:
        edges.append(edges[-1]*2)
    edges.append(RADIUS)
    minimum = arb(10)
    require(edges[0] == 0 and edges[-1] == RADIUS, "closed angle endpoints")
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        require(lo < hi, "ordered adjacent closed angle boxes")
        state = flow.end_state(lo, hi)
        require(all(a > 20 for a in state[:3]), "positive inverse couplings at the fixed scale")
        d12, d23 = state[3:5]
        spread = max(d12.abs_lower(), d23.abs_lower(), (d12+d23).abs_lower())
        require(spread > ball(FLOOR), f"spread floor on [{lo}, {hi}]: {spread}")
        minimum = min(minimum, spread)
        print(f"[{lo}, {hi}] spread lower {spread.str(12)}")
    print("angle boxes", len(edges)-1, "strict spread floor", FLOOR,
          "minimum enclosure", minimum.str(12))


def main():
    ctx.prec, ctx.threads = 160, 1
    source = load(
        "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py",
        "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
    )
    scalar_bounds()
    witness()
    certify_flow(Flow(source))


if __name__ == "__main__":
    main()
