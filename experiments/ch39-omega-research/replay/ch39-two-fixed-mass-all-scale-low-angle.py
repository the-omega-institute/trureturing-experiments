#!/usr/bin/env python3
"""Exclude low-angle matching over the entire physical scale and top band."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = "ch39-periodic-scalars-arbitrary-prefix-minimum.py"
FIXED = "ch39-two-fixed-mass-actual-zeros.py"
GROUP = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
SOURCE_HASHES = {
    PRIOR: "449a75f6b6a8582905b32e28469ff15986c330f47db8bbd67bb2e2247a5cef05",
    FIXED: "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    GROUP: "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
}
RADIUS = F("1.874e-9")
STEP = F(1, 128)
FLOOR = F(".001")
REPORTED_FLOOR = F(".00118")
FIRST_CHECK = 23
MAX_DEPTH = 12


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def ball(number):
    value = F(number)
    return arb(value.numerator)/value.denominator


def load(name):
    path = HERE/name
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_HASHES[name], f"source digest: {name}")
    return run_path(str(path))


def tower_bounds(kk):
    a = (ball(kk)/10**15)**2
    require(a == 400, "heat parameter at the physical upper scale")

    # Bound Theta at 3 (Gram argument) and 5 (heat-trace domination).
    # Outside the cube at least one coordinate has |n_i| >= 3. Use the
    # product upper bound from the one-dimensional Gaussian geometric tails.
    def theta_upper(time):
        x = (-arb(time)).exp()
        cube = sum(x**(sum(n*n for n in point)+sum(point)**2)
                   for point in product(range(-2, 3), repeat=4))
        coordinate_sum = 1+2*(x+x**4+x**9/(1-x**7))
        exterior = 4*(2*x**9/(1-x**7))*coordinate_sum**3
        return cube+exterior

    half_gap = ball(".12")
    require((3*half_gap).exp()*theta_upper(3)+4*half_gap < ball("1.985"), "half-role Gram bound")
    require(4*theta_upper(5) < ball("4.1"), "uniform Dirac heat trace at a=5")
    shift = 6*arb(2).sqrt()*ball(RADIUS)
    require(shift < half_gap.sqrt() and (half_gap.sqrt()-shift)**2 > ball(".11999"),
            "shifted Dirac spectral gap")
    require(shift < 1 and (1-shift)**2 > ball(".99"), "shifted scalar spectral bound")

    x = (-ball(".99")*a).exp()
    scalar = 8*x*(1+x*x)/(1-x)**4
    dirac = ball("4.1")*(-ball(".11999")*(a-5)).exp()
    require(scalar < ball("8.4e-172") and dirac < ball("1.1e-20"), "reported tower bounds")
    print("minimum a", a, "scalar tail", scalar.str(12), "Dirac tail", dirac.str(12), flush=True)
    return scalar, dirac


def make_flow(prior, fixed, source):
    # Reuse the independently written derivatives with fresh data for a >= 400.
    class Flow(prior["Flow"]):
        def __init__(self):
            fields, kk, mu0 = (fixed[key] for key in ("FIELDS", "KK", "M0"))
            require(fields == prior["FIELDS"] and (kk, mu0) == (2*10**16, 1000),
                    "fixed field table and input scales")
            require(max(abs(field[0]) for field in fields) == 6, "maximum spectral shift")
            self.fields, self.kk, self.mu0 = fields, kk, mu0
            scalar_tail, dirac_tail = tower_bounds(kk)
            self.end = (arb(10**15)/mu0).log()
            require(FIRST_CHECK < (arb(10**13)/mu0).log(), "lower-scale coverage")
            pi = arb.pi()
            norm = 8*pi**2
            rows = fixed["ROWS"]
            dot = prior["dot"]
            sm = (source["SM_BETA"], source["SM_MATRIX"])
            scalar = []
            for q, weak, color, copies, _ in fields:
                index, casimir = source["invariants"](q, weak, color)
                beta = tuple(F(copies, 3)*x for x in index)
                matrix = tuple(tuple(copies*ti*(4*cj+(F(2, 3)*adj if i == j else 0))
                                     for j, cj in enumerate(casimir))
                               for i, (ti, adj) in enumerate(zip(index, source["ADJOINT"], strict=True)))
                scalar.append((beta, matrix))

            def project(sectors):
                return tuple(tuple((ball(dot(row, b))/(2*pi),
                                    tuple(ball(dot(row, col))/norm for col in zip(*matrix, strict=True)))
                                   for b, matrix in sectors) for row in rows)

            self.coeffs = project((sm, *scalar))
            self.c = tuple(ball(dot(row, (F(17, 10), F(3, 2), 2)))/(32*pi**3) for row in rows)
            self.d = tuple(ball(x)/(2*pi) for x in (".85", "2.25", "8"))
            self.self_top = ball("4.5")/norm
            require(prior["GAUGE"] == ("0.467453", "0.63811", "1.0583")
                    and prior["TOP"] == ("0.8573", "0.8659"), "fixed low-energy inputs")
            gauge = tuple(4*pi/ball(g)**2 for g in prior["GAUGE"])
            self.initial = (*(dot(row, gauge) for row in rows), 2*ball(prior["TOP"][0]).union(
                ball(prior["TOP"][1])).log())
            self.eps = ball("1e-18")
            self.pad = ball(F(1, 8))
            fermion = tuple(source["dirac_group"]((f[:3],)) for f in fields[:5])
            omitted = project((*scalar, *fermion))
            tails = (scalar_tail,)*len(scalar)+(dirac_tail,)*len(fermion)
            for row, rest, top_entry in zip(self.coeffs, omitted, self.c, strict=True):
                forcing = sum(k*(abs(b)+sum(map(abs, matrix))/10)
                              for k, (b, matrix) in zip(tails, rest, strict=True))
                require(forcing < self.eps, "uniform full-tower forcing")
                require(sum(sum(map(abs, matrix)) for _, matrix in row)/100+abs(top_entry) < ball(".25"),
                        "gauge row Lipschitz constant")
            require(self.self_top+sum(self.d)/100 < ball(".25"), "top row Lipschitz constant")

        def certify(self, lo, hi):
            # Endpoint squares are exact rationals, including the massless d=0 case.
            masses = tuple(ball(F(m*m, self.mu0**2)+2*(q*(self.kk//self.mu0)*lo)**2).union(
                           ball(F(m*m, self.mu0**2)+2*(q*(self.kk//self.mu0)*hi)**2))
                           for q, _, _, _, m in self.fields)
            state = self.initial
            cut = None
            step = ball(STEP)
            end_step = int((self.end/step).floor().unique_fmpz())
            disturbance = arb(0, self.eps.abs_upper())
            floor = ball(FLOOR)
            for n in range(end_step+1):
                t = n*step
                h = step if n < end_step else self.end-t
                require(0 < h <= step, "final step covers the physical endpoint")
                tube = tuple(v+arb(0, self.pad) for v in state)
                if not (all(a > 10 for a in tube[:3]) and tube[-1] < 0):
                    return None, ("physical time tube", t)
                speed, _, third = self.derivatives(t.union(t+h), tube, masses, 2)
                if not all(h*(abs(v)+self.eps) < self.pad for v in speed):
                    return None, ("first-exit tube", t)
                if t >= FIRST_CHECK:
                    if not all(v+disturbance < 0 for v in speed[3:5]):
                        return None, ("strict difference monotonicity", t, *speed[3:5])
                    if state[3] > floor and state[4] < -floor:
                        margin = min(state[3].lower(), (-state[4]).lower())
                        if cut is None or margin > cut[1]:
                            cut = t, margin
                first, second = self.derivatives(t, state, masses, 1)
                error = arb(0, (self.eps*h*(h/4).exp()).abs_upper())
                state = tuple(x+h*(v+h*(acc/2+h*jerk/6))+error
                              for x, v, acc, jerk in zip(state, first, second, third, strict=True))
            return cut, ("no cut with D12 > floor and D23 < -floor",)

    return Flow()


def certify_angles(flow):
    # Geometric segments keep the two light masses resolved near d=0.
    edges = [F(0), F("1e-14")]
    while 2*edges[-1] < RADIUS:
        edges.append(2*edges[-1])
    edges.append(RADIUS)
    cells = []

    def visit(lo, hi, depth):
        result, failure = flow.certify(lo, hi)
        if result is not None:
            cells.append((lo, hi, *result))
            print(f"angle [{lo}, {hi}] t={result[0].str(12)} gap lower={result[1].str(12)}", flush=True)
            return
        require(depth < MAX_DEPTH, f"unresolved angle [{lo}, {hi}]: {failure}")
        mid = (lo+hi)/2
        visit(lo, mid, depth+1)
        visit(mid, hi, depth+1)

    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        visit(lo, hi, 0)
    require(cells[0][0] == 0 and cells[-1][1] == RADIUS and
            all(left[1] == right[0] for left, right in zip(cells[:-1], cells[1:], strict=True)),
            "gapless closed angle cover")
    minimum = min(cell[3] for cell in cells)
    require(minimum > ball(REPORTED_FLOOR) > ball(FLOOR), "strict uniform spread floor")
    print("angle cells", len(cells), "minimum lower bound", minimum.str(12),
          "certified strict floor", REPORTED_FLOOR, flush=True)


def main():
    ctx.prec, ctx.threads = 160, 1
    prior, fixed, source = (load(name) for name in (PRIOR, FIXED, GROUP))
    require(prior["RADIUS"] == RADIUS, "same radius for the prefix witness")
    prior["witness"]()
    prior["scalar_bounds"]()
    certify_angles(make_flow(prior, fixed, source))


if __name__ == "__main__":
    main()
