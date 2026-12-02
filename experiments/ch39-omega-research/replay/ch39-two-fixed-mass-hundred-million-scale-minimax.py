#!/usr/bin/env python3
"""Certify the adjustable-scale spread for the 17 small-angle zeta ordinals."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MODEL = "ch39-two-fixed-mass-actual-zeros.py"
CENSUS = "ch39-periodic-scalars-hundred-million-nearest.md"
INPUTS = {
    MODEL: "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    CENSUS: "730d5c87a251ac77b8d6b7c23c0115b4c95de964deb1ff4b7eef887044287376",
}
STEP = Fraction(1, 256)
RADIUS = "5.78e-8"
TOP_BAND = ("0.8573", "0.8659")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def candidate_boxes(model):
    census = (HERE / CENSUS).read_text(encoding="utf-8")
    rows = re.findall(r"^\| (\d+) \| (\d+) \| (\d+) \| [-\d.e+]+ \|$", census, re.M)
    require(len(rows) == len({n for n, _, _ in rows}) == 17, "census size")
    require([row[0] for row in rows[:2]] == ["138053051", "72129444"], "census order")
    theta244, theta724, theta804 = ((1-arb(i)/1734).acos() for i in (244, 724, 804))
    alpha = (theta724-theta244)/(2*arb.pi())
    v = (theta804-theta724)/(2*arb.pi())
    previous = arb(0)
    for n, k, j in (map(int, row) for row in rows):
        left, right = (arb(m)/2**72 for m in (j, j+3))
        require(left.is_exact() and right.is_exact() and 0 < left < right < 10**8,
                f"height guard for {n}")
        require((left.zeta_nzeros(), right.zeta_nzeros()) == (n-1, n),
                f"ordinal counts for {n}")
        require(model["hardy_sign"](left) != model["hardy_sign"](right),
                f"Hardy sign change for {n}")
        height = left.union(right)
        phase = alpha*height
        lift = phase.floor().unique_fmpz()
        require(lift is not None, f"first-clock lift for {n}")
        u = phase-int(lift)
        d = k-v*height
        require(0 < u < 1 and not u.contains(arb(1)/2), f"stable first clock for {n}")
        require(previous < abs(d) < arb(RADIUS), f"signed angle and rank for {n}")
        previous = abs(d)
        yield n, d


def spectral_tails(body, top, kk):
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    gap_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    old, gap = (body["checked_source"](name, top["prior"]["SOURCES"][name])
                for name in (old_name, gap_name))
    for name, digest in gap["SOURCE_HASHES"].items():
        gap["verify_source"](name, digest)
    half_root, direction_norm, _, trace_five = gap["exposure_constants"]()
    displacement = 6*direction_norm*arb(RADIUS)
    require(displacement < min(half_root, arb(1))
            and (half_root-displacement)**2 > arb("0.11999")
            and (1-displacement)**2 > arb("0.99"), "shifted spectral gaps")
    a = (arb(kk)/10**15)**2
    require(a == 400, "minimum heat parameter")
    scalar = old["flat_tail"](arb("0.99")*a)
    dirac = trace_five*(-arb("0.11999")*(a-5)).exp()
    require(scalar < arb("8.37e-172") and dirac < arb("1.07e-20"), "heat tails")
    print(f"heat tails: scalar < 8.37e-172, each Dirac < 1.07e-20", flush=True)
    return scalar, dirac


def make_flow(model, body, table):
    top = body["top"]
    ball, dot, project = (top[key] for key in ("ball", "dot", "project"))
    m0, kk, fields, rows = (model[key] for key in ("M0", "KK", "FIELDS", "ROWS"))
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    family = tuple(row[:3] for row in fields[:5])
    expected = tuple((*rep, 9+count, 10**9) for rep, count in zip(family, table["HEAVY"], strict=True))
    expected += tuple((*rep, count, 0) for rep, count in zip(family, table["LIGHT"], strict=True)
                      if count)
    require((m0, kk) == (1000, 2*10**16) and fields == expected, "fixed field masses and multiplicities")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == (TOP_BAND[0], "0.8616", TOP_BAND[1])
            and rows == (*top["UNIT"], (1, -1, 0), (0, 1, -1)), "fixed ODE inputs")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in fields),
               *(source["dirac_group"]((rep,)) for rep in family))
    c, d = top["top_coefficients"](source)
    scalar_tail, dirac_tail = spectral_tails(body, top, kk)
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    betas = tuple(tuple(ball(dot(row, b))/two_pi for row in rows) for b, _ in sectors)
    matrices = tuple(tuple(tuple(ball(x)/norm for x in project(row, B)) for row in rows)
                     for _, B in sectors)
    retained = 1+len(fields)
    omitted_weights = (scalar_tail,)*len(fields)+(dirac_tail,)*len(family)
    yukawa_column = tuple(ball(dot(row, c))/(2*two_pi*norm) for row in rows)
    yukawa_row = tuple(2*two_pi*ball(x)/norm for x in d)
    self_top = ball(Fraction(9, 2))/norm
    tail = arb("1e-18")
    for i, c_i in enumerate(yukawa_column):
        omitted = sum(weight*(abs(b[i])+sum(abs(x) for x in B[i])/10)
                      for weight, b, B in zip(omitted_weights, betas[1:], matrices[1:], strict=True))
        require(omitted < tail, "full-tower forcing")
        lipschitz = sum(abs(x) for B in matrices[:retained] for x in B[i])/100+abs(c_i)
        require(lipschitz < arb(1)/4, "gauge row Lipschitz bound")
    require(self_top+sum(abs(x) for x in yukawa_row)/100 < arb(1)/4, "top Lipschitz bound")
    initial_gauge = tuple(2*two_pi/ball(g)**2 for g in top["GAUGE_INPUT"])

    class FullTowerFlow(top["TopFlow"]):
        def __init__(self, angle, y_top):
            self.mass_squared = tuple((arb(mass)/m0)**2+2*(q*(kk//m0)*angle)**2
                                      for q, _, _, _, mass in fields)
            self.betas = betas[:retained]
            self.matrices = matrices[:retained]
            self.c, self.d, self.self_top = yukawa_column, yukawa_row, self_top
            self.initial = (*(dot(row, initial_gauge) for row in rows), 2*y_top.log())

        def advance(self, t, h, state):
            # Prove first exit for both the full and truncated dynamics,
            # then tighten the enclosure using the displacement over the step.
            span = t.union(t+h)
            pad = arb("0.1")
            tube = tuple(a+arb(0, pad) for a in state)
            require(all(a > 10 for a in tube[:3]) and tube[5] < 0, "physical first-exit tube")
            remainder = arb(0, tail)
            speed = self.jets(span, tube, 0)[0]
            require(all(h*(abs(s)+tail) < pad for s in speed), "first-exit speed")
            elapsed = arb(0).union(h)
            tube = tuple(a+elapsed*(s+remainder) for a, s in zip(state, speed, strict=True))
            value, first = self.jets(t, state, 1)
            local_speed, _, second = self.jets(span, tube, 2)
            pair_speeds = tuple(s+remainder for s in local_speed[3:5])
            require(all(s < 0 for s in pair_speeds), "strict negative D12 and D23 derivatives")
            error = arb(0, (tail*h*(h/4).exp()).upper())
            updated = tuple(a+h*(v+h*(f/2+h*s/6))+error
                            for a, v, f, s in zip(state, value, first, second, strict=True))
            return updated, pair_speeds

    return FullTowerFlow


def append_hull(hull, value):
    return value if hull is None else hull.union(value)


def minimize(flow):
    t = arb(0)
    state = flow.initial
    step = arb(STEP.numerator)/STEP.denominator
    start, stop = (arb(10**power).log() for power in (10, 12))
    root_time = root_d23 = None
    slopes = [None, None]
    root_slopes = [None, None]
    steps = 0
    for end, in_window in ((start, False), (stop, True)):
        while t < end:
            h = step if t+step < end else end-t
            require(0 < h and h < 2*step, "positive bounded step")
            updated, speed = flow.advance(t, h, state)
            steps += 1
            for i, s in enumerate(speed):
                slopes[i] = append_hull(slopes[i], s)
            left = state[3]+state[4]
            right = updated[3]+updated[4]
            if in_window and not (left < 0 or right > 0):
                # Any root in this step has both integrated mean velocities
                # in the step's speed boxes. Both time and value are enclosed
                # even when the root crosses a step boundary as y_top varies.
                elapsed = -left/sum(speed)
                domain = arb(0).union(h)
                if elapsed.overlaps(domain):
                    root_time = append_hull(root_time, t+elapsed.intersection(domain))
                    ratio = speed[1]/sum(speed)
                    d23 = (1-ratio)*state[4]-ratio*state[3]
                    root_d23 = append_hull(root_d23, d23)
                    for i, s in enumerate(speed):
                        root_slopes[i] = append_hull(root_slopes[i], s)
            state = updated
            if not t+step < end:
                t = end
            else:
                t += step
        require((right > 0) if not in_window else (right < 0), "opposite D13 window faces")
    require(root_time is not None and root_d23 is not None, "root coverage")
    return root_time, root_d23, slopes, root_slopes, steps


def decimal_bounds(x, places):
    factor = 10**places
    scaled = x*factor
    low = int(scaled.lower().floor().unique_fmpz())-1
    high = int(scaled.upper().ceil().unique_fmpz())+1
    lower, upper = Fraction(low, factor), Fraction(high, factor)
    require(arb(lower.numerator)/lower.denominator < x < arb(upper.numerator)/upper.denominator,
            "decimal bracket rounding")

    def decimal(n):
        whole, frac = divmod(abs(n), factor)
        sign = "-" if n < 0 else ""
        return f"{sign}{whole}.{frac:0{places}d}"

    return f"({decimal(low)}, {decimal(high)})"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ordinal", type=int, help="display and integrate only this census ordinal")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 192, 1
    for name, digest in INPUTS.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == digest, f"source digest: {name}")
    model = run_path(str(HERE/MODEL))
    for name, digest in model["DIGESTS"].items():
        model["check_source"](name, digest)
    body, table = (run_path(str(HERE/model[key])) for key in ("BODY", "FIELD_SOURCE"))
    flow = make_flow(model, body, table)
    y_top = arb(TOP_BAND[0]).union(arb(TOP_BAND[1]))
    candidates = list(candidate_boxes(model))
    require(args.ordinal is None or any(n == args.ordinal for n, _ in candidates), "unknown ordinal")
    print("| n | d (turns, approx.) | mu* (10^14 GeV) | D23 at root | min spread | 0.001 |", flush=True)
    print("| ---: | ---: | ---: | ---: | ---: | :---: |", flush=True)
    best = {}
    diagnostics = []
    for n, angle in candidates:
        if args.ordinal is not None and n != args.ordinal:
            continue
        t, d23, slopes, root_slopes, steps = minimize(flow(angle, y_top))
        spread = abs(d23)
        threshold = arb("0.001")
        require(spread > threshold or spread < threshold, f"unresolved tolerance for {n}")
        meets = "是" if spread < threshold else "否"
        best[n] = spread
        angles = angle.mid().str(10, radius=False)
        print(f"| {n} | {angles} | {decimal_bounds(t.exp()/10**11, 6)} | "
              f"{decimal_bounds(d23, 7)} | {decimal_bounds(spread, 7)} | {meets} |", flush=True)
        diagnostics.append((n, slopes, root_slopes, steps))
    for n, slopes, root_slopes, steps in diagnostics:
        print(f"{n}: {steps} tubes, D12', D23': "
              + str(tuple(decimal_bounds(s, 4) for s in slopes))
              + ", at root: " + str(tuple(decimal_bounds(s, 4) for s in root_slopes)), flush=True)
    winner = min(best, key=lambda n: best[n].mid())
    require(all(best[winner] < val for n, val in best.items() if n != winner), "unresolved best ordinal")
    print(f"unique best among integrated ordinals: {winner}", flush=True)


if __name__ == "__main__":
    main()
