#!/usr/bin/env python3
"""Verify the fully annealed finite routing trace and the original gauge flow."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly, ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-berend-c3-minimum-count-temperature.py":
        "b3cf60e08a2dc09adcc491967b941ee57e8e9b8ae8e5982a5d6aca87adeedfce",
    "ch39-berend-c3-count-temperature.py":
        "082bf88d7fef600d180f05bd26885f43b5091070227da59d0083f0d642b10cdb",
    "ch39-berend-c3-all-temperature.py":
        "d3ba92832a3aa4159c0cd77a427cd3dcce1934f3e4511d038a74f7c185a20789",
    "ch39-c5-wall-angle-all-scale.py":
        "1014a2902d46dc581d229c0875af5df2d7c34e1b921710662c9d77867a088aef",
}
SENDERS, RECEIVERS = 21, 29
ANGLES = F("6.899"), F("6.8995")
GAUGE_WINDOW = F("6.718"), F("6.90")
TOP = F(".8573"), F(".8659")
TOL = F(".001")
COMMON = F("26.65176")
INNER = F("93.49e-9")
OUTER = F("4e-5")
LAMBDA = F("5e-8")
STIFFNESS = F("18.212591575"), F("18.212593635")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def load(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"published source digest: {name}")
    return run_path(str(path))


def matter_bounds():
    shell = load("ch39-berend-c3-all-temperature.py")
    require(shell["shell_multiplicities"]() == (7, 6), "C3 multiplicities (7,6,6)")
    pi, coupling = arb.pi(), ball(LAMBDA)
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    flat, _, _ = shell["load_source"](*shell["WALL"])["curvature"](pi, coupling)
    drift = variation(ball(INNER), pi, 2214, 40518)
    delta = ball("1e-6") + drift
    require(ball(STIFFNESS[0]) < flat - delta and flat + delta < ball(STIFFNESS[1]),
            "published F'/t and F'' enclosure with the C2 wall tolerance")
    require(ball(STIFFNESS[0]) * ball("17.25e-9") > 2 * pi * coupling,
            "positive derivative through the near-zone exterior")
    require(ball("4.2566196") - variation(ball(OUTER), pi, 2214, 40518) > 4,
            "positive original curvature in the intermediate zone")
    require(ball("4.2566196") * ball(INNER) > 2 * pi * coupling,
            "positive intermediate-zone derivative")
    require(ball(".0081858") * ball(OUTER) > 2 * pi * coupling, "positive far-zone energy")
    return box(*STIFFNESS)


def tilt(nanoturns):
    t = ball(nanoturns) / 10**9
    return 2 * (arb.pi() * t).sin() / ball(LAMBDA)


def trace(marks, x, curvature=False):
    """Return (log(Z)/N, (log Z)'/N, (log Z)''/N if requested)."""
    n = SENDERS * marks
    scale = arb(n) / RECEIVERS
    exp_plus, exp_minus = (x / marks).exp(), (-x / (2 * marks)).exp()
    plus = minus = poisson = arb(1)
    values, slopes, second = [], [], []
    for j in range(n + 1):
        weight_plus, weight_minus = 7 * plus, 12 * minus
        total = weight_plus + weight_minus
        prob_plus = weight_plus / total
        mean = (3 * prob_plus - 1) / 2
        value = poisson * (total / 19)**marks
        values.append(value)
        slopes.append(value * j * mean)
        if curvature:
            variance = 9 * prob_plus * weight_minus / (4 * marks * total)
            second.append(value * j**2 * (mean**2 + variance))
        plus *= exp_plus
        minus *= exp_minus
        poisson *= scale / (j + 1)

    def multiply(left, right):
        return (left * right).truncate(n + 1)

    base = arb_poly(values)
    power = arb_poly([1])
    exponent = RECEIVERS - (2 if curvature else 1)
    factor = base
    while exponent:
        if exponent % 2:
            power = multiply(power, factor)
        exponent //= 2
        if exponent:
            factor = multiply(factor, factor)
    one_receiver_removed = multiply(power, base) if curvature else power

    def coefficient(poly, vector):
        return sum(poly[n - j] * value for j, value in enumerate(vector))

    normalizer = n * coefficient(one_receiver_removed, values)
    require(normalizer > 0, "positive trace coefficient")
    response = RECEIVERS * coefficient(one_receiver_removed, slopes) / normalizer
    log_z = ((normalizer / n).log() + arb(n + 1).lgamma() - n * arb(n).log()) / n
    if not curvature:
        return log_z, response, None
    slope_square = multiply(arb_poly(slopes), arb_poly(slopes))
    second_coeff = coefficient(one_receiver_removed, second)
    cross_coeff = coefficient(power, slope_square.coeffs())
    response_slope = RECEIVERS * (second_coeff + (RECEIVERS - 1) * cross_coeff) / normalizer
    return log_z, response, response_slope - n * response**2


def check_one_mark():
    """Collapse the receiver variables independently when M=1."""
    n = SENDERS
    for angle in (F(0), sum(ANGLES) / 2):
        x = tilt(angle)
        hi, lo = x.exp(), (-x / 2).exp()
        total = first = second = arb(0)
        for k in range(RECEIVERS + 1):
            weight = F(comb(RECEIVERS, k) * 7**k * 12**(RECEIVERS - k), 19**RECEIVERS)
            pos, neg = k * hi, (RECEIVERS - k) * lo
            term = ball(weight) * ((pos + neg) / RECEIVERS)**n
            mean = (pos - neg / 2) / (pos + neg)
            total += term
            first += term * mean
            second += term * (mean**2 * (n - 1) + (pos + neg / 4) / (pos + neg))
        log_z, response, response_slope = trace(1, x, curvature=True)
        expected_response = first / total
        expected_slope = second / total - n * expected_response**2
        for actual, expected in ((log_z, total.log() / n), (response, expected_response),
                                 (response_slope, expected_slope)):
            require(abs(actual - expected) < ball("1e-28"), "independent M=1 binomial sum")
        if angle == 0:
            require(abs(response - ball(F(1, 19))) < ball("1e-28"), "unbiased route at x=0")
    print("M=1: independent receiver-count sum agrees for log Z/N, R and R' at two angles", flush=True)


def derivative(nanoturns, response, stiffness):
    t = ball(nanoturns) / 10**9
    return stiffness * t - 2 * arb.pi() * ball(LAMBDA) * (arb.pi() * t).cos() * response


def check_local(stiffness):
    check_one_mark()
    for angle, lower, upper in ((ANGLES[0], "-7.4e-13", "-7.1e-13"),
                                (ANGLES[1], "6.1e-13", "6.5e-13")):
        _, response, _ = trace(SENDERS * RECEIVERS, tilt(angle))
        slope = derivative(angle, response, stiffness)
        require(ball(lower) < slope < ball(upper), f"strict endpoint sign at {angle}: {slope}")
        print(f"M=609: d={float(angle):g} nanocycle, R={response.str(18)}, H' in ({lower}, {upper})",
              flush=True)
    x = tilt(sum(ANGLES) / 2)
    _, finite, _ = trace(SENDERS * RECEIVERS, x)
    decay = (-3 * x * SENDERS / (2 * RECEIVERS)).exp()
    balanced = (7 - 6 * decay) / (7 + 12 * decay)
    require(finite - balanced > ball(".00095"), "finite response differs from equal-load effective 29/21")
    print(f"At 6.89925 nanocycles, R_finite - R_equal_load = {(finite - balanced).str(15)}", flush=True)


@cache
def at_609(angle, curvature=False):
    return trace(SENDERS * RECEIVERS, tilt(angle), curvature=curvature)


def check_circle(stiffness):
    # Work in nanocycles and multiply the energy by 10^18.
    n = SENDERS**2 * RECEIVERS
    energy_scale = ball(LAMBDA * 10**9)**2
    left, right = F("6.85"), F("6.95")
    edges = [left + k * (right - left) / 4 for k in range(5)]
    points = {angle: at_609(angle, curvature=True) for angle in edges}
    minimum_curvature = None
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        _, r_a, v_a = points[a]
        _, r_b, v_b = points[b]
        half_change = (r_b - r_a) / 2
        # Log-convexity of the centered second-moment numerator and the
        # endpoint tangents of log Z bound the tilted variance on the cell.
        v_max = (max(v_a.upper(), v_b.upper()) + n * half_change**2) * (
            n * (tilt(b) - tilt(a)) * half_change / 2).exp()
        floor = ball(STIFFNESS[0]) - (2 * arb.pi())**2 * v_max
        require(floor > 1, f"positive full angular curvature on [{a},{b}]: {floor}")
        minimum_curvature = floor.lower() if minimum_curvature is None else min(minimum_curvature, floor.lower())
    for angle, sign in zip(ANGLES, (-1, 1), strict=True):
        require(sign * derivative(angle, at_609(angle)[1], stiffness) > 0, "interior root faces")
    require(minimum_curvature > ball("2.3049"), "strict outward curvature floor")
    print(f"circle: H'' > 2.3049 on [6.85,6.95] nanocycles, enclosures give floor "
          f"{minimum_curvature.str(12)}", flush=True)

    middle = sum(ANGLES) / 2
    trial = ball(STIFFNESS[1]) * ball(middle)**2 / 2 - energy_scale * at_609(middle)[0]
    require(trial < 0, "negative energy at the trial angle")
    top = F("17.25")
    chord_error = ball("1e-14")
    require((2 / ball(LAMBDA)) * (arb.pi() * ball(top) / 10**9)**3 / 6 < chord_error,
            "uniform sine-chord deviation in x")

    def log_trace(angle):
        if angle == 0:
            return arb(0)
        return points[angle][0] if angle in points else at_609(angle)[0]

    cells = 0
    def exclude(a, b, depth=0):
        nonlocal cells
        # log Z/N is increasing, convex and 1-Lipschitz in x. Its chord
        # therefore supplies an energy lower bound with a known sine error.
        y_a, y_b = ball(a), ball(b)
        k_a, k_b = log_trace(a), log_trace(b)
        slope = energy_scale * (k_b - k_a) / (y_b - y_a)
        intercept = energy_scale * (k_a + chord_error) - slope * y_a
        low_stiffness = ball(STIFFNESS[0])
        vertex = slope / low_stiffness
        y = y_a if vertex < y_a else y_b if vertex > y_b else vertex
        lower = low_stiffness * y**2 / 2 - slope * y - intercept
        if lower > trial:
            cells += 1
            return
        require(depth < 8, f"energy exclusion unresolved on [{a},{b}]")
        mid = (a + b) / 2
        exclude(a, mid, depth + 1)
        exclude(mid, b, depth + 1)

    # The two closed exterior ranges end where the restored derivative is
    # positive. Use a wider first cell far from the root.
    for edge_list in (("0", "3", "5", "6", "6.5", "6.72", "6.81", "6.85"),
                      ("6.95", "7", "7.09", "7.25", "7.6", "8.25", "9.5", "12", "17.25")):
        edges = tuple(map(F, edge_list))
        for a, b in zip(edges[:-1], edges[1:], strict=True):
            exclude(a, b)
    print(f"circle: {cells} exterior energy cells, trial H*10^18={trial.str(16)}; "
          "unique global minimizing absolute angle in (6.899,6.8995)", flush=True)


def check_flow():
    previous = load("ch39-berend-c3-minimum-count-temperature.py")
    count = load(previous["SOURCE"])
    wall = load("ch39-c5-wall-angle-all-scale.py")
    require(TOP == previous["TOP"] == wall["TOP"] and TOL == previous["TOL"] == wall["THRESHOLD"],
            "published top band and spread tolerance")
    require(wall["DOMAIN"][0] <= GAUGE_WINDOW[0] < ANGLES[0] < ANGLES[1] <
            GAUGE_WINDOW[1] == wall["DOMAIN"][1], "certified wall and angle domains")
    _, low_flow = count["sources"]()
    flow = count["make_flow"](low_flow)
    wall["make_flow"]()  # Also checks the original flat C5 and stable-connection tower gaps.
    require((arb(10**13) / flow.mu0).log() < ball(COMMON) < flow.end, "common time in physical window")
    roots = gaps = None
    common_spread = arb(0)
    edges = [TOP[0] + k * (TOP[1] - TOP[0]) / 8 for k in range(9)]
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        root, gap, spread = previous["integrate"](flow, ANGLES, (left, right),
                                                 find_root=True, fixed_time=COMMON)
        require(abs(gap) < ball(TOL), "per-top minimum spread below tolerance")
        require(spread is not None and spread < ball(".000736"), "common-time spread below .000736")
        roots = root if roots is None else roots.union(root)
        gaps = gap if gaps is None else gaps.union(gap)
        common_spread = max(common_spread, spread)
    require(gaps < 0, "signed R negative throughout the bracket")
    require(abs(gaps) > ball(".0005"), f"positive lower bound on the optimal spread: {gaps}")
    require(abs(gaps) < ball(".00075"), f"uniform ceiling on the optimal spread: {gaps}")
    print(f"per-top: x_opt={roots.str(16)}, R_opt={gaps.str(16)}, 0.0005 < spread < 0.00075",
          flush=True)
    energy = flow.mu0 * ball(COMMON).exp()
    print(f"common: x={float(COMMON):.5f}, mu={energy.str(15)} GeV, spread <= {common_spread.str(16)}",
          flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("trace", "flow", "circle"),
                        help="run only the indicated M=609 check")
    parser.add_argument("--marks", type=int, help="evaluate a specified positive finite M at --angle")
    parser.add_argument("--angle", type=F, help="angle in nanocycles for --marks, default 6.89925")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    if args.marks is not None:
        angle = sum(ANGLES) / 2 if args.angle is None else args.angle
        if args.marks < 1 or args.only is not None or not 0 <= angle <= INNER * 10**9:
            parser.error("--marks needs M >= 1, no --only and an angle in [0, 93.49] nanocycles")
        stiffness = matter_bounds()
        log_z, response, _ = trace(args.marks, tilt(angle))
        slope = derivative(angle, response, stiffness)
        print(f"M={args.marks} angle={angle} log(Z)/N={log_z} R={response} H'={slope}")
        return
    if args.angle is not None:
        parser.error("--angle requires --marks")
    if args.only in (None, "trace"):
        check_local(matter_bounds())
    if args.only in (None, "flow"):
        check_flow()
    if args.only == "circle":
        check_circle(matter_bounds())


if __name__ == "__main__":
    main()
