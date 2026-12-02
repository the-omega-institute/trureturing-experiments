#!/usr/bin/env python3
"""Certify the C5 winding bound and fixed-background stationarity tests."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
DIAMETER = 13
UPSTREAM = {
    "ch39-serre-integer-wall-haar-curvature.py":
        "15ecb7003996d72302fd6a353028bca494f9431f1c8a07cf691697036bbeda01",
    "ch39-two-fixed-mass-short-line-restoring-force.py":
        "6b5bf4167ce96c2ca53f914e6de37fb9bedd71982a7d0bd2cda28a40080356e4",
    "ch39-native-clock-interference-stationarity.py":
        "bd5c4ac6d27869ad1fec45a76bceebbdc4a57990596fa81e2cd0fa5c0894d1af",
    "ch39-two-clocks-prime-phases.py":
        "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab",
    "ch39-nineteen-shell-gibbs-mirrors.py":
        "577353731bead088e932c2c0f5953ec587e8fd269bef044d1f1023e6b0f08c69",
    "ch39-routed-actual-zero-trial.py":
        "304ca5086b82e639bd7426455423d953a688a1edfe4845e049a6b675280272eb",
}
RADIUS = "93.49e-9"
DRIFT = "2.46e-8"
LOWER, UPPER = "6.45261", "31.63857"
OUTER = {1665780304, 2852211511}
LOW_PLUS = 11261467729


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load(name):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == UPSTREAM[name], f"fixed source: {name}")
    return run_path(str(path))


def rational(value):
    return arb(value.numerator) / value.denominator


def rotate(winding):
    return winding[1:] + winding[:1]


def winding_data(winding):
    length = 5 * sum(x*x for x in winding) - sum(winding)**2
    edge_squares = tuple((a-b)**2 for a, b in zip(winding, rotate(winding), strict=True))
    signed = sum((-square if square % 2 else square) for square in edge_squares)
    return length, sum(edge_squares), abs(signed)


def winding_sums():
    # Each translation class has a unique minimum-zero representative.
    # Enumerate it once, using the first zero to index the disjoint cases.
    plain, gain, counts = Counter(), Counter(), Counter()
    for first in range(5):
        for left in product(range(1, DIAMETER + 1), repeat=first):
            for right in product(range(DIAMETER + 1), repeat=4 - first):
                winding = (*left, 0, *right)
                radius = max(winding)
                if radius == 0:
                    continue
                counts[radius] += 1
                length, edge_squares, signed = winding_data(winding)
                require(length > 0 and edge_squares >= signed, "nonnegative orbit gain")
                plain[length] += edge_squares
                gain[length] += edge_squares - signed
    require(counts == {j: 20*j**3 + 10*j for j in range(1, DIAMETER + 1)},
            "all diameter shells")

    # On the first two shells compare literal orbit grouping, using instead w5=0.
    groups = {}
    for coords in product(range(-2, 3), repeat=4):
        winding = (*coords, 0)
        if winding == (0,)*5 or max(winding)-min(winding) > 2:
            continue
        orbit = []
        for _ in range(5):
            orbit.append(tuple(x-winding[-1] for x in winding))
            winding = rotate(winding)
        require(len(set(orbit)) == 5, "nonzero cyclic orbit has length five")
        representative = min(orbit)
        ell = coords[2] - coords[3]
        groups.setdefault(representative, []).append((-1)**(ell % 2) * ell**2)
    for representative, coefficients in groups.items():
        _, unsigned, signed = winding_data(representative)
        require(len(coefficients) == 5 and sum(map(abs, coefficients)) == unsigned
                and abs(sum(coefficients)) == signed, "literal orbit and spin comparison")

    plain_sum = sum(Fraction(125*value, length**4) for length, value in plain.items())
    gain_sum = sum(Fraction(125*value, length**4) for length, value in gain.items())
    require(Fraction("21.6736492738422") < plain_sum < Fraction("21.6736492738424"),
            "finite unsigned shell")
    require(Fraction("2.9669047269784") < gain_sum < Fraction("2.9669047269785"),
            "finite positive orbit gain")
    print(f"diameter {DIAMETER}: {sum(counts.values())} windings, {sum(counts.values())//5} orbits")
    print(f"finite unsigned moment = {rational(plain_sum).str(16)}")
    print(f"finite orbit moment = {rational(plain_sum-gain_sum).str(16)}")
    print(f"finite orbit gain = {rational(gain_sum).str(16)}")
    print(f"finite orbit gain fraction digest = {sha256(str(gain_sum).encode()).hexdigest()}")
    return plain_sum, gain_sum


def check_curvature(pi, coupling):
    wall = load("ch39-serre-integer-wall-haar-curvature.py")
    drift_replay = load("ch39-two-fixed-mass-short-line-restoring-force.py")
    light = sum(dim*q**2*n0 for q, dim, n0, _ in wall["FIELDS"])
    heavy = sum(dim*q**2*n1 for q, dim, _, n1 in wall["FIELDS"])
    fermion = 8 * sum(dim*q**2 for q, dim, _, _ in wall["FIELDS"])
    require((light, heavy, fermion) == (60, 1194, 960), "original charge-square moments")
    plain, _ = wall["moments"](pi)
    require(arb("21.76656591669446") < plain < arb("21.76656591669449"), "Ewald S enclosure")
    cutoff = 10**6
    # Average ell^2 = q*/2 on each diameter shell. Apply
    # 1 - B_beta(q*) <= beta^2 pi^2 q*/3 inside and use the absolute tail outside.
    mass_loss = ((coupling*pi)**2 / 3 *
                 (40*(1+arb(cutoff).log()) + 20*arb(5)/4) + wall["diameter_tail"](cutoff))
    require(mass_loss < arb("4.51e-11"), "all-scale heavy scalar loss")
    finite_plain, finite_gain = winding_sums()
    gain = rational(finite_gain)
    k = 3 / (2*arb(5).sqrt()*pi**6)
    k_lower = k*((light+heavy-fermion)*plain - heavy*mass_loss + fermion*gain)
    k_upper = k*((light+heavy+fermion)*plain - fermion*gain)
    # Recheck the rational absolute drift certificate for this radius and field table.
    drift_replay["main"]()
    require(arb("2.406313e-8")+arb("4.94351e-10") < arb(DRIFT), "sum of drift terms")
    require(k_lower-arb(DRIFT) > arb(LOWER) and k_upper+arb(DRIFT) < arb(UPPER),
            f"C5 curvature bracket: {k_lower}, {k_upper}")
    print(f"zero-angle lower estimate = {k_lower.str(16)}")
    print(f"zero-angle upper estimate = {k_upper.str(16)}")
    print(f"{LOWER} < F''(d), F'(d)/d < {UPPER} on the certified short line")

    # Replace S by S_13 in the lower estimate and certify every constant rationally.
    _, pi_hi = drift_replay["pi_bounds"]()
    sqrt_scale = 10**12
    sqrt_hi = Fraction(isqrt(5*sqrt_scale**2)+1, sqrt_scale)
    beta = Fraction(1, 20_000_000)
    loss_hi = ((beta*pi_hi)**2 / 3 *
               (40*(1+drift_replay["log_million_upper"]()) + 25)
               + Fraction(40, cutoff**2) + Fraction(10, cutoff**4))
    require(loss_hi < Fraction("4.51e-11"), "rational heavy scalar loss")
    numerator = (light+heavy-fermion)*finite_plain + fermion*finite_gain - heavy*loss_hi
    require(numerator > 0, "positive rational numerator")
    shell_lower = 3*numerator / (2*sqrt_hi*pi_hi**6)
    require(shell_lower-Fraction(DRIFT) > Fraction("6.43355"), "Ewald-free rational lower bound")
    print("rational shell alone: F''(0), F''(d), F'(d)/d > 6.43355")


def free_cyclic_response(s):
    weight = 7 * (3*s/2).exp()
    return (weight-6)/(weight+12)


def routed_required(routed, phase, d, coupling, pi):
    # log Z/N is convex in the two real coordinates of the complex input.
    # Bound its directional derivative by two affine secants along W'(d).
    rotation = acb(0, 2*pi*d).exp()
    w = phase*(rotation-1)/coupling
    step = arb("1e-18")
    increment = step * phase * acb(0, 2*pi) * rotation / coupling
    marks = routed["MARKS"]
    log_trace = routed["log_trace"]
    center = log_trace(marks, arb(1), w)
    backward = (center-log_trace(marks, arb(1), w-increment))/step
    forward = (log_trace(marks, arb(1), w+increment)-center)/step
    return coupling**2 * backward.union(forward)/d


def check_zeros(pi, coupling):
    clock = load("ch39-native-clock-interference-stationarity.py")
    prime = load("ch39-two-clocks-prime-phases.py")
    mirrors = load("ch39-nineteen-shell-gibbs-mirrors.py")
    routed = load("ch39-routed-actual-zero-trial.py")
    weights = mirrors["shell_multiplicities"]()
    require(weights == (7, 6, 6), "fixed shell spectrum")
    theta244, theta724, theta804 = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    first_speed = (theta724-theta244)/(2*pi)
    difference_speed = (theta804-theta724)/(2*pi)
    show = clock["strict_interval"]
    lower, upper = arb(LOWER), arb(UPPER)
    temperature = arb(29)/21

    findings = {}
    labels = ("bare", "native_phase", "p2_two_arm", "free_two_arm", "haar_T1",
              "fixed_p2_C3_T1", "free_C3_T29_21", "fixed_p23_609")
    for _, n, _, height, u, d in clock["clock_inputs"](prime, first_speed, difference_speed):
        require(0 < abs(d) < arb(RADIUS), f"certified short line at {n}")
        t = abs(d)
        s = 2*(pi*t).sin()/coupling
        force = 2*pi*coupling*(pi*t).cos()/t
        phase2 = height*arb(2).log()
        phase3 = height*arb(3).log()
        phase = (acb(0, phase2).exp() + acb(0, phase3).exp())/2
        _, shell_slope = mirrors["partition"](phase2, d, weights, pi, coupling)
        required = (
            arb(0),
            -2*pi*coupling*(2*pi*(u+d)).sin()/d,
            -2*pi*coupling*(phase2+2*pi*d).sin()/d,
            force,
            force*s.bessel_i(1)/s.bessel_i(0),
            coupling**2*shell_slope/d,
            force*free_cyclic_response(s/temperature),
            routed_required(routed, phase, d, coupling, pi),
        )
        findings[n] = {}
        for label, value in zip(labels, required, strict=True):
            if value < lower:
                status = "excluded_below"
            elif value > upper:
                status = "excluded_above"
            else:
                require(lower < value < upper, f"unambiguous comparison: {n}/{label}")
                status = "open"
            findings[n][label] = status
            print(f"{n} {label} {show(value, 5)} {status}", flush=True)

    require(len(findings) == 6, "six actual numbered ordinates")
    require({n for n, row in findings.items() if row["bare"] == "open"} == set(),
            "bare matter excludes six")
    for label in ("haar_T1", "fixed_p2_C3_T1", "free_C3_T29_21"):
        require({n for n, row in findings.items() if row[label] != "open"} == OUTER,
                f"outer exclusions: {label}")
    require(findings[LOW_PLUS]["fixed_p2_C3_T1"] == "open", "fixed p2 C3 low positive case")
    print("completed all six finite counts, sign isolations, and stiffness comparisons")


def main():
    ctx.prec, ctx.threads = 192, 1
    pi, coupling = arb.pi(), arb(10**9)/(2*10**16)
    check_curvature(pi, coupling)
    check_zeros(pi, coupling)


if __name__ == "__main__":
    main()
