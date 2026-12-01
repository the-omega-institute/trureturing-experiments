#!/usr/bin/env python3
"""Validated one-loop SM+6L+6E running at the certified rank-nine crossing."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ctx.prec = 144
ctx.cap = 6
HERE = Path(__file__).resolve().parent
SPECTRUM = "ch39-six-short-pairs-bulk-higgs-gauge-witness.py"
SMDR = "ch39-shell-gw-smdr-quartic.py"
HASHES = {
    SPECTRUM: "86fc1a905aa5cbab8d205a2c1067e7073b94b05f51d5a0ce8a3b839daf44c74d",
    SMDR: "6f1fdeb2a783389f82036c6d5b6955671b3c9d22110a777c706ad325be0af4a6",
}
LOOP = 16 * arb.pi() ** 2
GAUGE_CENTER = ("0.467453", "0.63811", "1.0583")
GAUGE_LOW = ("0.467426", "0.63808", "1.0553")
GAUGE_HIGH = ("0.467480", "0.63814", "1.0613")
TOP_CENTER = "0.8616"
TOP_LOW = "0.8573"
TOP_HIGH = "0.8659"
# These are bounds on sums of squared singular values, not on individual Yukawas.
U_LIGHT = arb("0.000011")
D_LIGHT = arb("0.00020")
E_LIGHT = arb("0.00017")
TRACE_LIGHT = arb("0.00081")
TRACE4_LIGHT = arb("0.00000015")
QUARTIC_CAP = arb("0.104")
LAMBDA_FORCE = 4 * QUARTIC_CAP * TRACE_LIGHT + 2 * TRACE4_LIGHT


def box(lower, upper):
    return arb(lower).union(arb(upper))


def inside(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def print_limits(label, value):
    print(label, value.lower().str(13), "to", value.upper().str(13))


def load_pinned(name):
    source = HERE / name
    assert sha256(source.read_bytes()).hexdigest() == HASHES[name], source
    return run_path(str(source))


def smdr_boundary(smdr):
    # Martin and Robertson, eq. (1.11). Fields follow the pinned adapter's order.
    benchmark = (
        "1.1636241", "0.64765961", "0.35853877", "0.93480082",
        "0.015480097", "0.0099944422", "0.12603842", "0.0033820038",
        "0.00029094484", "0.0000067227779", "0.000014609792",
        "0.00058837986", "0.0000027929820",
    )
    step = (arb(1000) / arb("173.1")).log() / LOOP / 64
    boundaries = {}
    for label, order in (("SMDR", 5), ("SM one-loop conversion", 1)):
        state = list(map(arb, benchmark))
        beta = smdr["evaluator"](order)
        for _ in range(64):
            state = smdr["advance"](beta, state, step)
        boundaries[label] = state[6]
        print(label, "lambda(1 TeV) =", state[6].str(12))
    inside(boundaries["SMDR"], "0.096274700", "0.096274704")
    inside(boundaries["SM one-loop conversion"], "0.0955381452", "0.0955381456")
    return boundaries


def schedule(spectrum):
    spectrum["main"]()
    winding, h_bounds, crossing_bounds = spectrum["REFERENCE_INTERVALS"][1]
    assert winding == 26
    assert spectrum["COUPLINGS"] == tuple(map(spectrum["F"], GAUGE_CENTER))
    ratios = spectrum["check_phase_box"](winding, spectrum["F"](22, 7))
    assert ratios == {"E": (24, 28), "L": (25, 27)}
    mass = box(*h_bounds)
    crossing = box(*crossing_bounds)
    mu0 = spectrum["MU0"]
    b = tuple(arb(str(value)) for value in spectrum["SM_B"])
    increments = {
        "L": (arb(6) / 5, arb(2), arb(0)),
        "E": (arb(12) / 5, arb(0), arb(0)),
    }  # Three copies at each split threshold.
    previous = arb(0)
    segments = []
    for ratio, name in sorted((r, name) for name, pair in ratios.items() for r in pair):
        assert ratio.denominator == 1
        threshold = ratio.numerator * mass
        print(name, "three Dirac copies at", threshold.str(13), "GeV")
        next_time = (threshold / mu0).log() / LOOP
        segments.append((next_time - previous, b, 32))
        previous = next_time
        b = tuple(base + extra for base, extra in zip(b, increments[name]))
    end = (crossing / mu0).log() / LOOP
    assert end < arb("0.104")
    assert all(duration > 0 for duration, _, _ in segments)
    assert end > previous
    segments.append((end - previous, b, 256))
    return mass, crossing, segments


def inverse_squares(couplings):
    return [1 / arb(value) ** 2 for value in couplings]


def check_comparison_conditions(segments):
    g_lower = list(map(arb, ("0.21", "0.38", "0.42")))
    g_upper = list(map(arb, ("0.44", "0.44", "1.13")))
    # The two gauge corners bound the full box. In each stage D_i=1/g_i^2 is affine.
    for couplings in (GAUGE_LOW, GAUGE_HIGH):
        d = inverse_squares(couplings)
        for duration, b, _ in segments:
            end = [di - 2 * bi * duration for di, bi in zip(d, b)]
            for a, z, lo, hi in zip(d, end, g_lower, g_upper):
                assert lo < 1 / a.union(z) < hi
            d = end

    top_cap = arb("0.76")
    assert arb(TOP_HIGH) ** 2 < top_cap
    assert arb("0.00316") ** 2 + arb("0.00000629") ** 2 < U_LIGHT
    assert sum(arb(y) ** 2 for y in ("0.01410", "0.000271", "0.0000137")) < D_LIGHT
    lepton_initial = sum(arb(y) ** 2 for y in ("0.010103", "0.00059478", "0.0000028233"))
    assert lepton_initial < arb("0.000103")
    assert 3 * (U_LIGHT + D_LIGHT) + E_LIGHT < TRACE_LIGHT
    assert 3 * (U_LIGHT ** 2 + D_LIGHT ** 2) + E_LIGHT ** 2 < TRACE4_LIGHT
    colored_gauge = 9 * g_lower[1] / 4 + 8 * g_lower[2]
    assert colored_gauge > 9 * top_cap / 2 + TRACE_LIGHT
    assert colored_gauge > 3 * top_cap + TRACE_LIGHT + 3 * D_LIGHT / 2
    grow_leptons = 2 * (3 * top_cap + TRACE_LIGHT + 3 * E_LIGHT / 2)
    assert lepton_initial * (grow_leptons * arb("0.104")).exp() < E_LIGHT
    # On the comparison region the quartic beta increases with g2^2 and gY^2.
    hypercharge_lower = 3 * g_lower[0] / 5
    assert 9 * QUARTIC_CAP < 3 * (3 * g_lower[1] + hypercharge_lower) / 4
    assert 3 * QUARTIC_CAP < 3 * (g_lower[1] + hypercharge_lower) / 4


def rhs(b, top_force, lambda_force):
    def beta(state):
        d1, d2, d3, x, lam = state
        g1, weak, color = (1 / d for d in (d1, d2, d3))
        hyper = 3 * g1 / 5
        top_gauge = 17 * g1 / 20 + 9 * weak / 4 + 8 * color
        gauge4 = 3 * (2 * weak ** 2 + (weak + hyper) ** 2) / 8
        dx = 2 * x * (9 * x / 2 - top_gauge + top_force)
        dl = 24 * lam ** 2 + (12 * x - 9 * weak - 3 * hyper) * lam - 6 * x ** 2
        return [state[0] * 0 - 2 * bi for bi in b] + [dx, dl + gauge4 + lambda_force]
    return beta


def advance(coefficients, beta, state, step):
    # Strict Picard inclusion, followed by a fifth-order interval Taylor remainder.
    pads = ("0.05", "0.05", "0.05", "0.018", "0.008")
    slopes = beta([value + arb(0, pad) for value, pad in zip(state, pads)])
    assert all(abs(step * slope) < arb(pad) for slope, pad in zip(slopes, pads))
    tube = [value + arb(0).union(step) * slope for value, slope in zip(state, slopes)]
    inside(tube[3], "0.27", "0.77")
    inside(tube[4], "-0.04", "0.104")
    coefficients_at_start = coefficients(beta, state, 4)
    coefficients_on_tube = coefficients(beta, tube, 5)
    result = []
    for row, remainder in zip(coefficients_at_start, coefficients_on_tube):
        value = remainder[5]
        for term in reversed(row):
            value = term + step * value
        result.append(value)
    return result


def integrate(coefficients, segments, couplings, top, lam, top_force=0, lambda_force=0):
    state = inverse_squares(couplings) + [arb(top) ** 2, lam]
    for duration, b, steps in segments:
        beta = rhs(b, top_force, lambda_force)
        dt = duration / steps
        for _ in range(steps):
            state = advance(coefficients, beta, state, dt)
    return state


def bounds(coefficients, segments, gauge, top, lam):
    # Launch a scalar lower and upper quartic solution with bounding top paths.
    lower = integrate(coefficients, segments, gauge[0], top[1], lam[0],
                      TRACE_LIGHT, -LAMBDA_FORCE)
    upper = integrate(coefficients, segments, gauge[1], top[0], lam[1], 0, LAMBDA_FORCE)
    assert lower[4] < upper[4]
    return lower[4].union(upper[4])


def main():
    if not __debug__:
        raise SystemExit("Run without -O to execute the certificate")
    smdr = load_pinned(SMDR)
    coefficients = smdr["coefficients"]
    mass, crossing, segments = schedule(load_pinned(SPECTRUM))
    check_comparison_conditions(segments)
    boundaries = smdr_boundary(smdr)
    central_lam = boundaries["SMDR"]
    center_gauge = (GAUGE_CENTER, GAUGE_CENTER)
    center_top = (TOP_CENTER, TOP_CENTER)
    top_only = integrate(coefficients, segments, GAUGE_CENTER, TOP_CENTER, central_lam)
    for inverse in top_only[:3]:
        inside(1 / inverse, "0.42684415", "0.42684418")
    print("mu* GeV =", crossing.str(15), "top-only yt =", top_only[3].sqrt().str(10))
    print("top-only lambda(mu*) =", top_only[4].str(12))
    inside(top_only[4], "-0.005912269", "-0.005912267")
    central = bounds(coefficients, segments, center_gauge, center_top, (central_lam, central_lam))
    pure_sm_lam = boundaries["SM one-loop conversion"]
    pure_sm = bounds(coefficients, segments, center_gauge, center_top, (pure_sm_lam, pure_sm_lam))
    gauge_box = bounds(coefficients, segments, (GAUGE_LOW, GAUGE_HIGH), center_top,
                       (central_lam, central_lam))
    top_box = bounds(coefficients, segments, center_gauge, (TOP_LOW, TOP_HIGH),
                     (central_lam, central_lam))
    # A deterministic bracket covering the three earlier Chapter 39 SMDR lambda values.
    lambda_box = (arb("0.09570"), arb("0.09866"))
    joint_box = bounds(coefficients, segments, (GAUGE_LOW, GAUGE_HIGH),
                       (TOP_LOW, TOP_HIGH), lambda_box)
    positive_corner = bounds(coefficients, segments, (GAUGE_HIGH, GAUGE_HIGH),
                             (TOP_LOW, TOP_LOW), (lambda_box[1], lambda_box[1]))
    for label, value, lo, hi in (
        ("full SM Yukawas central", central, "-0.005968", "-0.005875"),
        ("one-loop SM boundary conversion", pure_sm, "-0.006934", "-0.006841"),
        ("gauge box", gauge_box, "-0.006642", "-0.005206"),
        ("top box", top_box, "-0.009468", "-0.002455"),
        ("joint deterministic box", joint_box, "-0.010914", "0.001363"),
        ("joint high-lambda corner", positive_corner, "0.001270", "0.001363"),
    ):
        inside(value, lo, hi)
        print_limits(label + " lambda(mu*) =", value)

    # Test the IR boundary required by lambda(mu*)=0 at the central gauge/top data.
    low_lam, high_lam = arb("0.1006"), arb("0.1010")
    assert bounds(coefficients, segments, center_gauge, center_top, (low_lam, low_lam)) < 0
    assert bounds(coefficients, segments, center_gauge, center_top, (high_lam, high_lam)) > 0
    print("lambda(1 TeV) required for lambda(mu*)=0 is in (0.1006, 0.1010)")

    # The counterterm is quoted only in a tree-level weak-scale normalization.
    vev = (arb(2).sqrt() * arb("1.1663787e-5")) ** (-arb(1) / 2)
    target_pole_at_tree_level = arb("125.1")
    mass_squared = mass ** 2
    mass_shift = -mass_squared - target_pole_at_tree_level ** 2 / 2
    inside(mass_squared, "15514.854271", "15514.854273")
    inside(mass_shift, "-23339.859273", "-23339.859271")
    print("tree reference v [GeV] =", vev.str(10), "m_eff^2 [GeV^2] =",
          (-target_pole_at_tree_level ** 2 / 2).str(10))
    print("tree reference delta m^2 [GeV^2] =", mass_shift.str(11),
          "lambda(weak) =", (target_pole_at_tree_level ** 2 / (2 * vev ** 2)).str(10))


if __name__ == "__main__":
    main()
