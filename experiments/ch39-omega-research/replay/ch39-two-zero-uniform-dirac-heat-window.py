#!/usr/bin/env python3
"""Certify the extrema over common proper-time windows for two fixed holonomies."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_REVISION = "bfa30d145d9588807edfede935a01ae6959d29e3"
SOURCE = "ch39-two-actual-native-dirac-determinant-thresholds"
SOURCE_HASHES = {
    SOURCE + ".md": "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
    SOURCE + ".py": "a7dae40fa10537d3638f2ea82fa7b7f32dfb435d61d4c00eddf78fe7c239abb2",
    "ch39-two-zero-one-loop-reference-cancellation.md":
        "d454e719cb7f6a77e70f7416407866c17b2ef15d16d4353f224a17b6cc790e73",
}
SOURCE_FULL_SHIFT_E18 = {
    99596: (-4258466798763675, -4258466798763674),
    4194321: (-3827257239018532, -3827257239018531),
}
WEIGHTS = {1: 46, 4: -67, -3: 44, -6: -23}
ABS_WEIGHT = sum(abs(w) for w in WEIGHTS.values())
BOX = 5


def verified_source():
    for name, digest in SOURCE_HASHES.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ArithmeticError(f"source SHA-256 mismatch: {name}")
    return runpy.run_path(str(HERE / (SOURCE + ".py")))


source = verified_source()
rational = source["rational"]
require = source["require"]
outward = source["outward"]
shell_tail = source["lattice_shell_tail"]


def projection_and_boundary(pi):
    row = (-115, 333, -218)
    beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    require(sum(row) == sum(a*b for a, b in zip(row, beta, strict=True)) == 0,
            "projection must annihilate the common coupling and the SM slope")
    expected = defaultdict(Fraction)
    for color, weak, charge, flavor_sign in source["FIELDS"].values():
        traces = (Fraction(color*weak*charge**2, 60),
                  Fraction(color, 2) if weak == 2 else 0,
                  Fraction(weak, 2) if color == 3 else 0)
        r = charge*flavor_sign
        # The two phases are exact coordinate swaps in the source metric.
        expected[1 if r == -2 else r] += sum(a*b for a, b in zip(row, traces, strict=True))/3
    require(expected == WEIGHTS and sum(WEIGHTS.values()) == 0,
            "trace weights or pointwise reference cancellation changed")
    couplings = (rational(467453, 10**6), rational(63811, 10**5), rational(10583, 10**4))
    return sum(a*4*pi/g**2 for a, g in zip(row, couplings, strict=True))/333


def positive_coverage(function, left, right):
    """Require positivity on every point of a closed interval by subdivision."""
    pending = [(left, right, 0)]
    lower_bounds = []
    while pending:
        lo, hi, depth = pending.pop()
        value = function(lo.union(hi))
        if value > 0:
            lower_bounds.append(value.lower())
        else:
            require(depth < 16, f"could not certify sign on {lo.union(hi)}")
            mid = (lo+hi)/2
            pending.extend(((lo, mid, depth+1), (mid, hi, depth+1)))
    return len(lower_bounds), min(lower_bounds)


def integrate(function, cuts):
    result = arb(0)
    for left, right in zip(cuts, cuts[1:]):
        part = acb.integral(function, left, right,
                            abs_tol=arb(2)**-72, rel_tol=arb(2)**-72)
        require(part.is_finite() and part.imag.contains(0) and part.real.rad() < arb(2)**-66,
                f"quadrature failed on [{left}, {right}]")
        result += part.real
    return result


def certify_window(phases, pi):
    h, switch, end = (arb(2)**power for power in (-9, -4, 5))
    turn_start, turn_end = rational(5, 8), rational(5, 4)
    c, half = rational(3, 20), rational(1, 2)
    k, poisson = 2*pi*arb(3).sqrt(), rational(3, 5).sqrt()/(4*pi)
    gauss, normalization = 4*pi**2, 333*pi
    lattice = tuple(product(range(-BOX, BOX+1), repeat=2))

    dual = defaultdict(arb)
    for i, j in lattice:
        # Pair n,-n and skip the diagonal, where all characters agree exactly.
        if i != j and (i > 0 or (i == 0 and j > 0)):
            rate_word = 2*(i*i+j*j)-i*j
            dual[rate_word] += 2*sum(WEIGHTS[r]*(2*(i*x+j*y)).cos_pi()
                                     for r, (x, y) in phases.items())
    require(min(dual) == 2, "unexpected first nonzero dual shell")
    first_rate = rational(1, 5)
    dual_terms = {z: (value, rational(z, 10)) for z, value in dual.items()}
    dual_tail = 8*ABS_WEIGHT*shell_tail(c/switch, 0, BOX+1)
    # For t <= switch all rate gaps are positive after division by the first shell.
    uv_margin = dual[2] - sum(abs(value)*(-(rate-first_rate)/switch).exp()
                              for z, (value, rate) in dual_terms.items() if z != 2)
    uv_margin -= (first_rate/switch).exp()*dual_tail
    require(uv_margin > 0, "dual series may fail to be positive below the switch")

    momenta = {}
    for r, (x, y) in phases.items():
        require(abs(x) < half and abs(y) < half, "expected centered phases")
        momenta[r] = {(i, j): gauss*(4*((i+x)**2+(j+y)**2)+2*(i+x)*(j+y))/3
                      for i, j in lattice}
    ground = momenta[-6][0, 0]
    require(ground > 0 and gauss*(BOX+1-half)**2 > ground, "missing spectral gap")
    ground_weight = WEIGHTS[-6]
    shifted = tuple((WEIGHTS[r], eigenvalue-ground)
                    for r, levels in momenta.items() for m, eigenvalue in levels.items()
                    if (r, m) != (-6, (0, 0)))
    require(all(rate > 0 for _, rate in shifted), "ground state is not the unique minimum")

    def direct_tail(t):
        return 8*ABS_WEIGHT*shell_tail(gauss*t, half, BOX+1)

    def shifted_tail(t):
        return (ground*t).exp()*direct_tail(t)

    sign_error = arb(0, shifted_tail(switch).upper())

    def shifted_series(t):
        return ground_weight + sum(w*(-rate*t).exp() for w, rate in shifted) + sign_error

    # For q >= 0, q exp(-qt) <= (2/u) exp(-qu/2) for t >= u > 0.
    derivative_error = arb(0, (2*shifted_tail(turn_start/2)/turn_start).upper())

    def negative_derivative(t):
        return sum(w*rate*(-rate*t).exp() for w, rate in shifted) + derivative_error

    positive_boxes, direct_margin = positive_coverage(shifted_series, switch, turn_start)
    derivative_boxes, derivative_margin = positive_coverage(negative_derivative, turn_start, turn_end)
    ir_margin = -ground_weight - sum(w*(-rate*turn_end).exp() for w, rate in shifted if w > 0)
    ir_margin -= shifted_tail(turn_end)
    require(ir_margin > 0, "positive terms might outlast the negative ground state")

    lo, hi = turn_start, turn_end
    for _ in range(50):
        mid = (lo+hi)/2
        sign = shifted_series(mid)
        if sign > 0:
            lo = mid
        elif sign < 0:
            hi = mid
        else:
            raise ArithmeticError(f"could not bracket the unique crossing at {mid}")
    pivot = (lo+hi)/2
    require(pivot < 1, "unexpected integration cuts")

    def dual_integrand(t, analytic):
        if analytic and not t.real > 0:
            return acb("nan")
        series = sum(value*(-rate/t).exp() for value, rate in dual_terms.values())
        return poisson*(k*t).coth()*series/(normalization*t**2)

    def direct_integrand(t, analytic):
        if analytic and not t.real > 0:
            return acb("nan")
        series = ground_weight + sum(w*(-rate*t).exp() for w, rate in shifted)
        return (k*t).coth()*(-ground*t).exp()*series/(normalization*t)

    short = integrate(dual_integrand, [arb(2)**power for power in range(-9, -3)])
    before = integrate(direct_integrand, [switch, rational(1, 8), rational(1, 4), half, pivot])
    after = integrate(direct_integrand, [pivot, *(arb(2)**power for power in range(6))])

    q = (-c/h).exp()
    uv_error = 8*ABS_WEIGHT*poisson*q/(normalization*(1-q)**2) * (
        1/c + (1+c/h)/(k*c**2))
    dual_error = (switch-h)*poisson*(k*h).coth()*dual_tail/(normalization*h**2)
    direct_error = (end-switch)*(k*switch).coth()*direct_tail(switch)/(normalization*switch)
    theta_bound = (sum(abs(WEIGHTS[r])*(-level*switch).exp()
                       for r, levels in momenta.items() for level in levels.values())
                   + direct_tail(switch))
    ir_error = (k*end).coth()*theta_bound*(-ground*(end-switch)).exp()/(normalization*end*ground)
    crossing_error = (hi-lo)*abs(shifted_series(lo.union(hi)))*(-ground*lo).exp() * (
        (k*lo).coth()/(normalization*lo))
    before_error = uv_error + dual_error + direct_error + crossing_error
    after_error = ir_error + direct_error + crossing_error
    positive = short + before + arb(0, before_error.upper())
    negative = -after + arb(0, after_error.upper())
    require(positive > negative > 0, "negative total shift or positive late window unverified")
    return positive, negative, {
        "crossing_e15": outward(lo.union(hi), 10**15),
        "sign_margin_lower_e9": {"dual": outward(uv_margin, 10**9)[0],
                                "direct": outward(direct_margin, 10**9)[0],
                                "negative_derivative": outward(derivative_margin, 10**9)[0],
                                "negative_late": outward(ir_margin, 10**9)[0]},
        "subdivision_boxes": {"direct": positive_boxes, "negative_derivative": derivative_boxes},
        "analytic_error_upper_e24": {"early_mass": outward(before_error, 10**24)[1],
                                    "late_mass": outward(after_error, 10**24)[1]},
    }


def main():
    ctx.prec = 192
    ctx.threads = 1
    pi = arb.pi()
    boundary = projection_and_boundary(pi)
    rows = []
    for index in SOURCE_FULL_SHIFT_E18:
        height, height_certificate = source["actual_height"](index, pi)
        clocks = source["raw_clocks"](height, pi)
        phases = {r: source["centered_phase"](*clocks, r) for r in WEIGHTS}
        positive, negative, evidence = certify_window(phases, pi)
        full_shift = negative-positive
        old_shift = [rational(tick, 10**18) for tick in SOURCE_FULL_SHIFT_E18[index]]
        require(full_shift.overlaps(old_shift[0].union(old_shift[1])),
                "full-window sign or normalization disagrees with the source certificate")
        require(positive < rational(4323, 10**6) and positive+negative < rational(45, 10000)
                and boundary-positive > rational(365, 100),
                "the claimed uniform absolute integral or remaining mismatch is unverified")
        quantities = {"total_absolute_projected_integral": positive+negative,
                      "window_shift_min": -positive,
                      "window_shift_max": negative,
                      "full_window_shift": full_shift,
                      "window_mismatch_min": boundary-positive}
        rows.append({"index": index, "height_certificate": height_certificate, **evidence,
                     **{name + "_e15": outward(value, 10**15) for name, value in quantities.items()}})
    print(json.dumps({"source_revision_from_brief": SOURCE_REVISION, "source_sha256": SOURCE_HASHES,
                      "public_1TeV_SM_R_A_e15": outward(boundary, 10**15), "rows": rows},
                     sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
