"""Certify an affine count obstruction on the twelve endpoints of 81a588da.

Run with python3 -B in the replay directory. The original finite-prime
certificate is loaded only after checking its pinned SHA-256.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from types import ModuleType

from flint import acb, arb, ctx, __FLINT_VERSION__, __version__


SOURCE = Path(__file__).resolve().with_name("ch39-prime-only-window-endpoints.py")
SOURCE_SHA256 = "e9a7273a056fd864a6cd118676dd60995fc5dd23e0b88df70ee37619bfd40b50"
INPUT_COMMIT = "81a588da17e9cd5a853e626b0f7684c9b738598b"
COUNTS = (76288, 76288, 76289, 76289, 76289, 76289,
          76290, 76290, 76291, 76291, 76294, 76294)
ACTIVE = (0, 5, 8)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def as_arb(value):
    value = Q(value)
    return arb(value.numerator) / value.denominator


def load_certificate():
    source = SOURCE.read_bytes()
    require(sha256(source).hexdigest() == SOURCE_SHA256,
            "pinned finite-prime source hash mismatch")
    module = ModuleType("prime_certificate")
    exec(compile(source, str(SOURCE), "exec"), module.__dict__)
    return module


def finite_prime_replay(certificate, bits, cutoff, order, degree, depth):
    ctx.prec = bits
    ctx.threads = 1
    model = certificate.EulerMaclaurin(cutoff, order, degree)
    rows = [certificate.endpoint_count(model, label, as_arb(Q(num, den)), depth)
            for label, num, den in certificate.HEIGHTS]
    counts = tuple(row["N"] for row in rows)
    require(counts == COUNTS, "finite-prime endpoint counts differ from 81a588da")
    return {"bits": bits, "cutoff": cutoff, "primes": len(model.primes),
            "order_2K": 2 * order, "degree": degree, "initial_depth": depth,
            "counts": list(counts)}


def affine_certificate(xs, ys):
    """Three alternating residuals give the lower bound for every affine fit."""
    i, j, k = ACTIVE
    b = (ys[k] - ys[i]) / (xs[k] - xs[i])
    chord_a = ys[i] - b * xs[i]
    error = (chord_a + b * xs[j] - ys[j]) / 2
    a = chord_a - error
    residuals = [a + b * x - y for x, y in zip(xs, ys)]
    # The three active residuals are -E, +E, -E by the chord identities.
    # With Arb, independent evaluations of these identities have overlapping
    # radii, so strict inequalities are checked only at inactive points.
    require(error > 0, "invalid alternating sign")
    for p, residual in enumerate(residuals):
        if p not in ACTIVE:
            require(abs(residual) < error, f"inactive residual {p} exceeds E")
    return a, b, error, residuals


def slope_bounds(xs, ys, i, j):
    """Necessary strict slope bounds for floor(a + b*x) == y at i and j."""
    dx = xs[j] - xs[i]
    dy = ys[j] - ys[i]
    return (dy - 1) / dx, (dy + 1) / dx


def format_number(value):
    if isinstance(value, arb):
        return value.str(28, more=True)
    return str(value)


def describe_fit(labels, fit):
    a, b, error, residuals = fit
    return {"a": format_number(a), "b": format_number(b),
            "max_error": format_number(error), "bandwidth": format_number(2 * error),
            "active_points": [labels[i] for i in ACTIVE],
            "active_residual_signs": [-1, 1, -1],
            "residuals": {label: format_number(value)
                          for label, value in zip(labels, residuals)}}


def theta_main(t):
    pi = arb.pi()
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * pi.log() / 2
    return 1 + theta / pi


def nearest(value):
    shifted = value + arb(1) / 2
    result = shifted.floor().unique_fmpz()
    require(result is not None, f"rounding ambiguous: {value}")
    n = int(result)
    require(abs(value - n) < arb(1) / 2, f"half-integer not excluded: {value}")
    return n


def windows(counts):
    # Interior and exterior brackets must agree, so physical boundary
    # uncertainty cannot change the corresponding window difference.
    require(all(counts[i] == counts[i + 1] for i in range(0, 12, 2)),
            "a bracket is not constant at its endpoints")
    return [counts[4] - counts[3], counts[8] - counts[7]]


def main():
    certificate = load_certificate()
    labels = [label for label, _, _ in certificate.HEIGHTS]
    ts = [Q(num, den) for _, num, den in certificate.HEIGHTS]
    xs = [t - 58850 for t in ts]
    require(len(ts) == 12 and xs == sorted(set(xs)), "invalid endpoint input")
    replays = [
        finite_prime_replay(certificate, 128, 16384, 40, 52, 4),
        finite_prime_replay(certificate, 192, 32768, 24, 56, 6),
    ]

    # A separate FLINT counting routine cross-checks the finite-prime route.
    ctx.prec = 192
    times = [as_arb(t) for t in ts]
    independent_counts = [t.zeta_nzeros().unique_fmpz() for t in times]
    require(all(n is not None for n in independent_counts), "uncertain cross-check")
    require(tuple(map(int, independent_counts)) == COUNTS, "FLINT count mismatch")

    ys = list(map(Q, COUNTS))
    inner, _ = slope_bounds(xs, ys, 5, 8)
    _, outer = slope_bounds(xs, ys, 0, 11)
    require(inner == Q(1073741824, 601926509), "inner bound changed")
    require(outer == Q(3670016, 2097153), "outer bound changed")
    require(inner > outer, "inner and outer slopes overlap")
    all_pairs = [(i, j, *slope_bounds(xs, ys, i, j))
                 for i, j in combinations(range(len(xs)), 2)]
    strongest_lower = max(all_pairs, key=lambda pair: pair[2])
    strongest_upper = min(all_pairs, key=lambda pair: pair[3])
    rational_fit = affine_certificate(xs, ys)
    a, b, error, residuals = rational_fit
    require((a, b, error) == (Q(95723508685927, 1254773510),
                             Q(1073741824, 627386755),
                             Q(652847001, 1254773510)), "exact fit changed")
    require(error > Q(1, 2), "rational obstruction failed")
    require([residuals[i] for i in ACTIVE] == [-error, error, -error],
            "exact active identities failed")

    # Arb balls enclose the analytic loggamma branch on Re(z)>0.
    smooth = [theta_main(t) for t in times]
    residual_targets = [arb(n) - value for n, value in zip(COUNTS, smooth)]
    xs_arb = [as_arb(x) for x in xs]
    smooth_fit = affine_certificate(xs_arb, residual_targets)
    smooth_error = smooth_fit[2]
    require(as_arb(Q(52029025857554, 10**14)) < smooth_error
            < as_arb(Q(52029025857556, 10**14)), "smooth minimax bound changed")
    require(smooth_error > arb(1) / 2, "smooth obstruction failed")
    smooth_inner, _ = slope_bounds(xs_arb, residual_targets, 5, 8)
    _, smooth_outer = slope_bounds(xs_arb, residual_targets, 0, 11)
    require(smooth_inner > as_arb(Q(328, 1000))
            and smooth_outer < as_arb(Q(295, 1000)), "smooth slopes overlap")

    # Monotonicity on the full search interval, uniformly for all four
    # endpoint brackets. Then equal rounded values at both ends imply
    # constant rounded value throughout each bracket.
    pi = arb.pi()
    interval = arb((times[0] + times[-1]) / 2, (times[-1] - times[0]) / 2)
    derivative = (acb(arb(1) / 4, interval / 2).digamma().real - pi.log()) / (2 * pi)
    require(derivative > 0, "smooth count monotonicity not certified")
    natural = [nearest(value) for value in smooth]
    quarter = [nearest(value + arb(1) / 4) for value in smooth]
    original_windows = windows(COUNTS)
    natural_windows, quarter_windows = windows(natural), windows(quarter)
    require(original_windows == [0, 1], "original window counts changed")
    require(natural_windows == [1, 0], "natural smooth control changed")
    require(quarter_windows == original_windows and quarter != list(COUNTS),
            "post-hoc quarter-phase comparison changed")

    result = {
        "input_commit": INPUT_COMMIT, "source_sha256": SOURCE_SHA256,
        "python_flint": __version__, "flint": __FLINT_VERSION__,
        "finite_prime_replays": replays,
        "independent_zeta_nzeros": list(map(int, independent_counts)),
        "x_origin": 58850,
        "endpoints": [{"label": label, "t": str(t), "N": n,
                       "M": format_number(value), "round_M": r,
                       "round_M_plus_quarter": q}
                      for label, t, n, value, r, q
                      in zip(labels, ts, COUNTS, smooth, natural, quarter)],
        "rational_floor_slope_constraints": {
            "inner_lower_open": str(inner), "outer_upper_open": str(outer),
            "strongest_lower": str(strongest_lower[2]),
            "strongest_lower_pair": [labels[i] for i in strongest_lower[:2]],
            "strongest_upper": str(strongest_upper[3]),
            "strongest_upper_pair": [labels[i] for i in strongest_upper[:2]],
        },
        "rational_affine_fit": describe_fit(labels, rational_fit),
        "smooth_floor_slope_constraints": {
            "inner_lower_open": format_number(smooth_inner),
            "outer_upper_open": format_number(smooth_outer),
        },
        "smooth_affine_correction_fit": describe_fit(labels, smooth_fit),
        "smooth_derivative_whole_interval": format_number(derivative),
        "window_counts": {"finite_primes": original_windows,
                          "natural_round_M": natural_windows,
                          "post_hoc_round_M_plus_quarter": quarter_windows},
        "quarter_phase_endpoint_mismatches": [label for label, n, q
                                               in zip(labels, COUNTS, quarter) if n != q],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
