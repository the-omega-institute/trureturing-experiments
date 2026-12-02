"""Certify the model tolerance, numerical constants, and a finite prefix of events."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
BASELINE = "ch39-periodic-scalars-actual-zero-angle-tolerance.py"
BASELINE_SHA256 = "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79"
EVENTS = 128


def verify_model():
    path = HERE / BASELINE
    if sha256(path.read_bytes()).hexdigest() != BASELINE_SHA256:
        raise RuntimeError("unexpected periodic-scalar tolerance source")
    baseline = run_path(str(path))
    require = baseline["require"]
    for name, digest in baseline["SOURCES"].items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"unexpected source {name}")
    shifts, flat_tail, pair_error = baseline["fixed_model"]()
    baseline["verify_windows"](shifts, flat_tail, pair_error)

    source = run_path(str(HERE / baseline["WINDING"]))
    family = source["FAMILY"]
    gauge_indices = source["gauge_indices"]
    exact = source["exact"]
    moments = tuple(sum(q**2 * gauge_indices(q, color, weak)[index]
                        for q, color, weak in family) for index in range(3))
    doublet = gauge_indices(3, 1, 2)
    # Dirac heat coefficients use four times the scalar majorant.
    # Dirac beta is 4/3, scalar beta is 1/3. Include all copies.
    branch_moments = tuple(Fraction(25, 3) * moment + 24 * weight
                           for moment, weight in zip(moments, doublet, strict=True))
    unshifted_tail = run_path(str(HERE / baseline["CROSSING"]))["flat_tail"]
    theta_ceiling = 1 + unshifted_tail(arb(159885))
    require(theta_ceiling < arb("1.000001"), "uniform bound on the free heat trace")
    c = (arb(2 * 10**16) / 1000)**2
    pair_moment = max(left + right for left, right in combinations(branch_moments, 2))
    spread_coefficient = exact(pair_moment) * c * theta_ceiling / (2 * arb.pi())
    require(spread_coefficient < arb("2.6454e28"), "quadratic spread coefficient")
    print("Quadratic spread coefficient upper bound:", spread_coefficient.str(19))
    return require, spread_coefficient


def finite_event_counts(period, half_width, require):
    # Exact dyadic outer endpoints. Equal inclusive strip counts exclude all
    # zeros in the interior, which strictly contains the target closed window.
    denominator = 2**56
    last_count = None
    min_count = None
    for event in range(1, EVENTS + 1):
        height = event * period
        left_tick = ((height - half_width) * denominator).floor().unique_fmpz()
        right_tick = ((height + half_width) * denominator).ceil().unique_fmpz()
        require(left_tick is not None and right_tick is not None,
                f"cannot resolve dyadic endpoints for event {event}")
        left = (arb(left_tick) - 1) / denominator
        right = (arb(right_tick) + 1) / denominator
        require(left < height - half_width < height + half_width < right,
                f"incorrect enclosure for event {event}")
        below, above = left.zeta_nzeros().unique_fmpz(), right.zeta_nzeros().unique_fmpz()
        require(below is not None and below == above, f"unexpected zeros at event {event}")
        if event in {1, 4, 7, 10, EVENTS}:
            print(f"event {event}: t={height.str(22)}, both outer counts {below}")
        if last_count is not None:
            gap = int(below - last_count)
            min_count = gap if min_count is None else min(min_count, gap)
        last_count = below
    print(f"Events checked: {EVENTS}; empty windows: {EVENTS}")
    print(f"Minimum count difference between consecutive events in the prefix: {min_count}")


def main():
    ctx.prec, ctx.threads = 256, 1
    require, spread_coefficient = verify_model()
    two_pi = 2 * arb.pi()
    angles = [(1 - arb(distance) / 1734).acos() for distance in (244, 724, 804)]
    first_rate = (angles[1] - angles[0]) / two_pi
    rate = (angles[2] - angles[1]) / two_pi
    period = 1 / rate
    delta = arb("1.55e-14")
    half_width = delta / rate
    require(arb("112.85144140121300") < period < arb("112.85144140121301"),
            "Wilson period")
    require(2 * half_width < 1 / (2 * first_rate), "at most one bad height")
    require(105 * delta**2 < arb("2.522626e-26"), "fixed band energy bound")
    require(4 / two_pi - arb(".5") > arb(".1366"), "shrinking window coefficient")
    require((spread_coefficient * (4 * rate)**2) < arb("3.324e25"),
            "shrinking window spread bound")
    require(105 * (4 * rate)**2 < arb(".132"), "shrinking window energy bound")
    require(arb("17.96086") < (period - 2 * half_width) / two_pi < arb("17.96087"),
            "ordinal gap coefficient")
    print("First clock rate [turns/height]:", first_rate.str(25))
    print("Wilson rate and period:", rate.str(25), period.str(25))
    print("Half-width at delta=1.55e-14:", half_width.str(22))
    print("log log t required for 4/log log t to fit the fixed band:", (4 / half_width).str(22))
    print("Shrinking window leading lower count coefficient:", (4 / two_pi - arb(".5")).str(21))
    print("Shrinking window spread and energy coefficients:",
          (spread_coefficient * (4 * rate)**2).str(20), (105 * (4 * rate)**2).str(20))
    print("Fixed-band ordinal gap leading coefficient:", ((period - 2 * half_width) / two_pi).str(23))
    finite_event_counts(period, half_width, require)


if __name__ == "__main__":
    main()
