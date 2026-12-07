"""Exact gain feasibility and a compact retarded template with two control windows."""

from fractions import Fraction as Q
from itertools import combinations
from math import isclose
from pathlib import Path
from runpy import run_path


def feasible_interval(samples, rate):
    """Return inclusive lower and upper limits, or None for an empty gain set."""
    lower = upper = None
    for (time_i, template_i, read_i, error_i), (time_j, template_j, read_j, error_j) in (
        combinations(samples, 2)
    ):
        observed = read_i - read_j
        predicted = template_i - template_j
        allowance = error_i + error_j + rate * abs(time_i-time_j)
        if predicted == 0:
            if abs(observed) > allowance:
                return None
            continue
        left, right = sorted(((observed-allowance)/predicted, (observed+allowance)/predicted))
        lower = left if lower is None else max(left, lower)
        upper = right if upper is None else min(right, upper)
        if lower > upper:
            return None
    return lower, upper


def drift_envelope(samples, rate, gain, time):
    return max(
        reading - gain*template - bound - rate*abs(time-stamp)
        for stamp, template, reading, bound in samples
    )


def main():
    folder = Path(__file__).resolve().parent
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    rotation = run_path(str(folder / "ch39-signed-rotation-contrast.py"))
    sample_times = (Q(-9, 8), Q(1, 8), Q(11, 8))
    step = Q(1, 4000)
    radius = 40
    # Every source point lies in [-1,1]^3. The exact extra transverse delay
    # is nonnegative and at most 1/(radius-1). Include time differencing.
    assert sample_times[0] + step < -1
    assert sample_times[-1] - step - Q(1, radius-1) > 1
    template = []
    for time in sample_times:
        tides = [rotation["scaled_tide"](retarded["scaled_retarded_cross"], radius,
                                         float(time), 24, orientation, float(step))
                 for orientation in (1, -1)]
        assert isclose(tides[0], -tides[1], rel_tol=1e-10, abs_tol=1e-10)
        template.append(tides[0])
    assert template[0] == template[2] == 0
    assert template[1] < -1

    # Fix the normalized true template and give each window a synthetic
    # four-cell reading. The pulse spacing defines one unit on the drift clock.
    cells = rotation["CELLS"]
    templates = (Q(0), Q(1), Q(0))
    readings = (Q(1), Q(4), Q(2))
    errors = (Q(1, 10), Q(1, 5), Q(3, 10))
    samples = tuple(zip(map(Q, range(3)), templates, readings, errors))
    rate = Q(1, 2)
    interval = feasible_interval(samples, rate)
    assert interval == (Q(11, 5), Q(3))
    for gain in interval:
        for time, response, reading, bound in samples:
            drift = drift_envelope(samples, rate, gain, time)
            table = {(p, r): Q(p, 7) + Q(r, 3) + p*r*reading for p, r in cells}
            assert rotation["contrast"](table)/4 == reading
            table = {(p, r): table[p, r] - p*r*drift for p, r in cells}
            unit = {(p, r): p*r*response for p, r in cells}
            tolerance = dict.fromkeys(cells, bound)
            assert rotation["witness"](table, unit, tolerance, gain) is not None
        for a, b in combinations((Q(-1), Q(0), Q(1, 2), Q(2), Q(3)), 2):
            gap = drift_envelope(samples, rate, gain, a) - drift_envelope(samples, rate, gain, b)
            assert abs(gap) <= rate * abs(a-b)

    assert feasible_interval(samples, Q(269, 100))[0] > 0
    assert feasible_interval(samples, Q(27, 10))[0] == 0
    assert feasible_interval(samples[1:2], rate) == (None, None)
    repeated = ((Q(0), Q(1), Q(0), Q(1, 10)), (Q(0), Q(1), Q(1), Q(1, 5)))
    assert feasible_interval(repeated, rate) is None
    simultaneous = ((Q(0), Q(-1), Q(1), Q(1, 10)), (Q(0), Q(1), Q(3), Q(1, 5)))
    assert feasible_interval(simultaneous, rate) == (Q(17, 20), Q(23, 20))

    print(f"retarded cross tide in the early, pulse and late windows: 0, {template[1]:.8f}, 0")
    print(f"exact compatible gain interval [{interval[0]}, {interval[1]}]")
    print("gain zero first becomes compatible at drift rate 27/10")
    print("one-sample and coincident-time controls pass")


if __name__ == "__main__":
    main()
