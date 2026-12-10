"""Exact pressure and reflection checks for the local weak ADM branches."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from json import loads
from math import factorial
from pathlib import Path
from runpy import run_path

OBSTRUCTION = "radiation-four-standing-trace-obstruction"
THRESHOLD = "radiation-four-standing-threshold"
OBSTRUCTION_SHA = "47b31781192651a778e075791d553c73d43013bdc61dc297f004b715946a86c0"


def check_bounds(root, reflection_rows):
    fixtures = (
        (1, 1, Q("0.89"), Q("0.0269"), Q("0.469"), 6, 48, Q(4), Q(765, 16)),
        (-1, 0, Q("0.908"), Q("0.169"), Q("0.528"), 5, 53, Q(22, 5), Q(127401, 2420)),
    )
    for sign, phase, shape_bound, curvature_bound, momentum_bound, amplitude, \
            pressure_bound, trial_lambda, expected_pressure in fixtures:
        X, shape, curvature, momentum = reflection_rows(root, sign, phase)
        X_bound = Q("0.002702")
        assert X.low > X_bound and shape.high < -shape_bound
        assert curvature.low > curvature_bound and momentum.abs_upper() < momentum_bound
        argument = 2*shape_bound*amplitude
        assert argument > 1
        exponential = sum(argument**j/factorial(j) for j in range(33))
        potential_upper = amplitude**2*momentum_bound**2 - (
            3*X_bound*amplitude*curvature_bound*exponential
        )
        assert potential_upper < -pressure_bound
        pressure = 12*trial_lambda - 3*trial_lambda**-2
        assert pressure == expected_pressure < pressure_bound
        speed_sq = 1 - trial_lambda**-3
        assert Q(98, 100) < speed_sq < 1
        z = trial_lambda**2 - trial_lambda**-1
        assert z/trial_lambda**2 == speed_sq
        print(f"orientation {sign:+d}: V < {-pressure_bound}, "
              f"squared physical speed > {speed_sq}")


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    slugs = {
        "obstruction": OBSTRUCTION,
        "threshold": THRESHOLD,
        "two": "radiation-two-standing-drift",
        "critical": "radiation-three-standing-critical-geometry",
    }
    for key, slug in slugs.items():
        parser.add_argument("--"+key, type=Path, default=sibling/slug/f"ch39-{slug}.py")
    parser.add_argument("--root-seed", type=Path, default=sibling/THRESHOLD/"root-seed.json")
    args = parser.parse_args()
    assert sha256(args.obstruction.read_bytes()).hexdigest() == OBSTRUCTION_SHA
    obstruction = run_path(str(args.obstruction))
    assert sha256(args.threshold.read_bytes()).hexdigest() == obstruction["THRESHOLD_SHA"]
    threshold = run_path(str(args.threshold))
    root_bytes = args.root_seed.read_bytes()
    assert sha256(root_bytes).hexdigest() == obstruction["ROOT_SHA"]
    for key in ("two", "critical"):
        assert sha256(getattr(args, key).read_bytes()).hexdigest() == threshold["PINS"][key][1]
    two, critical = (run_path(str(path)) for path in (args.two, args.critical))
    _, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    root = threshold["root_enclosure"](threshold["scaled_polynomial"](quartic),
                                       loads(root_bytes), critical)
    check_bounds(root, obstruction["reflection_rows"])


if __name__ == "__main__":
    main()
