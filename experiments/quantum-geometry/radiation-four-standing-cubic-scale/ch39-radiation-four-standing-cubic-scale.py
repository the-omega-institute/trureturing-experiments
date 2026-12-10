"""Replay the slow-variable estimates for the actual cubic-scale polynomial."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

INCOMING_SHA = "613531dae8d52848abca39f2767426ed52f13e5c9952559b5386274181680442"


def pinned_source(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest
    return run_path(str(path))


def exact_exponents():
    q = Fraction
    for degree, i in product(range(5), range(5)):
        if i > degree:
            continue
        physical_exponent = q(2)-q(degree+i, 3)
        vanishes_at_threshold = int(degree == 4 and i >= 3)
        exponent = physical_exponent+vanishes_at_threshold
        if (degree, i) in ((4, 2), (3, 3)):
            assert exponent == 0
        else:
            assert exponent >= q(1, 3)
    assert 3*q(2, 3)-1 == 1


def evaluate(poly, point):
    return sum(coefficient * mp.fprod(value**power for value, power in zip(point, powers)
                                      if power)
               for powers, coefficient in poly.items())


def scaled_rows(family, tau, h, orientation):
    powers_of_h = {}
    for powers, coefficient in family(h*(1-tau)).items():
        exponent = mp.mpf(2) - mp.mpf(sum(powers)+powers[0])/3
        powers_of_h[powers] = coefficient*h**exponent*orientation**(powers[0]+powers[1])
    return powers_of_h


def slow_variables(full, time_derivative, point, frozen, a, cubic):
    derivative = frozen["derivative"]
    X, P = point[:2]
    axial = [X, P, *([0]*6)]
    full_gradient = mp.matrix([evaluate(derivative(full, k), point) for k in range(8)])
    axial_gradient = [evaluate(derivative(full, k), axial) for k in range(2)]
    current_action = -(evaluate(full, point)-evaluate(full, axial))/X**2
    action_x = -(full_gradient[0]-axial_gradient[0])/X**2-2*current_action/X
    action_p = -(full_gradient[1]-axial_gradient[1])/X**2
    action_time = -(evaluate(time_derivative, point)-evaluate(time_derivative, axial))/X**2
    fast = ((-full_gradient[2:]/X**2).T*frozen["symplectic"](3)*full_gradient[2:])[0]
    assert abs(fast) < mp.mpf("1e-73")
    slow_action = action_time+action_x*full_gradient[1]-action_p*full_gradient[0]
    leading_x = -2*a*X**2*P
    leading_p = -3*cubic*X**2+2*a*X*P**2+2*X*current_action
    return (abs(full_gradient[1]-leading_x), abs(-full_gradient[0]-leading_p), abs(slow_action))


def run_samples(frozen, a, family):
    cubic = family(0)[(3,)+(0,)*7]
    assert cubic > 0 and a > 0
    samples = (
        ("0.5", "-0.3", "0.1", "0.2", "-0.1", "0.2", "0.4", "-0.3"),
        ("1.3", "0.5", "0.3", "0.1", "-0.2", "-0.4", "0.6", "0.2"),
        ("0.9", "-0.8", "-0.1", "0.5", "-0.3", "0.3", "0.2", "0.1"),
    )
    points = [list(map(mp.mpf, row)) for row in samples]
    past = None
    for h in map(mp.mpf, ("1e-9", "1e-12", "1e-15", "1e-18")):
        maximum = mp.mpf(0)
        for orientation, tau in product((-1, 1), (mp.mpf("0.12"), mp.mpf("0.82"))):
            main = scaled_rows(family, tau, h, orientation)
            epsilon = mp.mpf("1e-20")
            left = scaled_rows(family, tau-epsilon, h, orientation)
            right = scaled_rows(family, tau+epsilon, h, orientation)
            dt = {powers: (right[powers]-left[powers])/(2*epsilon) for powers in main}
            for point in points:
                errors = slow_variables(main, dt, point, frozen, a, orientation*cubic)
                maximum = max(maximum, *errors)
        if past is not None:
            assert maximum < past/5
        past = maximum
        print("h", mp.nstr(h), "max slow-row remainder", mp.nstr(maximum, 10))
    assert past < mp.mpf("1e-5")


def main():
    mp.mp.dps = 85
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    slugs = {
        "incoming": "radiation-four-standing-incoming-loss",
        "frozen": "radiation-four-standing-frozen-channels",
        "threshold": "radiation-four-standing-threshold",
        "two": "radiation-two-standing-drift",
    }
    for key, slug in slugs.items():
        parser.add_argument("--"+key, type=Path, default=sibling/slug/f"ch39-{slug}.py")
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/slugs["threshold"]/"root-seed.json")
    args = parser.parse_args()
    incoming = pinned_source(args.incoming, INCOMING_SHA)
    frozen = pinned_source(args.frozen, incoming["FROZEN_SHA"])
    threshold = pinned_source(args.threshold, frozen["THRESHOLD_SHA"])
    two = pinned_source(args.two, threshold["PINS"]["two"][1])
    root_bytes = args.root_seed.read_bytes()
    assert sha256(root_bytes).hexdigest() == frozen["ROOT_SHA"]
    cubic, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    root = list(map(mp.mpf, loads(root_bytes)["center"]))
    a, family = incoming["physical_family"](frozen, cubic, quartic, root)
    exact_exponents()
    run_samples(frozen, a, family)
    print("48 signed slow-row fixtures, including their fast-bracket cancellation")


if __name__ == "__main__":
    main()
