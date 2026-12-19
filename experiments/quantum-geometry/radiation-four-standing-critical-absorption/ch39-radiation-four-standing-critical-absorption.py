"""Replay the four-standing damping coefficient and scaled loss law."""

from argparse import ArgumentParser
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp


INCOMING_SHA = "613531dae8d52848abca39f2767426ed52f13e5c9952559b5386274181680442"
ZERO = (0,) * 6
DISCOUNT = 1_000_000


def evaluate(poly, point):
    return sum(coefficient * mp.fprod(x**p for x, p in zip(point, powers, strict=True))
               for powers, coefficient in poly.items())


def verify_coefficients(incoming, frozen, threshold, two, root):
    cubic, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    _, family = incoming["physical_family"](frozen, cubic, quartic, root)
    conformal_critical = root[0]**2
    common_clock = conformal_critical / (DISCOUNT + 1)

    def generator(offset):
        # Offset is in the drift clock, whose derivative is one at the root.
        log_ratio = mp.log1p(offset / common_clock) / (DISCOUNT + 1)
        conformal_gap = -conformal_critical * mp.expm1(log_ratio)
        weight = mp.exp(-DISCOUNT * log_ratio)
        return {m: weight * coefficient for m, coefficient in family(conformal_gap).items()}

    critical = generator(mp.mpf(0))
    step = mp.mpf("1e-30")
    slope = generator(step)
    negative = generator(-step)
    kappa = (slope[(4, 0)+ZERO] - negative[(4, 0)+ZERO]) / (2 * step)
    cubic_axis = critical[(3, 0)+ZERO]
    assert min(kappa, cubic_axis) > 0
    center = 3 * cubic_axis / (4 * kappa)
    damping = kappa * center**4
    sampled_errors = []
    for h in map(mp.mpf, ("1e-12", "1e-15", "1e-18", "1e-21")):
        plus, minus = generator(-h + step), generator(-h - step)
        derivative = {m: (plus[m] - minus[m]) / (2 * step) for m in plus}
        delta = h**3 / damping
        real, shifted = generator(-h), generator(-h - 1j*delta)
        remainder = {m: shifted[m] - real[m] + 1j*delta*derivative[m] for m in real}
        errors = []
        for offset in map(mp.mpf, ("-0.75", "0", "0.75")):
            point = (center/h+h**(-mp.mpf(1)/4)*offset, mp.mpf(-3000)+h**(mp.mpf(1)/4),
                     mp.mpf(1), mp.mpf(-2), mp.mpf(3), mp.mpf(-4), mp.mpf(5), mp.mpf(-6))
            errors.append(abs(h**4*evaluate(derivative, point)/damping - 1))
            assert abs(evaluate(remainder, point)) * h**4 / delta**2 < mp.mpf("1e12")
        sampled_errors.append(max(errors))
        print("h", mp.nstr(h), "relative leading-drift error", mp.nstr(sampled_errors[-1], 9))
    assert sampled_errors[0] < mp.mpf("0.02") and sampled_errors[-1] < mp.mpf("1e-10")
    assert all(right < left for left, right in zip(sampled_errors, sampled_errors[1:]))
    print("moving-well shift coefficient", mp.nstr(damping, 15))
    return damping


def verify_profile(damping):
    # Scale s=(2a/3)^(1/3) r for numerical integration on a unit-sized interval.
    unit = (2*damping/3)**(mp.mpf(1)/3)

    def density(r):
        return 3*r**-4*mp.exp(-r**-3)

    for r in map(mp.mpf, ("0.5", "1", "2", "4")):
        mass = mp.quad(density, [0, r])
        expected = mp.exp(-2*damping / (3*(unit*r)**3))
        assert abs(mass - expected) < mp.mpf("1e-40")
    assert abs(mp.quad(density, [0, 1, mp.inf]) - 1) < mp.mpf("1e-40")

    # For a>0 and p>1, integrals of h^-p exp(-a δ/(3h^3))
    # have weight (a δ / 3)^((1-p)/3). Check the δ powers in (2).
    cases = ((1, mp.mpf(13)/4, mp.mpf(1)/4), (2, mp.mpf(4), mp.mpf(1)))
    for factor, exponent, target in cases:
        assert factor + (1-exponent)/3 == target
        a = (exponent-1)/3
        assert abs(mp.quad(lambda v: v**(a-1)*mp.exp(-v), [0, 1, mp.inf]) - mp.gamma(a)) < mp.mpf("1e-40")
    print("four scaled interval masses, unit normalization and two residual powers checked")


def main():
    mp.mp.dps = 85
    sibling = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    for key, slug in (("incoming", "radiation-four-standing-incoming-loss"),
                      ("frozen", "radiation-four-standing-frozen-channels"),
                      ("threshold", "radiation-four-standing-threshold"),
                      ("two", "radiation-two-standing-drift")):
        parser.add_argument("--"+key, type=Path, default=sibling/slug/f"ch39-{slug}.py")
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/"radiation-four-standing-threshold"/"root-seed.json")
    args = parser.parse_args()
    assert sha256(args.incoming.read_bytes()).hexdigest() == INCOMING_SHA
    incoming = run_path(str(args.incoming))
    assert sha256(args.frozen.read_bytes()).hexdigest() == incoming["FROZEN_SHA"]
    frozen = run_path(str(args.frozen))
    assert sha256(args.threshold.read_bytes()).hexdigest() == frozen["THRESHOLD_SHA"]
    assert sha256(args.root_seed.read_bytes()).hexdigest() == frozen["ROOT_SHA"]
    threshold = run_path(str(args.threshold))
    assert sha256(args.two.read_bytes()).hexdigest() == threshold["PINS"]["two"][1]
    two = run_path(str(args.two))
    root = list(map(mp.mpf, loads(args.root_seed.read_text())["center"]))
    verify_profile(verify_coefficients(incoming, frozen, threshold, two, root))


if __name__ == "__main__":
    main()
