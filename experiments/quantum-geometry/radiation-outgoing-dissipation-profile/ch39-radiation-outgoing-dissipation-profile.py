"""Check the scaled radial commutator and outgoing profile of the actual quartic."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np

CORE_SHA = "25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2"


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument(
        "core",
        nargs="?",
        type=Path,
        default=sibling / "radiation-dynamic-boundary-distribution"
        / "ch39-radiation-dynamic-boundary-distribution.py",
    )
    args = parser.parse_args()
    assert sha256(args.core.read_bytes()).hexdigest() == CORE_SHA
    core = run_path(str(args.core))
    coefficients = core["wick_coefficients"]
    omega = core["OMEGA"]

    # Same discounted clock as in the drift and angular-localization replays.
    drift = mp.mpf(600)
    critical = mp.sqrt(mp.mpf(".109821497"))
    time = mp.mpf(".3317")
    discount = mp.exp(-drift * (time - critical))
    scaled = [discount * value for value in coefficients(time)]
    derivative = [
        discount**2
        * (mp.diff(lambda t: coefficients(t)[l], time) - drift * coefficients(time)[l])
        for l in range(5)
    ]

    def symbol(theta, row):
        return mp.re(sum(c * mp.exp(1j * (2 - l) * theta) for l, c in enumerate(row)))

    # Use floating point only to seed high-precision roots of the actual symbol.
    polynomial = np.array([complex(c) for c in scaled])
    roots = np.roots(polynomial)
    seeds = [np.angle(r) for r in roots if abs(abs(r) - 1) < 1e-7]
    assert len(seeds) == 2
    angles = [mp.findroot(lambda th: symbol(th, scaled), mp.mpf(seed)) for seed in seeds]
    angles.sort(key=lambda th: mp.diff(lambda t: symbol(t, scaled), th))
    incoming, outgoing = angles
    speeds = [mp.diff(lambda th: symbol(th, scaled), angle) for angle in angles]
    drift_values = [symbol(angle, derivative) for angle in angles]
    assert speeds[0] < 0 < speeds[1] and min(drift_values) > 0

    filter_coefficients = {-1: mp.mpc(".3", "-.2"), 0: mp.mpf(1), 1: mp.mpc(".3", ".2")}

    def angular_filter(theta):
        return mp.re(sum(c * mp.exp(1j * l * theta) for l, c in filter_coefficients.items()))

    def chi(x):
        return x / (1 + x)

    def actual_entry(k, shift, parity):
        if abs(shift) > 2:
            return 0
        l = 2 - shift
        n = 2 * k + parity
        source = n + 2 * shift
        intermediate = source - 4 + l
        factors = [source - r for r in range(4 - l)]
        factors += [intermediate + r for r in range(1, l + 1)]
        result = scaled[l] * mp.sqrt(mp.fprod(factors))
        if shift == 0:
            result += discount * omega * (n + mp.mpf(".5"))
        return result

    def multiplier(k, shift, delta):
        coefficient = filter_coefficients.get(shift, 0)
        return coefficient * (chi(delta * k) + chi(delta * (k + shift))) / 2

    def normalized_commutator(k, shift, parity, delta):
        value = 0
        for l in range(-2, 3):
            value += actual_entry(k, l, parity) * multiplier(k + l, shift - l, delta)
        for l in range(-1, 2):
            value -= multiplier(k, l, delta) * actual_entry(k + l, shift - l, parity)
        left_weight = 2 * k + parity + 1
        right_weight = 2 * (k + shift) + parity + 1
        return 1j * value / (delta * left_weight * right_weight)

    def predicted(theta, x):
        b = symbol(theta, scaled)
        b_theta = mp.diff(lambda th: symbol(th, scaled), theta)
        f = angular_filter(theta)
        f_theta = mp.diff(angular_filter, theta)
        return b_theta * mp.diff(chi, x) * f - 2 * b * chi(x) / x * f_theta

    # The finite row symbol tests both rays and an off-ray angle where the
    # angular drift term does not vanish.
    test_angles = [incoming, outgoing, mp.mpf(".2")]
    for parity in (0, 1):
        errors = []
        for radius in (100, 1000, 10000):
            delta = 1 / mp.mpf(radius)
            k = radius
            row = [normalized_commutator(k, j, parity, delta) for j in range(-3, 4)]
            error = max(
                abs(sum(c * mp.exp(1j * j * theta) for j, c in zip(range(-3, 4), row))
                    - predicted(theta, mp.mpf(1)))
                for theta in test_angles
            )
            errors.append(error)
            print(f"parity={parity}, k={k}: row symbol error={float(error):.8g}")
        assert errors[-1] < errors[0] / 30

    # The exact exponential law is for unit time dissipation mass. Work in
    # the normalized variable y=kappa*x to avoid very short radial scales.
    positive_speed = speeds[1]
    positive_drift = drift_values[1]
    kappa = 2 * positive_drift / positive_speed
    radial_mass = mp.quad(lambda y: mp.exp(-y) / (kappa * positive_speed), [0, mp.inf])
    balance = mp.quad(
        lambda y: mp.exp(-y) / kappa
        * (mp.diff(chi, y / kappa) - kappa * chi(y / kappa)),
        [0, mp.inf],
    )
    assert abs(2 * positive_drift * radial_mass - 1) < mp.mpf("1e-45")
    assert abs(balance) < mp.mpf("1e-40")
    for x in (mp.mpf(0), mp.mpf(".5"), mp.mpf(1)):
        incoming_integrand = speeds[0] * mp.diff(chi, x) - 2 * drift_values[0] * chi(x)
        assert incoming_integrand < 0
    print(f"outgoing b_theta={float(positive_speed):.8g}, b_t={float(positive_drift):.8g}, kappa={float(kappa):.8g}")
    print("normalized commutator, incoming sign, and outgoing exponential diagnostic passed")


if __name__ == "__main__":
    main()
