"""Check the nonadditive ground subtraction for opposite cosine weights."""

from fractions import Fraction
from math import isclose, log, pi
from pathlib import Path
from runpy import run_path


NEIGHBOR = Path(__file__).absolute().parent.parent / "transverse-ground-log"
radial_sum = run_path(str(NEIGHBOR / "ch39-transverse-ground-log.py"))["radial_sum"]


def defect(radius, c_squared, mu_squared, epsilon):
    energy_f, _ = radial_sum(radius, epsilon, c_squared, mu_squared)
    energy_g, _ = radial_sum(radius, -epsilon, c_squared, mu_squared)
    energy_sum, _ = radial_sum(radius, 0, c_squared, mu_squared)
    energy_sum *= 2
    assert isclose(energy_f, energy_g, rel_tol=0, abs_tol=1e-11)
    assert abs(energy_sum) < 1e-9
    return energy_f + energy_g - energy_sum


def main():
    epsilon = Fraction(3, 5)
    root = Fraction(4, 5)
    assert root**2 == 1 - epsilon**2
    energy_functional_one = Fraction(2, 3) * (1 / root - 1)
    assert 2 * energy_functional_one == Fraction(1, 3)

    speed, mass_squared = 0.8, 1.7
    radii = (12, 24, 48)
    values = [defect(r, speed**2, mass_squared, float(epsilon)) for r in radii]
    target_increment = -pi * speed * log(2) / 60
    for radius, value in zip(radii, values):
        print(f"R={radius:2d}, additive ground defect={value:.8f}")
    ratio = (values[-1] - values[-2]) / target_increment
    print(f"last shell increment / predicted increment={ratio:.6f}")
    assert abs(ratio - 1) < 0.04


if __name__ == "__main__":
    main()
