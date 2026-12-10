"""Replay exact time and averaging signs of the classical moving well."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


PINNED = {
    "continuation": "16128fc257dd7d52ff63c00f6fa0af1d1ff0817587c3e34fdb6a616b3ea9c691",
    "incoming": "809b28578733c56d4c39222c152383e6119d828561e538b746036fce536b253d",
    "frequencies": "1748519be96441f105700fcaf50873fddb8aba37630ebf5ca7b7dd7e3081f22f",
}
DIRECTORIES = {
    "continuation": "radiation-four-standing-classical-continuation",
    "incoming": "radiation-four-standing-incoming-loss",
    "frequencies": "radiation-four-standing-cubic-normal-form",
}


def check_adapted_energy():
    checked = 0
    center, critical_value = F(9, 11), F(6, 13)
    for h, v, eta in product(
        (F(1, 19), F(1, 3)), (F(3, 5), F(3, 2)), (F(-2, 7), F(1, 5))
    ):
        for h_power, v_power, eta_power in product(range(5), range(1, 5), range(5)):
            x = v / h
            # A(c-h,x,eta) is reconstructed at fixed physical coordinates.
            physical_h_power = h_power + v_power - 3
            physical = h**physical_h_power * x**v_power * eta**eta_power
            physical_t = -physical_h_power * physical / h
            physical_x = v_power * physical / x
            energy = h**3 * physical
            eta_log_derivative = -h * physical_x
            exact_derivative = (
                3 * energy - h**4 * physical_t
                + center * h * (eta_log_derivative - eta)
            )
            defect = critical_value - energy + center * h * eta
            row = h**h_power * v**v_power * eta**eta_power
            expected = (
                critical_value + (v - center) * v_power * row / v
                + (h_power - 1) * row
            )
            assert exact_derivative + defect == expected
            checked += 1
    return checked


def check_moving_coordinates():
    center, boost = F(3, 5), F(-4, 3)
    checked = 0
    for fourth_root, physical_x, pi in product(
        (F(1, 7), F(1, 4), F(2, 5)), (F(-3, 2), F(5, 7)), (F(-2, 3), F(8, 11))
    ):
        h = fourth_root**4
        epsilon = fourth_root**2
        moving_x = fourth_root * (physical_x - center / h)
        q, p = fourth_root * moving_x, fourth_root * pi
        generating_function_derivative = (
            -center * (fourth_root * pi + boost)
            - (physical_x - center / h) * h * fourth_root * pi / 4
        )
        assert h * physical_x == center + epsilon * q
        assert generating_function_derivative == -center * (boost + p) - epsilon * q * p / 4
        checked += 1
    return checked


def check_longitudinal_average():
    # The normalized first row is a weighted sum of Q³, QP², QP and Q.
    # For A=−Q²−P², these G coefficients solve {A,G}=−K1.
    checked = 0
    for q, p, weight in product(
        (F(-2, 3), F(1, 13)), (F(-1, 5), F(2, 9)), (F(-3, 4), F(4, 5), F(7, 3))
    ):
        row = q**3 + q * p**2 + 2 * q * p + weight * q
        solution_q = q * p - q / 2
        solution_p = q**2 / 2 + 3 * p**2 / 2 + p / 2 + weight / 2
        assert -2 * q * solution_p + 2 * p * solution_q == -row
        # G = q²p/2+p³/2−q²/4+p²/4+weight*p/2.
        # Under the s-dependent scale, −∂s G contributes +epsilon² E(G)/4.
        euler_derivative = q * solution_q + p * solution_p
        assert euler_derivative == (
            3 * (q**2 * p + p**3) / 2
            + (p**2 - q**2) / 2 + weight * p / 2
        )
        checked += 1
    # The order-two scalar correction equals the exact increase of the
    # negative axial quadratic after recentering the linear perturbation.
    for beta, epsilon, coefficient in product(
        (F(2, 3), F(5, 2)), (F(1, 9), F(2, 7)), (F(-5, 3), F(1, 7))
    ):
        shift = epsilon * coefficient / (2 * beta)
        scalar_shift = -beta * shift**2 + epsilon * coefficient * shift
        assert scalar_shift == epsilon**2 * coefficient**2 / (4 * beta)
        checked += 1
    return checked


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, directory in DIRECTORIES.items():
        parser.add_argument(
            f"--{name}", type=Path, default=siblings / directory / "README.md"
        )
    args = parser.parse_args()
    for name, digest in PINNED.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_adapted_energy()} adapted-energy identities")
    print(f"PASS {check_moving_coordinates()} moving-coordinate identities")
    print(f"PASS {check_longitudinal_average()} longitudinal homological identities")


if __name__ == "__main__":
    main()
