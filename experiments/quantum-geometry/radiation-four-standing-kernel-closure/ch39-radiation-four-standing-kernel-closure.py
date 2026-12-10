"""Replay the angular identity and the sign bounds in the endpoint closure."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "outer": (
        "radiation-four-standing-outer-completeness",
        "e9fcaff127b7efabe41cc79badbb903437abb1f55f316843d0c1ac3030e09ecd",
    ),
    "energy": (
        "radiation-four-standing-cubic-energy",
        "f66d3465c865c697ff2f7a06f7673e6c003a1b88534b5a1c8988bf35a4550f40",
    ),
    "subcubic": (
        "radiation-four-standing-subcubic",
        "84781b2661c09d290b2fa6628d0317719b67f5848dbabf3add02c219580e0aba",
    ),
    "outward": (
        "radiation-four-standing-supercubic-outward",
        "81f91749ebca4d0b288f8dbeef3e5ddbff9ac53491d27e1e5fffd390b8f7ad47",
    ),
}


def leading_angular_identity():
    checks = 0
    for c in (F(1), F(7, 5), F(19, 3)):
        for a in (F(1, 2), F(3, 4), F(2)):
            for y in (F(-5, 4), F(-2, 3), F(0), F(1, 5), F(9, 8)):
                for normal_energy in (F(0), F(2, 13), F(7, 2)):
                    v = F(3, 23)
                    kappa = F(4, 5)
                    axial = c - a * y**2
                    energy = axial - normal_energy - kappa * v
                    scaled_x_partial = -kappa * v
                    scaled_z_radial = -2 * normal_energy
                    y_prime = -3 * energy - scaled_x_partial + scaled_z_radial / 2
                    assert y_prime == -2 * energy - axial + 2 * kappa * v
                    checks += 1
    return checks


def signed_sectors():
    c, a = F(1), F(1)
    normal_guard = F(2)
    near_zero = F(1, 2)
    q_star = F(1, 100)
    k = F(1800)
    e = delta = F(1, 10**6)
    assert c - a * near_zero**2 >= c / 2
    assert k * q_star > 6 * a * normal_guard
    assert 4 * e + 4 * delta < q_star
    assert k * (6 * e + 4 * delta) < a * near_zero
    checked = [0, 0, 0]
    for step in range(-200, 201):
        y = F(step, 100)
        q = c - a * y**2
        if q < -2 * e or (y < 0 and q <= 2 * q_star):
            continue
        y_prime_bound = -q + 4 * e + 4 * delta
        assert -3 * a * y + k * y_prime_bound < 0
        sector = 0 if y < 0 else 1 if y <= near_zero else 2
        checked[sector] += 1
    assert all(checked)
    return sum(checked)


def remainder_orders():
    for exponent in (F(2, 3), F(3, 4), F(17, 20), F(1)):
        axial_radius = -exponent
        normal_derivative = exponent / 2
        prefactor = -1 + 3 * exponent / 2
        third_moyal = 1 + axial_radius + prefactor + 3 * normal_derivative
        assert third_moyal == 2 * exponent
        assert third_moyal >= F(4, 3)
        assert 2 * normal_derivative >= F(2, 3)
        assert prefactor >= 0
    return 16


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    for name, (slug, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=directory.parent / slug / "README.md")
    args = parser.parse_args()
    for name, (_, expected) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == expected, name
    print(f"PASS {leading_angular_identity()} exact leading angular identities")
    print(f"PASS {signed_sectors()} rational checks across all signed sectors")
    print(f"PASS {remainder_orders()} physical Weyl remainder checks")


if __name__ == "__main__":
    main()
