"""Replay the pressure margin, null expansions and conformal initial data."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "planar": (
        "radiation-planar-viscosity",
        "22243d3816ef9dd722ecdab979192c5f117b2078340cf6c02f6bae2bebf64c03",
    ),
    "periodic": (
        "radiation-four-standing-periodic-trace",
        "ff73a27a90d0668f00b770682994f685c61fe3cbe57baf51b80e60e1110999d5",
    ),
    "adm": (
        "marked-radiation-quartic-jet",
        "8b3b73fa8a6f10dbb44ed1dee9f3e9adc9f8f0e8bb765501a92dd0d4538220df",
    ),
}


def pressure_margin():
    count = 0
    for lam in (Q(1), Q(11, 10), Q(5, 2), Q(4), Q(99, 7), Q(175)):
        z = lam**2 - 1 / lam
        upper = lam - 1 / (2 * lam**2)
        pressure = 12 * lam - 3 / lam**2
        assert 0 <= z <= upper**2
        assert upper > 0
        assert pressure - 12 * upper == 3 / lam**2
        count += 3
    return count


def null_expansion_identities():
    count = 0
    for scale in (Q(1, 7), Q(1), Q(4, 5), Q(14, 3)):
        for shape_slope in (Q(-2), Q(0), Q(3, 5)):
            for momentum in (Q(-1), Q(0), Q(7, 6)):
                for trace_magnitude in (Q(1, 6), Q(1), Q(11, 5)):
                    signed_slope = Q(-5, 3)
                    pressure = Q(17, 4)
                    b = trace_magnitude - momentum
                    d = 3 * scale * shape_slope / 2
                    d_prime = (momentum**2 + d**2 + pressure - trace_magnitude**2) / (2 * scale)
                    b_prime = -momentum * d / scale - signed_slope
                    m_minus = b - d
                    m_plus = b + d
                    assert b_prime - d_prime == (
                        (2 * trace_magnitude - m_minus) * m_minus - pressure
                    ) / (2 * scale) - signed_slope
                    assert b_prime + d_prime == (
                        pressure - (2 * trace_magnitude - m_plus) * m_plus
                    ) / (2 * scale) - signed_slope
                    assert b**2 - d**2 == m_minus * m_plus
                    count += 3
    return count


def adm_conversion():
    count = 0
    for mass_volume in (Q(1), Q(2, 7), Q(9, 5)):
        for expansion in (Q(1), Q(7, 8)):
            for momentum in (Q(-3, 5), Q(0), Q(7, 6)):
                for trace_magnitude in (Q(1, 6), Q(2)):
                    pi_unit = mass_volume * expansion
                    trace = -pi_unit * trace_magnitude
                    pi = [trace / 3 + pi_unit * momentum * component / 6
                          for component in (2, -1, -1)]
                    mixed_curvature = [(2 * value - trace) / mass_volume for value in pi]
                    assert mixed_curvature == [
                        expansion * (trace_magnitude + 2 * momentum) / 3,
                        expansion * (trace_magnitude - momentum) / 3,
                        expansion * (trace_magnitude - momentum) / 3,
                    ]
                    assert sum(mixed_curvature) == expansion * trace_magnitude
                    count += 2
    return count


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    for name, (slug, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=directory.parent / slug / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name
    print(f"PASS {pressure_margin()} exact pressure-margin checks")
    print(f"PASS {null_expansion_identities()} exact null-expansion identities")
    print(f"PASS {adm_conversion()} exact ADM-to-conformal checks")


if __name__ == "__main__":
    main()
