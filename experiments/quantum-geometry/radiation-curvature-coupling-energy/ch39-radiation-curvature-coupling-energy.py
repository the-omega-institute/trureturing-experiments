"""Exact cone and compact-pulse fixtures for the improved energy."""
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
EXPECTED = (
    ("wick.md", "d270ccab6fa0ce5f7535e219b500af8afdb0a887fb5087a7ba42591e6ad3e7c9"),
    ("minimal.md", "bb27accd5357799b85009bcf69bfe1b1c5ca148fe5e0998ce06766e6b3b9219d"),
    ("coupling.md", "9007c8a3d63d3b76f27518750f4c7a3a661130321214f50add168f85fa93adae"),
)


def check_sources(arguments):
    paths = (tuple(map(Path, arguments)) if arguments
             else tuple(HERE / "pinned" / name for name, _ in EXPECTED))
    if len(paths) != len(EXPECTED):
        raise SystemExit("Supply the general Wick, minimal energy, and curvature-coupling Wick READMEs.")
    for path, (_, expected) in zip(paths, EXPECTED):
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"{path} had digest {actual}; expected {expected}")


def beta_integral(p, q):
    return Q(factorial(p-1) * factorial(q-1), factorial(p + q - 1))


def integral_of_time_weighted_slope():
    # For s=2+z and p=z^3(1-z)^3, p'=3z^2(1-z)^2(1-2z).
    # The polynomial multiplying z^4(1-z)^4 in s(p')^2 is
    # 9(2+z)(1-2z)^2 = 9(2-7z+4z^2+4z^3).
    return 9 * sum(weight * beta_integral(5 + degree, 5)
                   for degree, weight in enumerate((2, -7, 4, 4)))


def main(arguments):
    check_sources(arguments)
    time, source = Q(7), Q(3)
    radius = time - source
    # A collar probe u=v^n with h=s near the target. In flat radial
    # coordinates P0(s v^n)=2n (s/r-1) v^(n-1).
    jet_one = 4 * (source / radius - 1) / source
    jet_two = 12 * (source / radius - 1) / source
    weighted_primitive_slope = radius - source
    assert jet_one == -4 * weighted_primitive_slope / (source * radius) == -Q(1, 3)
    assert jet_two == -12 * weighted_primitive_slope / (source * radius) == -1

    dot = Q(3, 5)
    for xi, expected in ((Q(0), Q(8, 5)),
                         (Q(1, 12), Q(7, 5)), (Q(1, 4), Q(1))):
        cross_slot = 1 + dot - 4 * xi * dot
        assert cross_slot == expected

    slope_integral = integral_of_time_weighted_slope()
    assert slope_integral == Q(1, 308)
    obs, conformal_coeff, k = Q(4), Q(1), Q(2)
    for xi, expected in ((Q(0), Q(0)), (Q(1, 6), Q(0)),
                         (Q(1, 12), Q(1, 157696)), (Q(1, 3), Q(-1, 4928))):
        beta = 1 - 6 * xi
        f2_time_derivative = -beta * (beta-1) * slope_integral
        arbitrary_f2_value = Q(3, 11)
        square_coefficient = 2 * k * arbitrary_f2_value / (conformal_coeff**2 * obs)
        square_coefficient_slope = 2 * k * (f2_time_derivative / obs
                                             - arbitrary_f2_value / obs**2) / conformal_coeff**2
        energy_derivative = (
            (3 * square_coefficient / obs**2 + 3 * square_coefficient_slope / obs)
            * 2 * xi / (conformal_coeff * obs)**2
        )
        assert energy_derivative == expected

    print(f"cone jets={jet_one}, {jet_two}; angular coefficient at xi=1/12 is {Q(7, 5)}")
    print(f"time-weighted slope integral={slope_integral}")
    print("pinned sources, curvature improvement and residual energy fixtures passed")


if __name__ == "__main__":
    main(sys.argv[1:])
