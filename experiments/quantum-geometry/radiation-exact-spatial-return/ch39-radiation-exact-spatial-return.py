"""Exact checks for the late trace kernel on the Gaussian radiation state."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


PINS = (
    ("background.md", "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"),
    ("vacuum.md", "43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2"),
    ("snapshots.md", "df1efcf671199669cadcee3e359b99c4b5f9a3efa7c0ea4958ffaeaebc9aea0d"),
)


def check_sources(arguments):
    paths = tuple(map(Path, arguments)) if arguments else tuple(
        Path(__file__).resolve().parent / "pinned" / name for name, _ in PINS
    )
    if len(paths) != len(PINS):
        raise SystemExit("Supply the exact background, vacuum return, and snapshot READMEs.")
    for path, (_, expected) in zip(paths, PINS):
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"{path} does not match the pinned source.")


def check_null_covariance():
    hbar_factor, gamma, slope = Q(360), Q(1), Q(3)
    later, earlier = Q(6), Q(2)
    radius = later - earlier

    # Algebraic fixture: J(q)=2q² up to 1 and J(q)=3q−q⁻² afterwards.
    def late_primitive(q):
        return slope * q**2 / 2 + gamma / q

    integral_at_radius = Q(2, 3) + late_primitive(radius) - late_primitive(Q(1))
    integral_between_events = late_primitive(later) - late_primitive(earlier)
    direct_covariance = (integral_between_events - integral_at_radius) / radius
    lag_constant = slope / 2 - Q(2, 3) + gamma
    closed_covariance = (slope * earlier + (lag_constant - gamma / earlier + gamma / later) / radius
                         - gamma / radius**2)
    assert direct_covariance == closed_covariance == Q(101, 16)
    assert hbar_factor / 2 - 2 * gamma == 89 * hbar_factor / 180 == 178

    # Compare sV with the flat wave source of su at a zero spatial mode.
    # The test uses u=s³ on the sampled interior.
    time = Q(4)
    linear_potential = 6 * time + 2 * (3 * time**2) / time
    assert time * linear_potential == 12 * time**2
    print(f"null covariance={direct_covariance}, Cauchy kernel coefficient=178")


def check_reciprocal_time():
    # w(s)=s(s−3/2) on [1,2]. Its moment with weight 1/s vanishes.
    def moment(degree):
        high = Q(2**(degree + 3) - 1, degree + 3)
        low = Q(3, 2) * Q(2**(degree + 2) - 1, degree + 2)
        return high - low

    assert moment(-1) == 0
    assert moment(0) == Q(1, 12)
    assert moment(1) == Q(1, 4)
    # At k=0 B(t)=F(t)/t includes both regular state terms and the
    # Cauchy series. The Laurent coefficients have separate origins.
    inverse_time_coefficients = [
        Q(0), 2 * (Q(11, 6) * moment(0) - moment(-1)),
        (178 + 2) * moment(0), 178 * moment(1),
    ]
    assert inverse_time_coefficients == [0, Q(11, 36), Q(15), Q(89, 2)]
    trace_coefficients = [
        degree * (degree + 1) * value
        for degree, value in enumerate(inverse_time_coefficients)
    ]
    assert trace_coefficients == [0, Q(11, 18), Q(90), Q(534)]


def check_finite_slices():
    from itertools import product

    # A selected late time contributes source powers r^-1 and r^-2.
    # Differentiation can also act on the trigonometric or t^-1 factor.
    for observation_count, wick_order in product((1, 2, 3), range(5)):
        factor_power = wick_order + 2
        polynomial_degree = 1 + observation_count * factor_power
        iterations = polynomial_degree + 2
        for denominator, source_weight, derivatives in product((1, 2), (0, 1), range(wick_order + 1)):
            assert factor_power - denominator - derivatives >= 0
            assert 1 - source_weight >= 0
            degree = polynomial_degree - denominator - derivatives - source_weight
            assert degree < iterations


def main(arguments):
    check_sources(arguments)
    check_null_covariance()
    check_reciprocal_time()
    check_finite_slices()
    print("pinned inputs, null primitive, reciprocal-time trace moments, and finite-slice degrees passed")


if __name__ == "__main__":
    main(sys.argv[1:])
