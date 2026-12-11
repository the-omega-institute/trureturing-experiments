"""Replay finite identities in the one-event radiation trace reconstruction."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


SOURCES = (
    ("radiation-covariance-reconstruction", "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90"),
    ("radiation-one-point-wick-inverse", "cd690dee250866050a9c2f681dbe907cf62af5007a1b637d08157fe01625a402"),
)


def verify_trace_and_normal_potential():
    deadline = Fraction(8)
    for time in (Fraction(3), Fraction(9, 2), Fraction(7)):
        radius = deadline - time
        # b(t,r)=t*r^2. Compute the linear-in-v coefficient of
        # P_0(v^2 t b)/t by the product rule in the original t,r coordinates.
        time_times_b = time**2 * radius**2
        time_derivative = 2 * time * radius**2
        radial_derivative = 2 * time**2 * radius
        jet = (4 * time_times_b / radius - 4 * (time_derivative - radial_derivative)) / time
        cone_primitive_derivative = 2 * time * radius**3 - 3 * time**2 * radius**2
        assert jet == -4 * cone_primitive_derivative / (time * radius)

        # Apply -Box_g/2 to t^-2 J for J=t^4 + 2t^2|x|^2, at x=0 and A=1.
        potential_square_laplacian = Fraction(12)
        trace_expanded = (2 + 2 / time * (2 * time) - potential_square_laplacian) / (2 * time**2)
        trace_reduced = (
            (12 * time**2 - 12 * time**2) - 2 / time * (4 * time**3) + 2 / time**2 * time**4
        ) / (2 * time**4)
        assert trace_expanded == trace_reduced == -3 / time**2


def verify_distribution_coefficients():
    deadline = Fraction(8)
    for time in (Fraction(5, 2), Fraction(4), Fraction(13, 2)):
        radius = deadline - time
        c = radius**2 / 3
        dc = 2 * radius / 3
        # With the common 1/(4*pi) removed, B=c/r.
        derivative_b = dc / radius - c / radius**2
        coefficient = 2 * derivative_b + (2 / radius - 2 / deadline) * c / radius
        assert coefficient == 2 * (dc - c / deadline) / radius
        # Each source normal delta prime pairs with the negative normal jet.
        assert -coefficient * radius**2 == -2 * radius * (dc - c / deadline)

    future_null = ((1, 1, 0, 0), (1, -1, 0, 0),
                   (1, Fraction(3, 5), Fraction(4, 5), 0))

    def wave_contraction(left, right):
        return left[0] * right[0] - sum(a * b for a, b in zip(left[1:], right[1:], strict=True))

    for left in future_null:
        assert wave_contraction(left, left) == 0
        for right in future_null:
            angular_factor = 1 - sum(a * b for a, b in zip(left[1:], right[1:], strict=True))
            assert 2 * wave_contraction(left, right) == 2 * angular_factor
            assert (angular_factor > 0) == (left != right)


def verify_compensation_and_antipodes():
    deadline, late_start = Fraction(8), Fraction(1)
    source_time = Fraction(3)

    def first_profile(time):
        radius = deadline - time
        return (2 * radius / 3 - radius**2 / (3 * deadline)) / time

    def sum_primitive(lower, upper):
        left = max(Fraction(0), late_start - lower)
        right = max(Fraction(0), late_start - upper)
        return (left**7 - right**7) / 7

    def cross_profile(left_time, right_time):
        # Opposite directions give R=(T-s)+(T-s') and sum arguments s+s'-T and T.
        separation = 2 * deadline - left_time - right_time
        integral = sum_primitive(left_time + right_time - deadline, deadline)
        return 2 * integral / (separation * left_time * right_time)

    errors = []
    for offset in (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)):
        anchor = deadline - offset
        shells = ((source_time, 1), (anchor, -1))
        assert sum(mass for _, mass in shells) == 0
        sample = sum(mass * first_profile(time) for time, mass in shells)
        errors.append(abs(sample - first_profile(source_time)))
        cross = sum(
            left_mass * right_mass * cross_profile(left_time, right_time)
            for left_time, left_mass in shells for right_time, right_mass in shells
        )
        assert cross == cross_profile(source_time, source_time) > 0
    assert all(later < earlier for earlier, later in zip(errors, errors[1:], strict=False))
    assert first_profile(deadline) == 0
    assert 2 * source_time - deadline == -2
    assert sum_primitive(2 * source_time - deadline, deadline) == Fraction(3**7, 7)


def verify_neighborhood_margin():
    deadline, onset, support = Fraction(8), Fraction(2), Fraction(5, 2)
    for shift in (Fraction(-1, 4), Fraction(0), Fraction(1, 4)):
        observation = deadline + shift
        for left, right in ((support, support), (support, Fraction(7)), (Fraction(5), Fraction(6))):
            max_radius = 2 * observation - left - right
            lag_min, lag_max = (left - right - max_radius) / 2, (left - right + max_radius) / 2
            sum_min, sum_max = (left + right - max_radius) / 2, (left + right + max_radius) / 2
            assert -(deadline - onset) < lag_min <= lag_max < deadline - onset
            assert 2 * onset - deadline < sum_min <= sum_max == observation
            if sum_max > deadline:
                assert deadline > onset  # The common Wick profile covers the upper side.


def main():
    parser = ArgumentParser(description=__doc__)
    parent = Path(__file__).resolve().parent.parent
    for label, (directory, _) in zip(("covariance", "one_event"), SOURCES, strict=True):
        parser.add_argument(label, nargs="?", type=Path, default=parent / directory / "README.md")
    args = parser.parse_args()
    for path, (_, digest) in zip((args.covariance, args.one_event), SOURCES, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    verify_trace_and_normal_potential()
    verify_distribution_coefficients()
    verify_compensation_and_antipodes()
    verify_neighborhood_margin()
    print("Pinned profiles, normal jets, cone coefficients, compensated shells and support margins passed.")


if __name__ == "__main__":
    main()
