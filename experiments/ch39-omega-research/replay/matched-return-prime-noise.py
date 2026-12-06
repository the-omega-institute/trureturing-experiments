"""Certify deterministic raw-error radii for prime-compressed matched returns."""

from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

odd_trace_row = run_path(str(Path(__file__).with_name("matched-return-odd-zero.py")))["odd_trace_row"]


def finite_radii(slope, scalar, axial):
    """Use the exposed axial vertex of the recovered-vector noise body."""
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    bounds = {
        5: ("0.0013508960", "0.0013508961"),
        142: ("0.0003180220", "0.0003180221"),
        512: ("0.0003781479", "0.0003781480"),
    }
    tags = []
    rows = []
    for count, zero in enumerate(acb.zeta_zeros(1, max(bounds)), 1):
        tags.append([(zero.imag * log_prime).cos() for log_prime in logs[:3]])
        rows.append([arb(int(value)) / 2 for value in odd_trace_row(zero, logs)])
        if count not in bounds:
            continue
        tag_matrix = arb_mat(tags).transpose()
        inverse_columns = (tag_matrix * arb_mat(rows)).solve(tag_matrix)
        axial_columns = [inverse_columns[2, j] for j in range(count)]
        assert all(not value.contains(0) for value in axial_columns)
        signs = [1 if value > 0 else -1 for value in axial_columns]
        support = sum(map(abs, axial_columns))
        vertex = [
            sum(inverse_columns[k, j] * signs[j] for j in range(count)) / support
            for k in (0, 1)
        ]
        horizontal_length = sum(value**2 for value in vertex).sqrt()
        assert slope < horizontal_length < 1 / slope
        error = scalar * axial / support
        lower, upper = map(arb, bounds[count])
        assert lower < error < upper
        print(f"{count} zeros: sharp zero-tilt radius {error}, horizontal witness length/d {horizontal_length}")


def diagonal_series(polar_radius):
    """Enclose the normalized diagonal support and its derivative."""
    terms = 12
    support = arb(1)
    derivative = arb(0)
    for degree in range(1, terms + 1):
        coefficient = arb(comb(2 * degree - 2, degree - 1) * comb(2 * degree, degree)**2) / (
            4**(degree - 1) * (2 * degree - 1) * (2 * degree) * 8**degree
        )
        support += coefficient * polar_radius**(2 * degree)
        derivative += 2 * degree * coefficient * polar_radius**(2 * degree - 1)
    ratio = 2 * polar_radius**2
    assert 0 < ratio < 1
    tail = ratio**(terms + 1) / (1 - ratio)
    derivative_tail = 2 * ratio**(terms + 1) * (terms + 1 - terms * ratio) / (
        polar_radius * (1 - ratio)**2
    )
    return support + arb(0, tail), derivative + arb(0, derivative_tail)


def limit_radius(slope, scalar, axial):
    lower = arb("0.11534409120")
    upper = arb("0.11534409122")
    left_support, left_derivative = diagonal_series(lower)
    right_support, right_derivative = diagonal_series(upper)
    assert slope * left_support - (1 + slope * lower) * left_derivative > 0
    assert slope * right_support - (1 + slope * upper) * right_derivative < 0
    left_error = scalar * axial * (1 + slope * lower) / (8 * right_support)
    right_error = scalar * axial * (1 + slope * upper) / (8 * left_support)
    assert arb("0.0004054193686") < left_error < right_error < arb("0.0004054193688")
    print(f"All-catalogue zero-tilt radius between {left_error} and {right_error}")


def main():
    ctx.prec = 160
    scalar = (arb(405000) / 405317).sqrt()
    spin_radius = (arb(317) / 405317).sqrt()
    axial = 1 / arb(95626).sqrt()
    slope = axial / (spin_radius + (spin_radius**2 - axial**2).sqrt())
    assert 0 < slope < arb("0.06")
    finite_radii(slope, scalar, axial)
    limit_radius(slope, scalar, axial)


if __name__ == "__main__":
    main()
