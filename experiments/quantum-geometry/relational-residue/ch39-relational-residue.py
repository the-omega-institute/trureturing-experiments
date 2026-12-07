"""Exact algebra for the residue in the material label coordinates."""

from fractions import Fraction as Q


def determinant(matrix: list[list[Q]]) -> Q:
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** column
        * value
        * determinant([row[:column] + row[column + 1 :] for row in matrix[1:]])
        for column, value in enumerate(matrix[0])
    )


def main() -> None:
    amplitude = Q(1, 5)
    # Rational proxy for e^phi and the spatial derivatives in the formula.
    conformal_factor = Q(5, 4)
    gradient = (Q(1, 15), Q(-1, 20), Q(1, 60))
    label_scale = amplitude**2 / conformal_factor**2
    label_jacobian = [[2 * label_scale, *(-2 * label_scale * p for p in gradient)]]
    label_jacobian += [
        [Q(0), *(-label_scale * (int(i == j) + gp) for j, gp in enumerate(gradient))]
        for i in range(3)
    ]
    coordinate_determinant = determinant(label_jacobian)
    assert coordinate_determinant == -2 * label_scale**4 * (1 + sum(gradient))
    physical_determinant = abs(coordinate_determinant) / conformal_factor**3
    c, d = Q(1, 2), Q(2, 3)
    coefficient_over_negative_i_times_pi_to_minus_two = (
        label_scale**2 * physical_determinant / (4 * c * d * (c + d))
    )
    correction = abs(1 + sum(gradient)) / conformal_factor**15
    assert coefficient_over_negative_i_times_pi_to_minus_two == Q(9, 7) * amplitude**12 * correction
    print("mixed residue: coefficient of -i epsilon^12 / pi² is 9/7 at leading order")


if __name__ == "__main__":
    main()
