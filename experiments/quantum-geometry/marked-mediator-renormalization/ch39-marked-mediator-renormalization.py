"""Check logarithmic shell increments and a finite squeezed trial."""

from fractions import Fraction
from math import isqrt, log, pi, sqrt
from pathlib import Path
from runpy import run_path


NEIGHBOR = Path(__file__).absolute().parent.parent / "marked-mediator-vacuum"
pair_weight = run_path(str(NEIGHBOR / "ch39-marked-mediator-vacuum.py"))["pair_weight"]


def paired_sums(t, radius, c_squared, mu_squared):
    """Return the two frequency-weighted sums with h=1 and f_hat(t)=1."""
    tx, ty, tz = t
    t_squared = tx**2 + ty**2 + tz**2
    radius_squared = radius**2
    symmetric, one_sided = 0.0, 0.0
    for x in range(-radius, radius + 1):
        x_squared = x**2
        y_max = isqrt(radius_squared - x_squared)
        for y in range(-y_max, y_max + 1):
            xy_squared = x_squared + y**2
            xy_dot_t = x * tx + y * ty
            z_max = isqrt(radius_squared - xy_squared)
            for z in range(-z_max, z_max + 1):
                k_squared = xy_squared + z**2
                k_dot_t = xy_dot_t + z * tz
                q_squared = k_squared - 2 * k_dot_t + t_squared
                if k_squared and 0 < q_squared <= radius_squared:
                    weight = pair_weight(
                        k_squared, q_squared, k_dot_t, t_squared, c_squared, mu_squared
                    ) / 16
                    w_k = sqrt(c_squared * k_squared + mu_squared)
                    w_q = sqrt(c_squared * q_squared + mu_squared)
                    symmetric += weight / (w_k + w_q)
                    one_sided += weight / w_q
    return symmetric, one_sided


def product(left, right):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*right))
        for row in left
    )


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def inverse(matrix):
    (a, b), (c, d) = matrix
    determinant = a * d - b * c
    return ((d / determinant, -b / determinant), (-c / determinant, a / determinant))


def squeezed_test():
    frequencies = (2, 4)
    mat_a = ((3, 1), (1, 5))
    mat_b = ((0, 1), (1, 1))
    mat_y = tuple(
        tuple(Fraction(b, frequencies[i] + frequencies[j]) for j, b in enumerate(row))
        for i, row in enumerate(mat_b)
    )
    y_squared = product(mat_y, mat_y)
    symmetric = trace(product(mat_b, mat_y))
    assert symmetric == 2 * sum(w * y_squared[i][i] for i, w in enumerate(frequencies))
    assert product(mat_y, mat_a) != product(mat_a, mat_y)

    alpha = Fraction(1, 8)
    denominator = tuple(
        tuple(Fraction(i == j) - alpha**2 * item for j, item in enumerate(row))
        for i, row in enumerate(y_squared)
    )
    covariance = inverse(denominator)
    number_term = alpha**2 * trace(product(mat_a, product(y_squared, covariance)))
    pair_term = -alpha * trace(product(mat_b, product(mat_y, covariance)))
    assert number_term >= 0 and pair_term < -alpha * symmetric
    energy = number_term + pair_term
    assert energy < -alpha * symmetric / 2
    print(f"rational two-mode squeezed energy={energy}")


def main():
    squeezed_test()
    c_squared, mu_squared = 0.64, 1.7
    for t in ((1, 0, 0), (1, 2, 0)):
        t_squared = sum(k**2 for k in t)
        lower = paired_sums(t, 32, c_squared, mu_squared)
        upper = paired_sums(t, 64, c_squared, mu_squared)
        base = pi * sqrt(c_squared) * t_squared**2 / 30
        normalized = tuple(
            (u - l) / (log(2) * base * factor)
            for u, l, factor in zip(upper, lower, (1, 2))
        )
        print(f"t={t}, normalized log increments: {normalized[0]:.6f}, {normalized[1]:.6f}")
        assert all(abs(value - 1) < 0.10 for value in normalized)
    assert paired_sums((0, 0, 0), 8, c_squared, mu_squared) == (0, 0)


if __name__ == "__main__":
    main()
