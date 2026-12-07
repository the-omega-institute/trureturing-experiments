"""Replay the continuum shift reduction on dyadic quadratures over Q."""

from fractions import Fraction


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def mul(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def solve(matrix, rhs):
    rows = [list(row) + [value] for row, value in zip(matrix, rhs)]
    for j in range(len(rows)):
        i = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[j][j]
        rows[j] = [value / pivot for value in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [a - row[j] * b for a, b in zip(row, rows[j])]
    return tuple(row[-1] for row in rows)


def weighted_dot(left, right, count):
    return dot(left, right) / count


def replay(count):
    # Unit spatial direction e_3, oblique mediator profiles, M_P=alpha=1, c_2=2/5.
    points = tuple(Fraction(2 * j + 1, 2 * count) for j in range(count))
    profile = tuple(((1 + t) / 2000, (1 - 2 * t) / 2000, t / 1000) for t in points)
    speed = tuple(Fraction(1, 2) + t / 4 for t in points)
    vacuum_shift = ((Fraction(1, 2), 0, 0), (0, Fraction(1, 2), 0),
                    (0, 0, Fraction(-2, 5)))
    rho_bound = Fraction(1, 250)
    rho_squared = sum(dot(x, x) for x in profile) / count
    assert rho_squared <= rho_bound**2

    def jt(samples):
        return tuple(sum(x[j] * s for x, s in zip(profile, samples)) / count for j in range(3))

    # The transverse spatial input is taken in a factor-i Fourier coordinate.
    # This real choice is one exact slice of the complex quadratic form.
    f0 = tuple(1 - 3 * t for t in points)
    g0 = tuple(2 * t - 1 for t in points)
    f = tuple(y + x[0] / 3 + x[1] / 7 - 2 * x[2] / 5 for y, x in zip(f0, profile))
    g = tuple(y + x[2] / 16 for y, x in zip(g0, profile))
    shifted = tuple(tuple(vacuum_shift[i][j] + sum(x[i] * x[j] for x in profile) / count
                          for j in range(3)) for i in range(3))
    shift = solve(shifted, jt(f))
    electric = mul(profile, shift)
    reduced = tuple(a - b for a, b in zip(f, electric))

    assert mul(vacuum_shift, shift) == jt(reduced)
    exact_stationary = dot(shift, mul(vacuum_shift, shift)) + weighted_dot(reduced, reduced, count)
    assert exact_stationary == weighted_dot(f, reduced, count)

    spread = 3 * rho_bound
    divergence = rho_bound / 4
    delta = rho_bound**2 / (Fraction(2, 5) - rho_bound**2)
    eta = (2 * spread + spread**2 + delta * (1 + spread)**2
           + Fraction(9, 16) * (2 * divergence + divergence**2))
    change = (exact_stationary - weighted_dot(f0, f0, count)
              - sum(c**2 * (b**2 - a**2) for c, a, b in zip(speed, g0, g)) / count)
    input_norm = (weighted_dot(f0, f0, count) + weighted_dot(g0, g0, count)
                  + Fraction(1, 9) + Fraction(1, 49) + Fraction(1, 25) + Fraction(1, 16))
    assert abs(change) <= eta * input_norm
    assert eta < Fraction(1, 8)
    limit = Fraction(7, 8)
    assert eta < limit / (1 + limit)
    assert Fraction(9, 16) + eta - (1 - eta) * limit**2 + 2 * eta * limit < 0


if __name__ == "__main__":
    for size in (8, 32, 128, 512):
        replay(size)
    print("Exact finite-rank elimination and uniform spectral estimates verified at 8–512 cells.")
