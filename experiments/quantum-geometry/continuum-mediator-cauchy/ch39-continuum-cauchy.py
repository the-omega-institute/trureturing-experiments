"""A periodic rank-one species fixture for a uniform energy and difference bound."""

from fractions import Fraction


MODES = (-2, -1, 0, 1, 2)
EPSILON = Fraction(1, 4)


def inner_species(left, right):
    return sum(a * b for a, b in zip(left, right)) / len(left)


def inner(left, right):
    return sum(inner_species(a, b) for a, b in zip(left, right))


def neighbors(values, index):
    return sum(values[j] for j in (index - 1, index + 1) if 0 <= j < len(values))


def solve(matrix, right):
    rows = [list(row) + [value] for row, value in zip(matrix, right)]
    count = len(rows)
    for j in range(count):
        pivot = rows[j][j]
        assert pivot != 0
        rows[j] = [value / pivot for value in rows[j]]
        for i in range(count):
            if i != j:
                rows[i] = [a - rows[i][j] * b for a, b in zip(rows[i], rows[j])]
    return tuple(row[-1] for row in rows)


def mass_action(state, profile, amplitude=EPSILON, identity=True):
    active = tuple(inner_species(profile, row) for row in state)
    return tuple(tuple((value if identity else 0) + amplitude * x * neighbors(active, i) / 2
                       for x, value in zip(profile, row)) for i, row in enumerate(state))


def mass_inverse(right, profile):
    count = len(right)
    active = tuple(inner_species(profile, row) for row in right)
    coupling = EPSILON * inner_species(profile, profile) / 2
    small_matrix = tuple(tuple(Fraction(i == j) + coupling * (abs(i - j) == 1)
                               for j in range(count)) for i in range(count))
    contracted = solve(small_matrix, active)
    return tuple(tuple(value - EPSILON * x * neighbors(contracted, i) / 2
                       for x, value in zip(profile, row)) for i, row in enumerate(right))


def subtract(left, right):
    return tuple(tuple(a - b for a, b in zip(row, other)) for row, other in zip(left, right))


def check_species(count):
    species = tuple(Fraction(2 * j + 1, 2 * count) for j in range(count))
    profile = tuple(t / 2 for t in species)
    perturbed = tuple(x + (1 - t) / count for x, t in zip(profile, species))
    speed = tuple(Fraction(1, 3) + t / 5 for t in species)
    state = tuple(tuple(Fraction(1, 7) + (abs(mode) + 1) * t / 9 for t in species)
                  for mode in MODES)
    # The initial Fourier coefficients are real. The time derivative is -i times
    # the quantity solved below, from M du/dt + D d u/dx = 0.
    gradient = tuple(tuple(c * mode * value for c, value in zip(speed, row))
                     for mode, row in zip(MODES, state))
    flux_a = mass_inverse(gradient, profile)
    flux_b = mass_inverse(gradient, perturbed)
    assert mass_action(flux_a, profile) == gradient
    assert mass_action(flux_b, perturbed) == gradient

    norm_bound = Fraction(1)
    eigen_floor = 1 - EPSILON * norm_bound**2
    assert inner_species(profile, profile) <= norm_bound**2
    assert inner_species(perturbed, perturbed) <= norm_bound**2
    assert inner(state, mass_action(state, profile)) >= eigen_floor * inner(state, state)

    amplitude_rate = Fraction(3, 5)
    energy_derivative = inner(state, mass_action(state, profile, amplitude_rate, identity=False))
    assert abs(energy_derivative) <= amplitude_rate * norm_bound**2 * inner(state, state)

    # M_x (flux_x - flux_y) = (M_y - M_x) flux_y.  The rank-one
    # perturbation bound is Lipschitz in the weighted species norm.
    flux_delta = subtract(flux_a, flux_b)
    residual = subtract(mass_action(flux_b, perturbed), mass_action(flux_b, profile))
    assert mass_action(flux_delta, profile) == residual
    profile_delta = tuple(a - b for a, b in zip(profile, perturbed))
    bound_squared = ((2 * EPSILON * norm_bound / eigen_floor)**2
                     * inner_species(profile_delta, profile_delta) * inner(flux_b, flux_b))
    assert inner(flux_delta, flux_delta) <= bound_squared


if __name__ == "__main__":
    for sample_count in (8, 32, 128, 512):
        check_species(sample_count)
    print("Uniform periodic energy and active profile difference verified with exact rationals.")
