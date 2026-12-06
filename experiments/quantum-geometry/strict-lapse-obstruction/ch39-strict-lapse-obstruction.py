"""Exact staggered lapse energies and a two-mode scalar critical example."""

from fractions import Fraction
from itertools import product


SPACINGS = (1, 2, 4, 4)


def grid(periods):
    return product(*(range(period) for period in periods))


def shifted(site, axis, offset, periods):
    return site[:axis] + ((site[axis] + offset) % periods[axis],) + site[axis + 1 :]


def second_difference(field, site, axis, periods):
    forward = field[shifted(site, axis, 1, periods)]
    backward = field[shifted(site, axis, -1, periods)]
    return (forward - 2 * field[site] + backward) * Fraction(1, SPACINGS[axis] ** 2)


def kg(field, periods):
    return {
        site: -second_difference(field, site, 0, periods)
        + sum(second_difference(field, site, j, periods) for j in range(1, 4))
        for site in field
    }


def mean(values):
    return sum(values, Fraction(0)) / len(values)


def inner(left, right):
    return mean([left[site] * right[site] for site in left])


def mean_energies(field, periods):
    square = {site: value**2 for site, value in field.items()}
    residual = kg(field, periods)
    stress = {}
    for site, value in field.items():
        forward = field[shifted(site, 0, 1, periods)]
        backward = field[shifted(site, 0, -1, periods)]
        improvement = sum(
            second_difference(square, site, j, periods) for j in range(1, 4)
        ) / 4
        stress[site] = (value**2 - forward * backward) / (2 * SPACINGS[0] ** 2)
        stress[site] += improvement

    energy = mean(list(stress.values()))
    improved = mean([
        value - field[site] * residual[site] / 2 for site, value in stress.items()
    ])
    shift_square = mean([
        (field[shifted(site, 0, 2, periods)] - value) ** 2
        for site, value in field.items()
    ])
    shift_energy = shift_square / (4 * SPACINGS[0] ** 2)
    assert energy == shift_energy
    assert improved == energy - inner(field, residual) / 2
    return energy, improved


def check_lattice():
    periods = (6, 2, 1, 1)
    cosine = tuple(Fraction(c, 2) for c in (2, 1, -1, -2, -1, 1))
    free = {site: cosine[site[0]] * (-1) ** site[1] for site in grid(periods)}
    nyquist = {site: Fraction((-1) ** site[0]) for site in grid(periods)}
    assert mean(list(free.values())) == mean(list(nyquist.values())) == 0
    assert inner(free, free) == Fraction(1, 2)
    assert inner(nyquist, nyquist) == 1
    assert inner(free, nyquist) == 0
    assert all(value == 0 for value in kg(free, periods).values())
    assert kg(nyquist, periods) == {site: 4 * value for site, value in nyquist.items()}
    assert mean_energies(free, periods) == (Fraction(3, 8), Fraction(3, 8))
    assert mean_energies(nyquist, periods) == (0, -2)
    print("Free mode mean improved energy 3/8, temporal Nyquist energy -2")

    mixtures = ((Fraction(1, 4), Fraction(-1, 8)), (Fraction(-2, 3), Fraction(1, 5)))
    for u, v in mixtures:
        field = {site: u * free[site] + v * nyquist[site] for site in free}
        expected = Fraction(3, 8) * u**2
        assert mean_energies(field, periods) == (expected, expected - 2 * v**2)
        shifted_field = {site: value + 5 for site, value in field.items()}
        assert mean_energies(shifted_field, periods) == mean_energies(field, periods)
    print("Mixed mode energies and invariance under a constant shift verified")


def check_empty_shell():
    periods = (2, 2, 1, 1)
    # The four sign characters are an orthogonal basis of this box.
    characters = [
        {site: Fraction((-1) ** (t * site[0] + x * site[1])) for site in grid(periods)}
        for t, x in product((0, 1), repeat=2)
    ]
    for i, (character, eigenvalue) in enumerate(zip(characters, (0, -1, 4, 3))):
        assert kg(character, periods) == {
            site: eigenvalue * value for site, value in character.items()
        }
        for j, other in enumerate(characters):
            assert inner(character, other) == (i == j)
    print("Empty nonconstant shell verified on the two-by-two box")


def model_derivatives(lapse, u, v, m, kappa, pure_metric):
    shifted_amplitude = v + u**3
    d_u = 12 * u**2 * shifted_amplitude + Fraction(3, 8) * kappa * lapse * u
    d_v = 4 * shifted_amplitude - 2 * kappa * lapse * v
    d_lapse = kappa * (Fraction(3, 16) * u**2 - v**2)
    d_m = Fraction(0)
    if pure_metric:
        d_lapse -= kappa * (Fraction(3, 16) * m**4 - m**12)
        d_m = -kappa * lapse * (Fraction(3, 4) * m**3 - 12 * m**11)
    return d_lapse, d_u, d_v, d_m


def check_model():
    for kappa in (-1, 1):
        for m in (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)):
            u = m**2
            v = -u**3
            d_lapse, d_u, d_v, d_m = model_derivatives(0, u, v, m, kappa, False)
            assert v != 0
            assert d_u == d_v == d_m == 0
            assert d_lapse == kappa * (Fraction(3, 16) * u**2 - u**6)
            assert kappa * d_lapse >= Fraction(3, 32) * u**2
            assert model_derivatives(0, u, v, m, kappa, True) == (0, 0, 0, 0)
    print("Both coupling signs verified with and without the pure metric term")


def main():
    assert sum(Fraction(SPACINGS[0], a) ** 2 for a in SPACINGS[1:]) == Fraction(3, 8)
    check_lattice()
    check_empty_shell()
    check_model()


if __name__ == "__main__":
    main()
