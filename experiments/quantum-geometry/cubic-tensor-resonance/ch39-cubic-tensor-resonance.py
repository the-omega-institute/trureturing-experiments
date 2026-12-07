"""Exact checks for cubic volume-clock dressing and a mixed resonance."""

from fractions import Fraction as F


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_channel(mass_scale, pell_x, pell_y):
    frequency = mass_scale * pell_y
    transverse_momentum = mass_scale * pell_x
    tensor = (0, 0, 2 * frequency)
    left = (transverse_momentum, 0, frequency)
    right = (-transverse_momentum, 0, frequency)
    daughter_polarization = (0, 1, 0)
    plus_tensor = (1, -1, 0)
    speed_squared = F(1, 4)
    mass_squared = F(mass_scale**2, 2)
    assert add(left, right) == tensor
    assert dot(left, daughter_polarization) == dot(right, daughter_polarization) == 0
    assert sum(plus_tensor) == 0
    assert tuple(a * b for a, b in zip(plus_tensor, tensor)) == (0, 0, 0)
    assert dot(plus_tensor, plus_tensor) == 2
    assert speed_squared * dot(left, left) + mass_squared == frequency**2
    assert speed_squared * dot(right, right) + mass_squared == frequency**2

    # The inverse y metric is e^(2Q), while the inverse x*y product is one.
    inverse_y_slope = 2
    inverse_xy_slope = -2 + inverse_y_slope
    assert inverse_xy_slope == 0
    classical_vertex = inverse_y_slope * (
        frequency**2 - speed_squared * left[2] * right[2] + mass_squared
    )
    assert classical_vertex == F(3, 2) * frequency**2 + mass_scale**2

    antitensor = tuple(-component for component in tensor)
    assert add(tensor, antitensor) == add(add(left, right), antitensor) == (0, 0, 0)
    pair_energy = 2 * abs(tensor[2])
    assert pair_energy == 4 * frequency == frequency + frequency + abs(tensor[2])

    # These are squared entries in units where M_P^2 V_0 = 1.
    hamiltonian_entry_squared = classical_vertex**2 * F(1, 32 * frequency**3)
    volume_coefficient = F(2, 3) + F(13, 12)
    clock_b = 1 / (18 * volume_coefficient)
    for extra_energy in (0, 3):
        clock_entry_squared = hamiltonian_entry_squared / (
            4 * clock_b * (pair_energy + extra_energy)
        )
        expected = (F(3, 2) + F(1, pell_y**2)) ** 2 / (
            512 * clock_b * (1 + F(extra_energy, pair_energy))
        )
        assert clock_entry_squared == expected
    return hamiltonian_entry_squared


def test():
    assert check_channel(1, 1, 1) == F(25, 128)
    assert 2 * 26676 == F(106704, 2)
    pell_x, pell_y = 1, 1
    clock_b = 1 / (18 * (F(2, 3) + F(13, 12)))
    assert F(3, 2) ** 2 / (512 * clock_b) == F(567, 4096)
    for index in range(12):
        assert pell_x**2 - 3 * pell_y**2 == -2
        if index == 1:
            assert (pell_x, pell_y) == (5, 3)
        check_channel(26676, pell_x, pell_y)
        next_x, next_y = 2 * pell_x + 3 * pell_y, pell_x + 2 * pell_y
        assert next_x > pell_x and next_y > pell_y
        pell_x, pell_y = next_x, next_y

    # G=sqrt(H) example with E_i=1, E_f=4 and H3_fi=2.
    # The generator is the same for both H and G.
    e_i, e_f, matrix_element = F(1), F(4), F(2)
    generator = matrix_element / (e_i - e_f)
    assert matrix_element + (e_f - e_i) * generator == 0
    assert matrix_element / (2 + 1) + (2 - 1) * generator == 0
    # Resonant transition: the commutator term vanishes for any generator.
    e_i = e_f
    assert matrix_element + (e_f - e_i) * generator == matrix_element > 0
    print("Tensor–mediator resonance, normalized vertex and dressing divisor verified.")


if __name__ == "__main__":
    test()
