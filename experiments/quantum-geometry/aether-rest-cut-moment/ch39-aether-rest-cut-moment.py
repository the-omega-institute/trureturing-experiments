from fractions import Fraction as Q


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in transpose(right))
        for row in left
    )


def subtract(left, right):
    return tuple(tuple(a - b for a, b in zip(row_a, row_b)) for row_a, row_b in zip(left, right))


def commutator(left, right):
    return subtract(multiply(left, right), multiply(right, left))


def diagonal(values):
    return tuple(
        tuple(value if i == j else 0 for j in range(len(values)))
        for i, value in enumerate(values)
    )


def check_moment(energies, gradient, basis):
    size = len(energies)
    assert multiply(transpose(basis), basis) == diagonal((1,) * size)
    squared_energies = diagonal(tuple(energy**2 for energy in energies))
    assert multiply(squared_energies, basis) == multiply(basis, squared_energies)
    rotated_gradient = multiply(multiply(transpose(basis), gradient), basis)
    rotated_mass = subtract(squared_energies, rotated_gradient)
    skew = commutator(rotated_mass, rotated_gradient)
    from_vertices = Q(0)
    from_commutator = Q(0)
    for i, energy_i in enumerate(energies):
        for j, energy_j in enumerate(energies):
            vertex = (energy_i - energy_j) * rotated_gradient[i][j]
            assert (energy_i + energy_j) * vertex == skew[i][j]
            weight = 1 / (energy_i * energy_j)
            from_vertices += weight * (energy_i + energy_j)**2 * vertex**2
            from_commutator += weight * skew[i][j]**2
    assert from_vertices == from_commutator
    return from_commutator


def main():
    energies = (Q(2), Q(2), Q(3))
    gradient = (
        (Q(1, 2), Q(1, 8), Q(1, 8)),
        (Q(1, 8), Q(1, 2), Q(1, 16)),
        (Q(1, 8), Q(1, 16), Q(1, 2)),
    )
    identity = diagonal((1, 1, 1))
    rotation = ((Q(5, 13), -Q(12, 13), 0), (Q(12, 13), Q(5, 13), 0), (0, 0, 1))
    rotated_gradient = multiply(multiply(transpose(rotation), gradient), rotation)
    assert (rotated_gradient[0][2], rotated_gradient[1][2]) == (Q(11, 104), -Q(19, 208))
    moment = check_moment(energies, gradient, identity)
    assert moment > 0 and moment == check_moment(energies, gradient, rotation)
    assert check_moment(energies, diagonal((Q(1, 2), Q(1, 2), Q(1, 2))), identity) == 0

    source = (Q(2), -Q(3), Q(1))
    for sign in (-1, 1):
        word = tuple((1 + sign) * coordinate for coordinate in source)
        pair_value = moment * sum(coordinate**2 for coordinate in word)
        assert (pair_value == 0) == (sign == -1)

    radius_sq = Q(13, 16)
    gradients = (Q(1, 4), Q(3, 4))
    entry = Q(3, 2)
    skew_entry = entry * (gradients[1] - gradients[0])
    assert skew_entry == Q(3, 4)
    squared_norms = []
    for radius_test_sq in (0, radius_sq, Q(2)):
        a, d = (Q(5, 2) + (radius_test_sq - radius_sq) * c for c in gradients)
        determinant = a * d - entry**2
        assert a > 0 and determinant > 0
        squared_norms.append(4 * skew_entry**4 / determinant)
    assert squared_norms[0] > squared_norms[1] > squared_norms[2]
    fixture_norm = 2 * skew_entry**2 / (2 * 1)
    assert fixture_norm == Q(9, 16) and fixture_norm**2 == squared_norms[1]
    assert radius_sq**2 * fixture_norm / 24 == Q(507, 32768)
    print("Degenerate three-species weighted commutator norm:", moment)
    print("Two-species pi-weighted radial moment:", Q(507, 32768))


if __name__ == "__main__":
    main()
