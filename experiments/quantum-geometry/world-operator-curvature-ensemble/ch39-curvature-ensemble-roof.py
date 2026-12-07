"""Exact projectors, pinching, and rank-two population bounds for §39.13."""
from fractions import Fraction as Q


def projector(seed):
    norm_sq = sum(int(abs_square(z)) for z in seed)
    return tuple(tuple(components(a * b.conjugate(), norm_sq) for b in seed)
                 for a in seed)


def abs_square(z):
    return z.real**2 + z.imag**2


def components(z, denominator):
    # The inputs to the complex products are small Gaussian integers.
    real, imag = int(z.real), int(z.imag)
    assert z == complex(real, imag)
    return Q(real, denominator), Q(imag, denominator)


def pinch(matrix, eta):
    return tuple(tuple(pair if i == j else tuple((1 - eta) * x for x in pair)
                       for j, pair in enumerate(row))
                 for i, row in enumerate(matrix))


def purity(matrix):
    return sum(x*x + y*y for row in matrix for x, y in row)


def average(weighted_matrices):
    size = len(weighted_matrices[0][1])
    return tuple(tuple(tuple(sum(w * matrix[i][j][k] for w, matrix in weighted_matrices)
                            for k in range(2)) for j in range(size)) for i in range(size))


def mean_budget(weighted_matrices):
    return sum(w * (1 - purity(matrix)) for w, matrix in weighted_matrices)


def diagonal_steering(seed, eta, expected):
    size = len(seed)
    weights = [Q(x*x, sum(y*y for y in seed)) for x in seed]
    coordinates = [(weights[i], projector(tuple(int(j == i) for j in range(size))))
                   for i in range(size)]
    walsh = [(Q(1, size), projector(tuple(
        x * (-1)**(bin(i & label).count("1") % 2) for i, x in enumerate(seed))))
        for label in range(size)]
    before = average(coordinates)
    assert average(walsh) == before
    pinned = [(w, pinch(p, eta)) for w, p in walsh]
    assert average(pinned) == before == pinch(before, eta)
    assert mean_budget(coordinates) == 0
    assert mean_budget(pinned) == expected
    assert expected == eta * (2 - eta) * (1 - purity(before))
    print(f"diagonal {seed}: budget gap {expected}")


def compressed_population(rows):
    gram = [[sum(complex(row[i]).conjugate() * row[j] for row in rows) for j in range(2)]
            for i in range(2)]
    size = int(gram[0][0].real)
    assert gram == [[size, 0], [0, size]]
    offsets, coefficients = [], []
    for a, b in rows:
        product_ab = complex(a).conjugate() * b
        offsets.append(Q(int(abs_square(a) + abs_square(b)), 2 * size))
        coefficients.append((Q(int(product_ab.real), size), -Q(int(product_ab.imag), size),
                             Q(int(abs_square(a) - abs_square(b)), 2 * size)))
    quad = tuple(tuple(sum(v[i] * v[j] for v in coefficients) for j in range(3))
                 for i in range(3))
    return offsets, coefficients, quad


def rank_two(rows, eta, eigenvalues, expected):
    offsets, coeffs, quad = compressed_population(rows)
    assert quad == tuple(tuple(eigenvalues[i] if i == j else 0 for j in range(3))
                         for i in range(3))
    y_axis = projector(tuple(a + 1j * b for a, b in rows))
    assert all(y_axis[i][i] == (b + v[1], 0)
               for i, (b, v) in enumerate(zip(offsets, coeffs)))
    # These spinor branches have Bloch means (3/5, 0, 0) in both decompositions.
    x_chord = ((Q(4, 5), (1, 1)), (Q(1, 5), (1, -1)))
    z_chord = ((Q(1, 2), (3, 1)), (Q(1, 2), (1, 3)))
    ensembles = []
    for chord in (x_chord, z_chord):
        ensembles.append([(w, projector(tuple(a * u + b * v for a, b in rows)))
                          for w, (u, v) in chord])
    assert average(ensembles[0]) == average(ensembles[1])
    after = [[(w, pinch(matrix, eta)) for w, matrix in ensemble] for ensemble in ensembles]
    assert average(after[0]) == average(after[1])
    actual = tuple(mean_budget(ensemble) for ensemble in after)
    middle = sum((b + Q(3, 5) * row[0])**2 for b, row in zip(offsets, coeffs))
    coefficient = eta * (2 - eta)
    predicted = tuple(coefficient * (1 - middle - Q(16, 25) * eigenvalues[i])
                      for i in (0, 2))
    assert expected == predicted == actual
    print(f"rank two: {actual[1]} <= budget <= {actual[0]}, gap {actual[0] - actual[1]}")


def main():
    eta = Q(1, 2)
    diagonal_steering((1,) * 8, eta, Q(21, 32))
    diagonal_steering((2,) + (1,) * 7, eta, Q(147, 242))
    xy = ((1, 1), (1, -1), (1, 1j), (1, -1j), (0, 0), (0, 0))
    rank_two(((2, 0), (0, 2)) + xy, eta, (Q(1, 32), Q(1, 32), Q(1, 8)),
             (Q(75, 128), Q(1731, 3200)))
    rank_two(((1+1j, 0), (0, 1+1j)) + xy, eta, (Q(1, 18),) * 3,
             (Q(7, 12), Q(7, 12)))


if __name__ == "__main__":
    main()
