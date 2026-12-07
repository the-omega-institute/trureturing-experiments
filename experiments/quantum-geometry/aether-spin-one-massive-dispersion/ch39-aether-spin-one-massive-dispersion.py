from fractions import Fraction as Q
from math import hypot, pi, sqrt, tan


MASS_SQUARED = ((Q(147, 64), Q(3, 2)), (Q(3, 2), Q(121, 64)))


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in columns) for row in left)


def inverse(matrix):
    (a, b), (c, d) = matrix
    determinant = a * d - b * c
    return ((d / determinant, -b / determinant), (-c / determinant, a / determinant))


def check_resolvent_insertion():
    for scale in (Q(1), Q(10), Q(100)):
        massless = ((scale**2 * Q(5, 4), 0), (0, scale**2 * Q(7, 4)))
        massive = tuple(
            tuple(a + b for a, b in zip(row_a, row_b))
            for row_a, row_b in zip(massless, MASS_SQUARED)
        )
        g0, gm = inverse(massless), inverse(massive)
        difference = tuple(tuple(a - b for a, b in zip(ra, rb)) for ra, rb in zip(gm, g0))
        insertion = multiply(multiply(g0, MASS_SQUARED), gm)
        assert difference == tuple(tuple(-entry for entry in row) for row in insertion)
        assert max(abs(entry) for row in difference for entry in row) < 2 / scale**4


def modes(radius_squared, mass_scale):
    coordinate = radius_squared - 13 * mass_scale / 16
    gap = hypot(coordinate, 6 * mass_scale)
    trace_part = 2.5 * mass_scale + coordinate / 2
    light = sqrt(trace_part - gap / 4)
    heavy = sqrt(trace_part + gap / 4)
    # Choose the heavy eigenvector with nonnegative entries, and the orthogonal
    # light eigenvector. The special massless basis avoids division by mass.
    if mass_scale == 0:
        return ((light, (-1.0, 0.0)), (heavy, (0.0, 1.0)))
    ratio = (gap + coordinate) / (6 * mass_scale)
    norm = hypot(1, ratio)
    return ((light, (-ratio / norm, 1 / norm)), (heavy, (1 / norm, ratio / norm)))


def anchor_moment(mass_scale, cells):
    # This is the analytic kernel's third Taylor coefficient in w² at w=i,
    # integrated directly in the normalized daughter momentum variables.
    total = [0.0, 0.0, 0.0]
    for i in range(cells):
        pz = tan(pi * ((i + 0.5) / cells - 0.5))
        dz = pi * (1 + pz**2) / cells
        for j in range(cells):
            fraction = (j + 0.5) / cells
            transverse = fraction / (1 - fraction)
            dr = 1 / (cells * (1 - fraction)**2)
            first = modes(pz**2 + transverse**2, mass_scale)
            second = modes((1 - pz)**2 + transverse**2, mass_scale)
            cylindrical_weight = dz * dr * transverse**3 / (32 * pi**2)

            for a, b, identical_weight in ((0, 0, 0.5), (1, 0, 1), (1, 1, 0.5)):
                ea, va = first[a]
                eb, vb = second[b]
                energy = ea + eb
                overlap = va[0] * vb[0] + va[1] * vb[1]
                wave = sqrt(2) * (0.75 * va[0] * vb[0] + 0.25 * va[1] * vb[1])
                shift = -overlap
                dispersion = 2 * energy / (energy**2 + 1)**4
                weight = (cylindrical_weight * identical_weight * dispersion
                          * (ea - eb)**2 / (ea * eb))
                for index, entry in enumerate((wave**2, wave * shift, shift**2)):
                    total[index] += weight * entry
    return tuple(total)


def main():
    check_resolvent_insertion()
    reference = anchor_moment(0, 72)
    errors = []
    for mass_scale in (0.01, 0.001, 0.0001):
        observation = anchor_moment(mass_scale, 72)
        error = max(abs(a - b) for a, b in zip(reference, observation))
        errors.append(error)
        print(f"scaled mass squared {mass_scale:g}, matrix moment error {error:.8g}")
    assert errors[2] < errors[1] < errors[0] and errors[-1] < 2e-6


if __name__ == "__main__":
    main()
