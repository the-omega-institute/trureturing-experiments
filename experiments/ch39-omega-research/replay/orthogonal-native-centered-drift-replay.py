from fractions import Fraction as Q
from itertools import product


def check_centered_variance():
    coefficients = (Q(1, 3), Q(-5, 7), Q(2, 9), Q(4, 11))
    amplitude = Q(1, 25)
    values = [amplitude + sum(sign * weight for sign, weight in zip(signs, coefficients))
              for signs in product((-1, 1), repeat=len(coefficients))]
    assert sum(values) / len(values) == amplitude
    assert sum(value**2 for value in values) / len(values) == amplitude**2 + sum(
        weight**2 for weight in coefficients
    )
    print('PASS: zero-mean cross-term cancellation in the leading second moment.')


def check_geometric_average():
    cosine, sine = Q(3, 5), Q(4, 5)
    double_cosine, double_sine = cosine*cosine - sine*sine, 2*cosine*sine
    x, y = Q(5, 13), Q(12, 13)
    first = (x*x - y*y, 2*x*y)
    totals = (Q(0), Q(0))
    square_sum = Q(0)
    for n in range(1, 15):
        square_sum += x*x
        totals = (totals[0] + x*x - y*y, totals[1] + 2*x*y)
        x, y = cosine*x - sine*y, sine*x + cosine*y
        assert 2*square_sum - n == totals[0]
        assert ((1-double_cosine)*totals[0]+double_sine*totals[1],
                (1-double_cosine)*totals[1]-double_sine*totals[0]) == (
                    first[0] - (x*x-y*y), first[1] - 2*x*y
                )
    for center_amplitude in (Q(0), Q(1, 9), Q(2, 3), Q(1)):
        cone_projection = Q(2, 3) * (1 - center_amplitude)
        gradient_squared = cone_projection / 3
        increment_squared = 2 * (1 - cosine) / 3
        assert gradient_squared * increment_squared / 2 == (
            2 * (1-cosine) * (1-center_amplitude) / 27
        )
    print('PASS: bounded geometric remainder and the cone variance coefficient.')


def check_averaged_generator():
    cosine, sine = Q(-3, 5), Q(4, 5)
    # A rational test axis of latitude component 2 and horizontal length 1.
    # The normalized physical formula follows with horizontal squared length 1/3.
    a = (1, 0, 2)
    b = (cosine, -sine, 2)
    average_square = [[Q(0) for _ in range(3)] for _ in range(3)]
    average_cross = [Q(0), Q(0), Q(0)]
    for _ in range(4):
        displacement = tuple(y-x for x, y in zip(a, b))
        for row in range(3):
            for column in range(3):
                average_square[row][column] += Q(displacement[row]*displacement[column], 8)
        cross = (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
        for row, entry in enumerate(cross):
            average_cross[row] += Q(entry, 8)
        a = (-a[1], a[0], a[2])
        b = (-b[1], b[0], b[2])
    diffusion = (1-cosine)/2
    assert average_square == [[diffusion, 0, 0], [0, diffusion, 0], [0, 0, 0]]
    assert average_cross == [0, 0, -sine/2]
    assert (Q(2, 3)**2 + 2*Q(1, 6)**2) / 3 == Q(1, 6)
    print('PASS: transverse diffusion, signed axial drift, and the invariant 1/6 limit.')


if __name__ == '__main__':
    check_centered_variance()
    check_geometric_average()
    check_averaged_generator()
