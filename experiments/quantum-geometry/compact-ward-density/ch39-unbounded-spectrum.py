"""Replay the exact eight-slot overlap in Q(sqrt(2))."""

from fractions import Fraction


# Each pair (a, b) represents a + b sqrt(2).
COSINES = (
    (1, 0), (0, Fraction(1, 2)), (0, 0), (0, Fraction(-1, 2)),
    (-1, 0), (0, Fraction(-1, 2)), (0, 0), (0, Fraction(1, 2)),
)


def linear_combination(weights, values):
    return tuple(sum(weight*value[coordinate] for weight, value in zip(weights, values))
                 for coordinate in range(2))


def product(left, right):
    a, b = left
    c, d = right
    return a*c+2*b*d, a*d+b*c


def nonnegative(value):
    a, b = value
    if a >= 0 and b >= 0:
        return True
    if a < 0 and b < 0:
        return False
    if a < 0:
        return 2*b*b >= a*a
    return a*a >= 2*b*b


def amplitude(weights, frequency_indices, time):
    phases = tuple(index*time % 8 for index in frequency_indices)
    real_terms = tuple(product(weight, COSINES[phase]) for weight, phase in zip(weights, phases))
    imaginary_terms = tuple(product(weight, COSINES[(phase+2) % 8])
                            for weight, phase in zip(weights, phases))
    return (linear_combination((1,)*8, real_terms),
            linear_combination((1,)*8, imaginary_terms))


def main():
    r = Fraction(1, 2)
    coefficients = tuple(a/8 for a in (Fraction(1), 2*r**7, 2*r**6, 2*r**5, r**4))
    weights = tuple(linear_combination(coefficients, tuple(COSINES[(j*k) % 8] for j in range(5)))
                    for k in range(8))
    lower_bound = (1-2*r**7-2*r**6-2*r**5-r**4)/8
    assert lower_bound == Fraction(53, 512)
    assert all(nonnegative((a-lower_bound, b)) for a, b in weights)
    assert linear_combination((1,)*8, weights) == (1, 0)

    frequency_indices = tuple(range(8))
    centered_indices = (0, 1, 2, 3, -4, -3, -2, -1)
    expected = (1, r**7, r**6, r**5, r**4, r**5, r**6, r**7, 1)
    for time, target in enumerate(expected):
        real, imaginary = amplitude(weights, frequency_indices, time)
        assert (real, imaginary) == amplitude(weights, centered_indices, time)
        assert (real, imaginary) == ((target, 0), (0, 0))
        real_square = product(real, real)
        imaginary_square = product(imaginary, imaginary)
        probability, radical_part = linear_combination((1, 1), (real_square, imaginary_square))
        assert radical_part == 0
        if 4 <= time <= 7:
            assert probability == r**(2*time)
            print(f"t={time}: amplitude {target}, matching probability {probability}")
        if time == 8:
            assert probability == 1 and probability-r**16 == Fraction(65535, 65536)
            print(f"t=8: finite probability {probability}, exponential probability {r**16}, "
                  f"gap {probability-r**16}")

    print(f"Eight normalized weights, each at least {lower_bound}, verified exactly.")


if __name__ == "__main__":
    main()
