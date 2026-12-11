"""Exact polynomial checks for the finite-snapshot nullspace."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from hashlib import sha256
import sys


DIGEST = "43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2"


def add(first, second):
    coefficients = [Q(0)] * max(len(first), len(second))
    for poly in (first, second):
        for degree, coefficient in enumerate(poly):
            coefficients[degree] += coefficient
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def scale(polynomial, factor):
    return add([], [coefficient * factor for coefficient in polynomial])


def multiply(first, second):
    coefficients = [Q(0)] * (len(first) + len(second) - 1)
    for i, x in enumerate(first):
        for j, y in enumerate(second):
            coefficients[i + j] += x * y
    return add([], coefficients)


def derivative(polynomial):
    return [degree * coefficient for degree, coefficient in enumerate(polynomial) if degree]


def time_factor(times, order, target=None, canceled=0):
    result = [Q(1)]
    for index, time in enumerate(times):
        power = order + 1 - (canceled if index == target else 0)
        for _ in range(power):
            result = multiply(result, [time, Q(-1)])
    return result


def check_late_kernel(times, order, frequency, iterations):
    for index, time in enumerate(times):
        for jet in range(order + 1):
            # Remove the fixed phase exp(i*k*T_i). Differentiating
            # exp(i*k*(t-s))/(t-s) then yields (i*k)^(jet-j).
            real, imaginary = [], []
            for j in range(jet + 1):
                polynomial = time_factor(times, order, index, j + 1)
                phase = (jet - j) % 4
                coefficient = comb(jet, j) * factorial(j) * (-1)**j * frequency**(jet-j)
                term = scale(polynomial, coefficient * (-1 if phase >= 2 else 1))
                if phase % 2:
                    imaginary = add(imaginary, term)
                else:
                    real = add(real, term)
            if jet == 0:
                assert real
            # On exp(-i*k*s) the operator D^2+k^2 becomes D^2-2ikD.
            for _ in range(iterations):
                first, second = derivative(real), derivative(imaginary)
                real = add(derivative(first), scale(second, 2 * frequency))
                imaginary = add(derivative(second), scale(first, -2 * frequency))
            assert not real and not imaginary, (time, jet, frequency)


def check_commutators(times, order, frequency, iterations):
    multiplier = multiply([Q(0), Q(1)], time_factor(times, order))
    degree = len(multiplier) - 1

    def wave(polynomial):
        return add(derivative(derivative(polynomial)), scale(polynomial, frequency**2))

    data = [Q(2), Q(1), Q(-1)]
    powers = [data]
    for _ in range(iterations):
        powers.append(wave(powers[-1]))
    primitive = []
    for j in range(degree + 2):
        commutator = []
        # Expand ad_P^j(L) using the commuting left and right
        # compositions with P.
        for i in range(j + 1):
            exponent = iterations - 1 - j + i
            term = multiply(multiplier, powers[exponent])
            for _ in range(j - i):
                term = wave(term)
            commutator = add(commutator, scale(term, (-1)**i * comb(j, i)))
        if j <= degree:
            primitive = add(primitive, scale(commutator, (-1)**j))
        else:
            assert not commutator
    assert wave(primitive) == multiply(multiplier, powers[iterations])


def check_infinite_time_moments():
    # Use a signed polynomial density s−3/2 on [1,2]. The first
    # moment of its Cauchy expansion vanishes, but the next survives.
    def moment(order):
        high = Q(2**(order + 2) - 1, order + 2)
        low = Q(3, 2) * Q(2**(order + 1) - 1, order + 1)
        return high - low

    moments = [Q(0), Q(0)] + [moment(order) for order in range(5)]
    assert moments[2] == 0
    assert moments[3] == Q(1, 12)

    def derivative_in_time(coefficients):
        # If z=1/t, the time derivative is −z² d/dz.
        return [Q(0), Q(0)] + [-n * value for n, value in enumerate(coefficients) if n]

    energy_jet = derivative_in_time(moments)
    trace_jet = derivative_in_time(energy_jet)
    assert energy_jet[:5] == [0, 0, 0, 0, Q(-1, 4)]
    assert trace_jet[:6] == [0, 0, 0, 0, 0, Q(1)]


def main(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned trace-return README.")
    source = Path(arguments[0]) if arguments else Path(__file__).parent / "pinned" / "return.md"
    if sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise SystemExit(f"{source} does not match the pinned source.")

    times = (Q(5), Q(7))
    order = 3
    iterations = len(time_factor(times, order)) + 2
    for frequency in (Q(0), Q(3, 2)):
        check_late_kernel(times, order, frequency, iterations)
        check_commutators(times, order, frequency, iterations)
    check_infinite_time_moments()
    print("finite-slice cancellation, compact metric identity, and Cauchy moments passed")


if __name__ == "__main__":
    main(sys.argv[1:])
