"""Check the curvature, squared-mode equation, and outgoing phase difference."""

from cmath import exp
from fractions import Fraction
from math import sqrt


def radiation_branch(scale):
    """Return a' and a''/a for the exact conformal branch with A=beta=1."""
    root = sqrt(1 - 4/scale**4)
    hubble_squared = 2/(scale**4*(1 + root))
    return scale**2*sqrt(hubble_squared), -2*scale**2*hubble_squared**2/root


def check_curvature():
    for scale in (4, 8, 16):
        conformal_velocity, curvature = radiation_branch(scale)
        step = 1e-3
        forward = radiation_branch(scale + step)[0]
        backward = radiation_branch(scale - step)[0]
        derivative = (forward - backward)/(2*step)
        assert abs(derivative*conformal_velocity/(scale*curvature) - 1) < 3e-5
        assert abs(-curvature*scale**6/2 - 1) < 0.04


def multiply(a, b, degree):
    return [sum(a[j]*b[n-j] for j in range(n + 1)) for n in range(degree + 1)]


def check_symmetric_square():
    # Use rational Taylor data and evolve the second-order mode independently.
    potential = [Fraction(x, 13) for x in (7, -5, 9, -11, 8, 3, -17, 2, 10)]
    mode = [Fraction(2, 3), Fraction(-7, 5)]
    for n in range(9):
        mode.append(-sum(potential[j]*mode[n-j] for j in range(n + 1))/((n+1)*(n+2)))
    square = multiply(mode, mode, 10)
    derivative = [j*square[j] for j in range(1, 11)]
    potential_derivative = [j*potential[j] for j in range(1, 9)]
    cross = multiply(potential, derivative, 7)
    other = multiply(potential_derivative, square, 7)
    for n in range(8):
        assert (n+1)*(n+2)*(n+3)*square[n+3] + 4*cross[n] + 2*other[n] == 0
    print("Exact rational squared-mode identity through degree seven.")


def phase_difference(match, steps_per_unit):
    # m=A=beta=1, |k|=0.7, xi_1=1/2, xi_2=0, and difference potential
    # 3 a''/a. Evolve the reference and its difference in scale a, to avoid
    # subtracting two independently integrated oscillatory solutions.
    k_squared, delta_xi = 0.49, 0.5
    _, curvature = radiation_branch(match)
    reference = sqrt(match**2 + k_squared - curvature)
    other = sqrt(match**2 + k_squared + (6*delta_xi - 1)*curvature)
    value = 1/sqrt(2*reference)
    velocity = (-1j*reference - 1/(2*match))*value
    shifted = value*sqrt(reference/other)*exp(-1j*delta_xi/match**6)
    shifted_velocity = (-1j*other - 1/(2*match))*shifted
    state = (value, velocity, shifted-value, shifted_velocity-velocity)

    def rhs(scale, state):
        position, velocity, difference, variation = state
        scale_velocity, curvature = radiation_branch(scale)
        frequency_squared = scale**2 + k_squared - curvature
        shift = 6*delta_xi*curvature
        return (velocity/scale_velocity, -frequency_squared*position/scale_velocity,
                variation/scale_velocity,
                -((frequency_squared + shift)*difference + shift*position)/scale_velocity)

    def advance(state, derivative, step):
        return tuple(x + step*dx for x, dx in zip(state, derivative))

    step = -1/steps_per_unit
    samples = {}
    for index in range((match - 6)*steps_per_unit):
        scale = match + index*step
        middle = scale + step/2
        k1 = rhs(scale, state)
        k2 = rhs(middle, advance(state, k1, step/2))
        k3 = rhs(middle, advance(state, k2, step/2))
        k4 = rhs(scale + step, advance(state, k3, step))
        state = advance(state, tuple(a + 2*b + 2*c + d
                                     for a, b, c, d in zip(k1, k2, k3, k4)), step/6)
        if (index + 1) % steps_per_unit == 0:
            endpoint = match - (index + 1)//steps_per_unit
            if endpoint in (6, 8, 10):
                actual = state[2]/state[0]
                samples[endpoint] = actual/(-1j*delta_xi/endpoint**6)
    return samples


if __name__ == "__main__":
    check_curvature()
    check_symmetric_square()
    earlier = phase_difference(16, 256)
    later = phase_difference(20, 512)
    for scale, ratio in later.items():
        assert abs(ratio - earlier[scale]) < 0.002
        assert 2.8 < abs(ratio - 1)*scale**2 < 3.2
        print(f"a={scale}: mixing phase divided by leading term {ratio:.9f}")
