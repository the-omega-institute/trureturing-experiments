from fractions import Fraction as Q
from math import cos, exp, isclose, pi, sin, sqrt


def static_response(momentum_squared):
    # M_P²=eta=1, compact density chosen to have Fourier amplitude one here.
    determinant = (momentum_squared - Q(1, 2)) * (1 + momentum_squared) - 2 * momentum_squared**2
    response = (momentum_squared - Q(1, 2)) / determinant
    assert response == (1 - 2 * momentum_squared) / (2 * momentum_squared**2 - momentum_squared + 1)
    return response


p = sqrt((2 * sqrt(2) - 1) / 8)
q = sqrt((2 * sqrt(2) + 1) / 8)


def radial_profile(radius):
    return cos(q * radius) - sin(q * radius) / sqrt(7)


def static_force(radius):
    profile_derivative = -q * (sin(q * radius) + cos(q * radius) / sqrt(7))
    return exp(-p * radius) * (profile_derivative - (p + 1 / radius) * radial_profile(radius)) / (4 * pi * radius)


def numerical_transform(momentum):
    # Radial Fourier transform of the real-space response for M=1.
    def integrand(radius):
        argument = momentum * radius
        angular_factor = 1 if argument == 0 else sin(argument) / argument
        return -radius * exp(-p * radius) * radial_profile(radius) * angular_factor

    count = 16384
    last_radius = 32 / p
    step = last_radius / count
    middle = sum((4 if i % 2 else 2) * integrand(step * i) for i in range(1, count))
    return step * (integrand(0) + integrand(last_radius) + middle) / 3


def main():
    assert static_response(Q(0)) == 1
    assert static_response(Q(1, 4)) == Q(4, 7)
    assert static_response(Q(1, 2)) == 0
    assert static_response(Q(1)) == Q(-1, 2)
    for momentum in (Q(0), Q(1, 2), Q(1), Q(3)):
        assert isclose(numerical_transform(float(momentum)), float(static_response(momentum**2)), abs_tol=1e-8)
    for shell in range(1, 6):
        radius = shell * pi / q
        sign = "outward" if static_force(radius) > 0 else "inward"
        assert sign == ("outward" if shell % 2 else "inward")
        print(f"Shell {shell}: radial acceleration is {sign}.")
    print("The screened real-space kernel reproduces the static Fourier multiplier.")


if __name__ == "__main__":
    main()
