"""Replay additive soft cancellation, a rational boost, and the angular entropy law."""

from collections import defaultdict
from fractions import Fraction as Q
from math import cos, log, pi, sin, sqrt


AXES = range(3)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def scale(vector, factor):
    return tuple(factor * value for value in vector)


def lattice_profile(terms, direction):
    """Sum TT tensors with the common oscillator factor removed."""
    projection = tuple(int(i == j) - direction[i] * direction[j] for i in AXES for j in AXES)
    profile = [Q(0)] * 9
    for velocity, weight in terms:
        longitudinal = dot(velocity, direction)
        transverse = tuple(velocity[i] - longitudinal * direction[i] for i in AXES)
        transverse_squared = dot(transverse, transverse)
        for i in AXES:
            for j in AXES:
                component = i * 3 + j
                tt = transverse[i] * transverse[j] - Q(1, 2) * transverse_squared * projection[component]
                profile[component] += weight * tt / (1 - longitudinal)
    return tuple(profile)


def grouped_weights(terms):
    groups = defaultdict(Q)
    for velocity, weight in terms:
        if any(velocity):
            groups[velocity] += weight
    return {velocity: weight for velocity, weight in groups.items() if weight}


def check_lattice():
    # At tau=1 and a_i=3, k_i=±2pi/3 gives theta=pi/3 for these four legs.
    shell = 3 * Q(1, 9) * Q(3, 4)
    assert shell == Q(1, 4)
    sine_squared = 4 * shell * (1 - shell)
    velocity_component_squared = Q(3, 4) / (9 * sine_squared)
    assert velocity_component_squared == Q(1, 9)
    weight_squared = sine_squared / 8
    assert weight_squared == Q(3, 32)

    signs = ((1, 1, 1), (-1, -1, -1), (1, 1, -1), (-1, -1, 1))
    velocities = tuple(scale(sign, Q(1, 3)) for sign in signs)
    terms = tuple(zip(velocities, (1, 1, -1, -1), strict=True))
    assert len(grouped_weights(terms)) == 4
    axis = (1, 0, 0)
    profile = lattice_profile(terms, axis)
    assert profile == (0, 0, 0, 0, 0, Q(1, 2), 0, Q(1, 2), 0)
    mismatch = weight_squared * dot(profile, profile)
    assert mismatch == Q(3, 64)
    print(f"Four-wave lattice witness at e_x. Squared directional mismatch = {mismatch}.")

    cancellation = (
        (velocities[0], 1), (velocities[1], 4), (velocities[0], 2),
        (velocities[1], -4), (velocities[0], -3), ((0, 0, 0), 7),
    )
    assert grouped_weights(cancellation) == {}
    tilted = (0, Q(3, 5), Q(4, 5))
    for direction in (axis, tilted):
        assert lattice_profile(cancellation, direction) == (0,) * 9
        assert any(lattice_profile(cancellation[:1], direction))
    print("Nonzero repeated velocity terms cancel with zero grouped weights.")


def invariant(first, second):
    return first[0] * second[0] - dot(first[1:], second[1:])


def boost_x(momentum):
    energy, px, py, pz = momentum
    beta, gamma = Q(3, 5), Q(5, 4)
    assert gamma ** 2 * (1 - beta ** 2) == 1
    return gamma * (energy + beta * px), gamma * (px + beta * energy), py, pz


def pair_invariants(momenta):
    return tuple(tuple(invariant(first, second) for second in momenta) for first in momenta)


def invariant_coefficient(matrix, signs, scale_squared):
    return sum(
        signs[i] * signs[j] * value * log(value / scale_squared)
        for i, row in enumerate(matrix) for j, value in enumerate(row) if value
    ) / (16 * pi ** 2)


def angular_kernel(cosine):
    difference = 1 - cosine
    logarithmic = difference * log(difference / 2) if difference else 0
    return Q(1, 2) + cosine / 6 + logarithmic


def energy_angle_coefficient(momenta, signs):
    values = []
    for first, sign_first in zip(momenta, signs, strict=True):
        for second, sign_second in zip(momenta, signs, strict=True):
            energy_product = first[0] * second[0]
            cosine = dot(first[1:], second[1:]) / energy_product
            values.append(sign_first * sign_second * energy_product * angular_kernel(cosine))
    return sum(values) / (16 * pi ** 2)


def angular_quadrature(momenta, signs):
    """Measure dΩ/(2π)^3, with midpoint azimuth and polar cosine bins."""
    legs = tuple(
        (scale(tuple(map(float, momentum[1:])), 1 / float(momentum[0])),
         float(sign * momentum[0]) / (2 * sqrt(2)))
        for momentum, sign in zip(momenta, signs, strict=True)
    )
    polar_bins, azimuth_bins = 192, 384
    phases = tuple(2 * pi * (j + 0.5) / azimuth_bins for j in range(azimuth_bins))
    azimuths = tuple((cos(phase), sin(phase)) for phase in phases)
    total = 0.0
    for i in range(polar_bins):
        z = -1 + 2 * (i + 0.5) / polar_bins
        radius = sqrt(1 - z * z)
        for cos_phi, sin_phi in azimuths:
            n = (radius * cos_phi, radius * sin_phi, z)
            projection = tuple(int(mu == nu) - n[mu] * n[nu] for mu in AXES for nu in AXES)
            tensor = [0.0] * 9
            for direction, signed_energy in legs:
                cosine = dot(direction, n)
                transverse = tuple(direction[mu] - cosine * n[mu] for mu in AXES)
                transverse_squared = dot(transverse, transverse)
                assert transverse_squared > 0
                unit = scale(transverse, 1 / sqrt(transverse_squared))
                factor = signed_energy * (1 + cosine)
                for mu in AXES:
                    for nu in AXES:
                        component = mu * 3 + nu
                        tensor[component] += factor * (unit[mu] * unit[nu] - projection[component] / 2)
            total += dot(tensor, tensor)
    return total / (2 * pi ** 2 * polar_bins * azimuth_bins)


def entropy(probability):
    return -sum(x * log(x) for x in (probability, 1 - probability) if x > 0)


def check_continuum():
    signs = (1, 1, -1, -1)
    assert entropy(0) == entropy(1) == 0
    assert entropy(Q(1, 2)) == log(2) > entropy(Q(1, 5))
    for cosine, sine in ((Q(0), Q(1)), (Q(3, 5), Q(4, 5))):
        momenta = ((Q(1), 0, 0, 1), (Q(1), 0, 0, -1),
                   (Q(1), sine, 0, cosine), (Q(1), -sine, 0, -cosine))
        boosted = tuple(boost_x(momentum) for momentum in momenta)
        assert all(momentum[0] > 0 for momentum in boosted)
        matrix = pair_invariants(momenta)
        assert pair_invariants(boosted) == matrix
        assert all(matrix[i][i] == 0 for i in range(4))
        assert all(dot(row, signs) == 0 for row in matrix)

        expected = entropy((1 - cosine) / 2) / (2 * pi ** 2)
        assert abs(invariant_coefficient(matrix, signs, Q(7, 3)) - expected) < 1e-15
        for frame in (momenta, boosted):
            assert all(dot(component, signs) == 0 for component in zip(*frame, strict=True))
            assert abs(energy_angle_coefficient(frame, signs) - expected) < 1e-15
        numerical = angular_quadrature(momenta, signs)
        assert abs(numerical - expected) < 1e-6
        print(f"Continuum a·b={cosine}. Angular={numerical:.9f}, entropy={expected:.9f}.")
    print("Both continuum pair-invariant matrices are unchanged under the exact rational boost.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_lattice()
    check_continuum()
