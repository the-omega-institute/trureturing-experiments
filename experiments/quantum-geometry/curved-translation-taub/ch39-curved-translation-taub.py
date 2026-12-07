"""Exact Fourier and spatial-shear fixtures for the translation Taub criterion."""

from fractions import Fraction as Q


ZERO = (0, 0, 0)
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
SECOND_Z = (0, 0, 2)


def dot(first, second):
    return sum(x * y for x, y in zip(first, second))


def scale(factor, vector):
    return tuple(factor * entry for entry in vector)


def add(first, second):
    return tuple(x + y for x, y in zip(first, second))


def derivative(field, direction):
    # A mode is stored as its cosine and sine coefficient vectors.
    return {
        mode: (scale(dot(mode, direction), sine), scale(-dot(mode, direction), cosine))
        for mode, (cosine, sine) in field.items()
    }


def pairing(first, second):
    result = Q(0)
    for mode in first.keys() & second.keys():
        cos_first, sin_first = first[mode]
        cos_second, sin_second = second[mode]
        weight = 1 if mode == ZERO else Q(1, 2)
        result += weight * (dot(cos_first, cos_second) + dot(sin_first, sin_second))
    return result


def charge(position, momentum, direction):
    return pairing(momentum, derivative(position, direction))


def assert_transverse(field):
    for mode, (cosine, sine) in field.items():
        assert dot(mode, cosine) == dot(mode, sine) == 0


def check_physical_seeds():
    position = {Z: (ZERO, X), SECOND_Z: (X, ZERO)}
    momentum = {Z: (scale(2, X), ZERO), SECOND_Z: (ZERO, X)}
    assert charge({Z: position[Z]}, momentum, Z) == 1
    assert charge({SECOND_Z: position[SECOND_Z]}, momentum, Z) == -1

    fields = ({ZERO: (X, ZERO)}, position, {**position, X: (ZERO, Y)},
              {**position, X: (ZERO, Y), Y: (ZERO, Z)})
    active_axes = ((), (Z,), (X, Z), (X, Y, Z))
    for positions, axes in zip(fields, active_axes):
        assert_transverse(positions)
        active_momenta = momentum if axes else {}
        assert_transverse(active_momenta)
        assert all(charge(positions, active_momenta, axis) == 0 for axis in (X, Y, Z))

        derivatives = [derivative(positions, axis) for axis in axes]
        expected = {X: Q(1, 2), Y: Q(1, 2), Z: Q(5, 2)}
        for i, first in enumerate(derivatives):
            for j, second in enumerate(derivatives):
                jacobian = pairing(first, second)
                assert jacobian == (expected[axes[i]] if i == j else 0)
                trial = {mode: tuple(add(a, scale(Q(1, 3), b))
                                     for a, b in zip(active_momenta.get(mode, (ZERO, ZERO)),
                                                     second.get(mode, (ZERO, ZERO))))
                         for mode in active_momenta.keys() | second.keys()}
                assert charge(positions, trial, axes[i]) == jacobian / 3
        for axis in set((X, Y, Z)) - set(axes):
            assert pairing(derivative(positions, axis), derivative(positions, axis)) == 0

    assert charge({Z: (X, ZERO)}, {Z: (ZERO, X)}, Z) == Q(-1, 2)


def check_pure_gauge_shear():
    # At K=s=M_P=1, the constant background momentum p^zz is -5/4.
    p_z = (2 - Q(9, 2)) / 2
    assert p_z == Q(-5, 4)
    # Pullback by x -> x + a sin(z). Its spatial Jacobian determinant is one.
    for amplitude in (Q(-1, 2), Q(1, 3), Q(2, 7)):
        for cosine, sine in ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(-12, 13))):
            assert cosine**2 + sine**2 == 1
            shear = amplitude * cosine
            shear_derivative = -amplitude * sine
            p_xz = -shear * p_z
            metric_xz_derivative = shear_derivative
            metric_zz_derivative = 2 * shear * shear_derivative
            raw_density = 2 * p_xz * metric_xz_derivative + p_z * metric_zz_derivative
            assert raw_density == 0
    # The first derivative is inhomogeneous and has zero quadratic mean charge.
    gauge_metric_xz = {Z: (X, ZERO)}
    gauge_momentum_xz = {Z: (scale(-p_z, X), ZERO)}
    assert 2 * charge(gauge_metric_xz, gauge_momentum_xz, Z) == 0


if __name__ == "__main__":
    check_physical_seeds()
    check_pure_gauge_shear()
    print("All Fourier ranks, nonsymmetric cancellation, traveling obstruction and gauge shear verified.")
