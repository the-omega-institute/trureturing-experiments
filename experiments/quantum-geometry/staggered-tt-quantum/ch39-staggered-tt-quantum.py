"""Exact checks for conserved spatial TT stresses and their quantum mode readout."""

from fractions import Fraction as Q
from itertools import product


AXES = range(3)
COMPONENTS = tuple(product(AXES, repeat=2))
ORIGIN = (0, 0, 0)
PERIOD = 4
SPACING = 2
ROOT_POWERS = ((1, 0), (0, 1), (-1, -1))
SINE_RATIOS = (0, 1, -1)


def linear_combination(*terms):
    result = {}
    for coefficient, field in terms:
        for point, value in field.items():
            result[point] = result.get(point, Q(0)) + coefficient * value
    return {point: value for point, value in result.items() if value}


def difference(field, axis, period=None):
    result = {}
    for point, value in field.items():
        for sign in (-1, 1):
            moved = list(point)
            moved[axis] -= sign
            if period is not None:
                moved[axis] %= 2 * period
            moved = tuple(moved)
            result[moved] = result.get(moved, Q(0)) + sign * value / SPACING
    return {point: value for point, value in result.items() if value}


def laplacian(field, period=None):
    return linear_combination(*[
        (-1, difference(difference(field, axis, period), axis, period))
        for axis in AXES
    ])


def assert_tt(tensor, period=None):
    for i, j in COMPONENTS:
        assert tensor[i, j] == tensor[j, i]
        assert all(
            all(coordinate % 2 == ((axis == i) ^ (axis == j))
                for axis, coordinate in enumerate(point))
            for point in tensor[i, j]
        )
    assert not linear_combination(*[(1, tensor[i, i]) for i in AXES])
    for j in AXES:
        assert not linear_combination(*[
            (1, difference(tensor[i, j], i, period)) for i in AXES
        ])


def check_periodic_stress():
    # Use an unnormalized rational polarization with squared tensor norm two.
    first, second = (1, -1, 0), (1, 1, -2)
    polarization = {
        (i, j): Q(first[i] * first[j], 2) - Q(second[i] * second[j], 6)
        for i, j in COMPONENTS
    }
    tensor = {}
    for i, j in COMPONENTS:
        positions = [
            range((axis == i) ^ (axis == j), 2 * PERIOD, 2) for axis in AXES
        ]
        weight = polarization[i, j]
        field = {
            point: weight * (-1)**(sum(point) // 2)
            for point in product(*positions) if weight
        }
        tensor[i, j] = field
        assert laplacian(field, PERIOD) == linear_combination((3, field))
    assert_tt(tensor, PERIOD)
    assert sum(value**2 for field in tensor.values() for value in field.values()) == 2 * PERIOD**3
    # The oscillator is normalized by the square root of this norm. Since T0ν=0,
    # multiplying the spatial tensor by each time sample preserves conservation.
    assert Q(3, SPACING**2) == Q(3, 4)
    print("Periodic spatial TT source is conserved, with eigenvalue 3 and CFL sum 3/4.")


def spectral_sum(pulse):
    # Exact real coefficients of 1 and ζ, where ζ²+ζ+1=0 and ζ=e^(2πi/3).
    return tuple(
        sum(value * ROOT_POWERS[index % 3][coordinate]
            for index, value in enumerate(pulse))
        for coordinate in range(2)
    )


def retarded_response(pulse):
    readings = [0, 0]  # q at n=-1,0
    for source in (*pulse, 0, 0):
        readings.append(source - readings[-1] - readings[-2])
    return tuple(readings[1:])


def weyl_phase(pulse):
    return Q(1, 2) * sum(
        late * early * SINE_RATIOS[(m - n) % 3]
        for m, late in enumerate(pulse) for n, early in enumerate(pulse[:m])
    )


def check_pulses():
    silent, radiating = (1, 2, 2, 1), (2, 1, 1, 2)
    for pulse in (silent, radiating):
        assert sorted(pulse) == [1, 1, 2, 2]
        assert sum(pulse) == 6
        assert sum(index * value for index, value in enumerate(pulse)) == 9
        assert sum(value**2 for value in pulse) == 10
        response = retarded_response(pulse)
        kick_response = tuple(
            sum(value * SINE_RATIOS[(m - n) % 3]
                for n, value in enumerate(pulse[:m]))
            for m in range(len(response))
        )
        assert kick_response == response
    assert retarded_response(silent)[4:] == (0, 0, 0)
    assert retarded_response(radiating)[4:] == (3, -3, 0)
    assert spectral_sum(silent) == (0, 0)
    assert spectral_sum(radiating) == (3, 0)
    real, root = spectral_sum(radiating)
    spectral_norm = real**2 - real * root + root**2
    assert spectral_norm == 9
    assert weyl_phase(silent) == 2
    assert weyl_phase(radiating) == Q(1, 2)
    # sin θ = sqrt(3)/2, so -log visibility is spectral_norm/(2 sqrt(3)).
    assert Q(spectral_norm**2, 12) == Q(27, 4)
    print("The four-kick branches have spectral sums 0 and 3, and phases 2 and 1/2.")
    print("The overlap <radiating|silent> is exp(i*3/2) times exp(-3*sqrt(3)/2).")

    first, second = (2, 1, 3, 1, 2), (1, 2, 3, 2, 1)
    for pulse in (first, second):
        assert sorted(pulse) == [1, 1, 2, 2, 3]
        assert sum(pulse) == 9
        assert sum(index * value for index, value in enumerate(pulse)) == 18
        assert sum(value**2 for value in pulse) == 19
        assert spectral_sum(pulse) == (0, 0)
        assert retarded_response(pulse)[len(pulse):] == (0, 0, 0)
    assert weyl_phase(first) == Q(1, 2)
    assert weyl_phase(second) == Q(7, 2)
    print("Both five-kick branches are silent, with relative phase -3 in <second|first>.")


def projector(field, i, j):
    mixed = difference(difference(field, i), j)
    if i == j:
        return linear_combination((1, laplacian(field)), (1, mixed))
    return mixed


def check_compact_silent_source():
    seed = {ORIGIN: Q(1)}
    transverse = {
        (i, j): linear_combination(
            (1, projector(projector(seed, j, 1), i, 1)),
            (-Q(1, 2), projector(projector(seed, 1, 1), i, j)),
        )
        for i, j in COMPONENTS
    }
    assert transverse[1, 1]
    assert_tt(transverse)
    assert all(not sum(field.values()) for field in transverse.values())

    # H is this compact tensor on n=0 alone. Apply the wave stencil to obtain
    # the three source slices, then replay the true retarded recurrence.
    middle = {
        component: linear_combination((1, laplacian(field)), (-2, field))
        for component, field in transverse.items()
    }
    sources = {-1: transverse, 0: middle, 1: transverse}
    for source in sources.values():
        assert_tt(source)
    for component, expected in transverse.items():
        previous = current = {}
        for n in range(-1, 3):
            following = linear_combination(
                (2, current), (-1, previous), (-1, laplacian(current)),
                (1, sources.get(n, {}).get(component, {})),
            )
            assert following == (expected if n + 1 == 0 else {})
            previous, current = current, following
    print("A nonzero compact TT wave-operator source has an exactly compact retarded response.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_periodic_stress()
    check_pulses()
    check_compact_silent_source()
