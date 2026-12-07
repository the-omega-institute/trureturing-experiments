from fractions import Fraction as Q
from math import hypot, pi, sqrt


SPEED = 1 / sqrt(2)
LIGHT_SPEED = 0.5
HEAVY_SPEED = sqrt(3) / 2
C14 = 0.5


def scaled_energy(radius, mass_scale, heavy):
    coordinate = radius**2 - 13 * mass_scale / 16
    gap = hypot(coordinate, 6 * mass_scale)
    sign = 1 if heavy else -1
    energy = sqrt(2.5 * mass_scale + coordinate / 2 + sign * gap / 4)
    gradient = 0.5 + sign * coordinate / (4 * gap)
    # The reciprocal of the eigendirection ratio has a factor K^(-2).
    inverse_ratio_per_mass = 6 / (gap + coordinate)
    return energy, gradient, inverse_ratio_per_mass


def light_radius(energy, mass_scale):
    trace_offset = energy**2 - 2.5 * mass_scale
    assert trace_offset > 0
    coordinate = (8 * trace_offset + 4 * hypot(trace_offset, sqrt(27 / 4) * mass_scale)) / 3
    return sqrt(coordinate + 13 * mass_scale / 16)


def bisect_increasing(function, left, right):
    assert function(left) < 0 < function(right)
    for _ in range(52):
        middle = (left + right) / 2
        if function(middle) < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def transverse_sq(first, second):
    return ((first + second)**2 - 1) * (1 - (first - second)**2) / 4


def scaled_channel(mass_scale, mixed, cells=800):
    def remaining_radius(first):
        first_energy = scaled_energy(first, mass_scale, mixed)[0]
        return light_radius(SPEED - first_energy, mass_scale)

    if mixed:
        left = bisect_increasing(lambda a: a - remaining_radius(a) + 1, 0.08, 0.65)
        right = bisect_increasing(lambda a: 1 - a - remaining_radius(a), 0.08, 0.65)
    else:
        left = bisect_increasing(lambda a: a - remaining_radius(a) + 1, 0.10, 1.30)
        right = bisect_increasing(lambda a: a - remaining_radius(a) - 1, 0.10, 1.30)

    def integrand(first):
        second = remaining_radius(first)
        ea, _, va = scaled_energy(first, mass_scale, mixed)
        eb, cb, vb = scaled_energy(second, mass_scale, False)
        raw_a = mass_scale * va
        raw_b = mass_scale * vb
        norm = hypot(1, raw_a) * hypot(1, raw_b)
        if mixed:
            # K² times the off-diagonal gradient-source element.
            source = (0.25 * vb - 0.75 * va) / norm
        else:
            source = (0.75 + 0.25 * raw_a * raw_b) / norm
        return (
            transverse_sq(first, second) * (ea - eb)**2 * source**2
            * first / (ea * cb)
        )

    step = (right - left) / cells
    contributions = (
        (4 if index % 2 else 2) * integrand(left + step * index)
        for index in range(1, cells)
    )
    symmetry = 1 if mixed else 0.5
    return symmetry * sum(contributions) * step / (48 * pi * C14)


def main():
    # Integral of u²(1-u²)/8 from -1 to 1. The 1/2 change of variable
    # and the 1/4 transverse-radius factor are both included.
    angular_radial = 2 * (Q(1, 3) - Q(1, 5)) / 8
    assert angular_radial == Q(1, 30)
    ll_coefficient_times_pi = Q(3, 4)**2 * angular_radial / (32 * Q(1, 2)**2)
    assert ll_coefficient_times_pi == Q(3, 1280)
    assert LIGHT_SPEED < SPEED < HEAVY_SPEED

    limit_ll = scaled_channel(0, False)
    limit_hl = scaled_channel(0, True)
    assert abs(limit_ll * pi - float(ll_coefficient_times_pi)) < 1e-12 and limit_hl > 0
    previous_error = float("inf")
    for momentum in (64, 128, 256, 512, 1024):
        mass_scale = 1 / momentum**2
        light = scaled_channel(mass_scale, False)
        mixed = scaled_channel(mass_scale, True)
        error = abs(light - limit_ll) / limit_ll + abs(mixed - limit_hl) / limit_hl
        assert error < previous_error
        previous_error = error
        print(f"K={momentum:3d} LL/K^4={light:.10f} HL={mixed:.10f}")
    assert previous_error < 5e-4
    print("Limits LL/K^4, HL:", limit_ll, limit_hl)


if __name__ == "__main__":
    main()
