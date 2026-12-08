"""Finite lattice controls for the radiation acoustic reference energy."""

from cmath import exp
from collections import Counter
from itertools import product
from math import cos, isclose, log, pi, sin, sqrt
from struct import iter_unpack, pack_into


SQRT_THREE = sqrt(3)
COEFFICIENT = 12 * SQRT_THREE * pi
RADII = (32, 64, 128, 256, 512)
INITIAL_TIME = 1.0
GENERIC_FINAL = 2.0
RESONANT_FINAL = INITIAL_TIME + pi * SQRT_THREE


def chart_coefficients(x):
    denominator = 6 + x*x
    one_minus_y = 6 / denominator
    scale = -SQRT_THREE / (2 * sqrt(denominator))
    alpha = scale * complex(4 - one_minus_y, -x * (2 - one_minus_y) / SQRT_THREE)
    beta = scale * one_minus_y * complex(-1, x / SQRT_THREE)
    return alpha, beta


def transfer_beta(radius, initial_time, final_time):
    initial_alpha, initial_beta = chart_coefficients(radius * initial_time)
    final_alpha, final_beta = chart_coefficients(radius * final_time)
    phase = radius * (final_time - initial_time) / SQRT_THREE
    rotation = complex(cos(phase), -sin(phase))
    return (final_alpha.conjugate() * rotation * initial_beta
            - final_beta * (rotation * initial_alpha).conjugate())


def check_mode_calculation():
    for final in (GENERIC_FINAL, RESONANT_FINAL):
        for radius in (32, 128, 512, 1024):
            phase = radius * (final - INITIAL_TIME) / SQRT_THREE
            exact = transfer_beta(radius, INITIAL_TIME, final)
            expected = 3 * (exp(1j * phase) / final**2
                            - exp(-1j * phase) / INITIAL_TIME**2)
            assert abs(radius**2 * exact - expected) < 10 / radius
        for eta in (INITIAL_TIME, final):
            x = 32 * eta
            alpha, beta = chart_coefficients(x)
            assert isclose(abs(alpha)**2 - abs(beta)**2, 1, abs_tol=1e-14)
            assert isclose(abs(beta)**2, 9 * (x*x + 3) / (x*x + 6)**3, rel_tol=1e-14)


def shell_counts(radius):
    # Pack the coefficients of the signed one-axis polynomial in base 2^32.
    # The number of triples bounds every resulting coefficient and prevents carry.
    assert (2 * radius + 1)**3 < 2**32
    packed = bytearray(4 * (radius**2 + 1))
    pack_into("<I", packed, 0, 1)
    for coordinate in range(1, radius + 1):
        pack_into("<I", packed, 4 * coordinate**2, 2)
    axis = int.from_bytes(packed, "little")
    cube = (axis**3).to_bytes(4 * (3 * radius**2 + 1), "little")
    retained = memoryview(cube)[:4 * (radius**2 + 1)]
    return tuple(count for (count,) in iter_unpack("<I", retained))


def check_shell_counts():
    radius = 5
    direct = Counter(
        x*x + y*y + z*z for x, y, z in product(range(-radius, radius + 1), repeat=3)
    )
    assert shell_counts(radius) == tuple(direct[n] for n in range(radius**2 + 1))


def cutoff_sums(shells):
    start = 1
    radial, chart_energy, generic_energy, resonant_energy = 0.0, 0.0, 0.0, 0.0
    generic_interference, resonant_interference = 0.0, 0.0
    for cutoff in RADII:
        for square in range(start, cutoff**2 + 1):
            count = shells[square]
            if count:
                radius = sqrt(square)
                shell_weight = count / (square * radius)
                radial += shell_weight
                generic_interference += shell_weight * cos(2 * radius / SQRT_THREE)
                resonant_interference += shell_weight * cos(2 * pi * radius)
                carrier = radius / SQRT_THREE
                chart_energy += count * carrier * 9 * (square + 3) / (square + 6)**3
                generic_energy += count * carrier * abs(transfer_beta(radius, 1, GENERIC_FINAL))**2
                resonant_energy += count * carrier * abs(transfer_beta(radius, 1, RESONANT_FINAL))**2
        yield radial, chart_energy, generic_energy, resonant_energy, generic_interference, resonant_interference
        start = cutoff**2 + 1


def check_energy_sums():
    names = ("radial", "chart", "generic", "resonant")
    expected = (
        4 * pi, COEFFICIENT,
        COEFFICIENT * (INITIAL_TIME**-4 + GENERIC_FINAL**-4),
        COEFFICIENT * (INITIAL_TIME**-4 + RESONANT_FINAL**-4),
    )
    print(f"predicted logarithmic slopes chart={expected[1]:.9g}, "
          f"generic={expected[2]:.9g}, resonant={expected[3]:.9g}")

    previous = None
    for radius, totals in zip(RADII, cutoff_sums(shell_counts(RADII[-1]))):
        assert abs(totals[4]) < 5 and abs(totals[5]) < 5
        print(f"R={radius:3d}, interference generic={totals[4]:.10g}, resonant={totals[5]:.10g}")
        if previous is not None:
            ratios = tuple(
                (value - prior) / (log(2) * slope)
                for value, prior, slope in zip(totals, previous, expected)
            )
            print("  doubling slope ratios " + ", ".join(
                f"{name}={ratio:.7g}" for name, ratio in zip(names, ratios)
            ))
            if radius == RADII[-1]:
                assert all(abs(ratio - 1) < 0.001 for ratio in ratios)
                assert all(abs(value - prior) < 0.001 for value, prior in zip(totals[4:], previous[4:]))
        previous = totals


if __name__ == "__main__":
    check_mode_calculation()
    check_shell_counts()
    check_energy_sums()
