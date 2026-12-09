"""Dispersion fixtures for the shrinking-sound-speed dust resonance."""

import cmath
from fractions import Fraction as F


def result_for_shift(resolution, pressure, seed):
    # Frequencies are in geometric progression with k^(1/3) = resolution.
    # Normalize the cubic coefficient to one. The O(k^(-2/3)) term
    # retains the separated opposite scalar branch.
    weight = F(1, resolution**2)
    root = seed

    def value(z):
        return float(weight) * (z**4 + pressure * z**2) - 1j * (z**3 + pressure * z) - 1

    for _ in range(15):
        derivative = float(weight) * (4 * root**3 + 2 * pressure * root)
        derivative -= 1j * (3 * root**2 + pressure)
        root -= value(root) / derivative
    assert abs(value(root)) < 1e-12
    return root


def main():
    # pressure is sigma^2/kappa_0^(2/3).
    assert 4 * F(1)**3 - 27 < 0
    assert 4 * F(2)**3 - 27 > 0
    # At pressure 2, y^3-2y+1=(y-1)(y^2+y-1).
    assert 1 - 2 + 1 == 0
    real_offsets = (1, (-1 + 5**0.5) / 2, (-1 - 5**0.5) / 2)
    assert all(abs(y**3 - 2*y + 1) < 1e-14 for y in real_offsets)
    cold_seed = cmath.exp(1j * cmath.pi / 6)

    previous_error = float("inf")
    for resolution in (8, 16, 32, 64, 128):
        cold = result_for_shift(resolution, 0, cold_seed)
        assert cold.real > 0
        error = abs(cold - cold_seed)
        assert error < previous_error
        previous_error = error
        warm = [result_for_shift(resolution, 2, 1j * y) for y in real_offsets]
        assert all(abs(offset.real) < 1e-12 for offset in warm)
        assert max(abs(offset - 1j*y) for offset, y in zip(warm, real_offsets)) < 0.1
        print(f"k={resolution**3:7d}  growing cold Re(zeta)={cold.real:.10f}"
              f"  warm max Re(zeta)={max(z.real for z in warm):.3g}")
    assert previous_error < 1e-4


if __name__ == "__main__":
    main()
