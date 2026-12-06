"""Reconstruct stationary clock spectra from seven calibrated complex harmonics."""
from cmath import exp
from math import cos, pi, sin, sqrt


def boundary_spectrum(phi):
    """Find the eight simple unit roots of the boundary polynomial and their weights."""
    def equation(angle):
        middle = sum(cos((j - 4) * angle) for j in range(1, 8))
        return sin(4 * angle - phi / 2) + sin(phi / 2) * middle / 8

    grid = 2048
    step = 2 * pi / grid
    start = -0.173 * step
    angles = []
    for j in range(grid):
        lo = start + j * step
        hi = lo + step
        flo = equation(lo)
        if (flo >= 0) == (equation(hi) >= 0):
            continue
        for _ in range(52):
            mid = (lo + hi) / 2
            if (equation(mid) >= 0) == (flo >= 0):
                lo = mid
            else:
                hi = mid
        angles.append((lo + hi) / 2)
    assert len(angles) == 8
    spectrum = []
    for angle in angles:
        phase = exp(1j * angle)
        total = sum(phase**j for j in range(8))
        weight = 1 / (16 - 2 * abs(total)**2 / 9)
        spectrum.append((phase, weight))
    return spectrum


def check_spectrum(spectrum, expected):
    assert all(abs(abs(phase) - 1) < 1e-12 and weight > 0 for phase, weight in spectrum)
    assert min(abs(a - b) for i, (a, _) in enumerate(spectrum)
               for b, _ in spectrum[:i]) > 1e-6
    observed = [sum(weight * phase**k for phase, weight in spectrum) for k in range(9)]
    residual = max(abs(a - b) for a, b in zip(observed, [1] + [0.5] * 7 + [expected]))
    assert residual < 4e-13
    return observed[-1], residual


def main():
    for phi in (0, pi, pi / 2, -pi / 2, pi / 5):
        spectrum = boundary_spectrum(phi)
        target = (7 + 9 * exp(1j * phi)) / 16
        measured, error = check_spectrum(spectrum, target)
        print(f"8 phases  phi/pi={phi/pi:+.2f}  m8={measured.real:+.9f}{measured.imag:+.9f}i"
              f"  max moment error={error:.1e}")
    zero = [(1, 1 / 2)] + [(exp(1j * (2*j + 1) * pi / 8), 1 / 16) for j in range(8)]
    measured, error = check_spectrum(zero, 0)
    print(f"9 phases  |m8|={abs(measured):.2e}  max moment error={error:.1e}")
    floor = (5 - sqrt(23)) / 2
    assert floor > 8 * 0.01
    print(f"nine-phase certificate at the null: minimum eigenvalue={floor:.9f},"
          f" lower bound at uniform 0.01 complex error={floor - 0.08:.9f}")


if __name__ == "__main__":
    main()
