"""Radiated Bondi mass and seven Ramsey harmonics of a supported Vaidya clock."""

import cmath
import math
from itertools import combinations

from lapse_spread import TAIL, minimal_spread_law


def phase_radius(delta, duration, slew, omega):
    return omega * delta * (duration - delta / slew) / 2


def feasible_steps(alpha, duration, slew, omega):
    """Both roots, with the smaller one evaluated without cancellation."""
    capacity = omega * slew * duration**2 / 8
    if alpha > capacity:
        return None
    lower = 4 * alpha / (omega * duration * (1 + math.sqrt(1 - alpha / capacity)))
    return lower, slew * duration - lower


def radiate(k0, delta, start, radius, duration, slew, omega):
    """Integrate the prescribed luminosity, then the clock in the resulting metric."""
    mass = radius * (1 - k0**2) / 2
    emitted = 0.0
    proper = 0.0
    stop = start + delta / slew
    assert -1e-12 <= start <= stop <= duration + 1e-12
    for left, right, active in ((0, start, False), (start, stop, True),
                                (stop, duration, False)):
        if right <= left:
            continue
        # Midpoint flux and trapezoidal proper time are exact on each affine segment.
        dt = (right - left) / 32
        for i in range(32):
            u = left + (i + 0.5) * dt
            luminosity = radius * slew * (k0 + slew * (u - start)) if active else 0.0
            old_lapse = math.sqrt(1 - 2 * mass / radius)
            mass -= dt * luminosity
            emitted += dt * luminosity
            new_lapse = math.sqrt(1 - 2 * mass / radius)
            assert luminosity >= 0 and mass >= -1e-13
            assert abs((new_lapse - old_lapse) - (slew if active else 0) * dt) < 1e-13
            proper += dt * (old_lapse + new_lapse) / 2
    phase = omega * (proper - duration * (k0 + delta / 2))
    assert abs(mass - radius * (1 - (k0 + delta)**2) / 2) < 1e-12
    assert abs(emitted - radius * delta * (k0 + delta / 2)) < 1e-12
    return phase, emitted, mass


def check_grid(duration, slew, omega):
    """Compare every placement of four active slots among twelve."""
    dt = duration / 12
    delta = 4 * slew * dt
    phases = []
    for on in combinations(range(12), 4):
        k = 0.0
        area = 0.0
        for i in range(12):
            step = slew * dt if i in on else 0.0
            area += (k + step / 2) * dt
            k += step
        phases.append(omega * (area - duration * delta / 2))
    expected = phase_radius(delta, duration, slew, omega)
    assert abs(min(phases) + expected) < 1e-12 and abs(max(phases) - expected) < 1e-12
    print(f"{len(phases)} slot patterns: phase extrema {min(phases):.9f}, {max(phases):.9f}")


def main():
    radius, duration, slew, omega = 10, 8, 1/32, 16
    initial, target = 17/28, 3/8
    law = minimal_spread_law(target)
    alpha = max(abs(angle) for angle, _ in law)
    lo, hi = feasible_steps(alpha, duration, slew, omega)
    capacity = omega * slew * duration**2 / 8
    assert feasible_steps(2 * capacity, duration, slew, omega) is None
    assert feasible_steps(capacity, duration, slew, omega) == (slew * duration / 2,) * 2
    assert feasible_steps(0, duration, slew, omega) == (0, slew * duration)
    for step in (lo, hi):
        assert abs(phase_radius(step, duration, slew, omega) - alpha) < 1e-13
    check_grid(duration, slew, omega)
    count = math.floor((1 - initial) / lo)
    print(f"alpha={alpha:.9f} rad, capacity={capacity:g} rad, delta in [{lo:.9f}, {hi:.9f}]")
    print(f"initial k={initial:.9f}, maximum bins={count}")
    error = 0.0
    for i in range(count):
        k0 = initial + i * lo
        readings = []
        for angle, weight in law:
            start = (duration - lo / slew) / 2 - angle / (omega * lo)
            start = min(max(start, 0.0), duration - lo / slew)  # exact endpoints up to rounding
            phase, loss, mass = radiate(k0, lo, start, radius, duration, slew, omega)
            assert abs(phase - angle) < 1e-11
            readings.append((phase, weight))
        for gap in range(8):
            response = sum(w * cmath.exp(1j * gap * phi) for phi, w in readings)
            error = max(error, abs(response - (1 if gap == 0 else target)))
        print(f"bin {i+1}: endpoint k={k0+lo:.9f}  mass lost={loss:.9f}  Bondi mass={mass:.9f}")
    assert error < 1e-11 and initial + count * lo <= 1 < initial + (count + 1) * lo
    print(f"maximum complex harmonic error={error:.3g}")

    tail = 3 * (1 - target) / 8 - 0.01 * sum(map(abs, TAIL[1:]))
    weak_step, _ = feasible_steps(math.pi / 2, duration, slew, omega)
    print(f"simultaneous real errors 0.01: tail >= {tail:.8f}, delta > {weak_step:.9f},"
          f" at most {math.ceil((1-initial)/weak_step)-1} bins")


if __name__ == "__main__":
    main()
