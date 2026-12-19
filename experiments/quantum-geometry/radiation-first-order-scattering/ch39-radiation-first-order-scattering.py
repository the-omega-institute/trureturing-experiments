"""Replay the complex oscillator tail in the first-order radiation calculation."""

import cmath
from math import exp, factorial


def scaled_tail(p, k, time, plus, minus, panels):
    """Integrate t^p(w,w') directly through the Laplace resolvent.

    Write s^(-p-1) as the Laplace integral with weight lambda^p/p!.
    With y=lambda*t, use the Laplace transforms of sin(k*u)/k
    and -cos(k*u). Cancel the common y/t factor in both denominators.
    """
    phase = cmath.exp(1j * k * time)
    forward = phase * plus
    backward = phase.conjugate() * minus
    limit = 64
    step = limit / panels
    field = 0j
    derivative = 0j
    for index in range(panels + 1):
        y = step * index
        laplace_rate = y / time
        front = forward / complex(laplace_rate, -2 * k)
        back = backward / complex(laplace_rate, 2 * k)
        weight = 1 if index in (0, panels) else (4 if index % 2 else 2)
        weight *= y**(p - 1) * exp(-y)
        field += weight * (front + back)
        derivative -= weight * (complex(laplace_rate, -k) * front
                                + complex(laplace_rate, k) * back)
    simpson_factor = step / (6 * factorial(p))
    return simpson_factor * field, simpson_factor * derivative


def check_tail(p, k, plus, minus):
    ratios = []
    for time in (24, 48, 96):
        got = scaled_tail(p, k, time, plus, minus, 16384)
        prior = scaled_tail(p, k, time, plus, minus, 8192)
        assert max(abs(new - old) for new, old in zip(got, prior)) < 1e-10

        rotation = cmath.exp(1j * k * time)
        forward = rotation * plus
        backward = rotation.conjugate() * minus
        expected_field = (-forward + backward) / (4j * k * p)
        expected_derivative = -(forward + backward) / (4 * p)
        profile_size = abs(plus) + abs(minus)
        assert abs(got[0] - expected_field) <= profile_size / (4 * k**2 * time)
        assert abs(got[1] - expected_derivative) <= profile_size / (4 * k * time)
        ratios.append(time * max(abs(got[0] - expected_field),
                                 abs(got[1] - expected_derivative)))
    assert 0 < min(ratios) <= max(ratios) < 1
    print(f"m={p - 3}, k={k:.2f}, sheets=({bool(plus)},{bool(minus)}), "
          f"scaled error constants {min(ratios):.6f}–{max(ratios):.6f}")


if __name__ == "__main__":
    for order in range(4):
        check_tail(order + 3, 0.75, 1 + 0.25j, 0)
        check_tail(order + 3, 0.75, 0, 0.5 - 0.75j)
        check_tail(order + 3, 1.4, 1 + 0.25j, 0.5 - 0.75j)
