"""Replay the critical cubic coefficient and the inner three-mode amplification."""

from fractions import Fraction
from math import sqrt


def check_gap_coefficient():
    for r in (Fraction(1, 3), Fraction(1), Fraction(7, 4)):
        eta = Fraction(2, 5)
        x = Fraction(-3, 8)
        value = (r + x + eta) * (3 * r**2 - (r + x)**2) - 2 * r**3
        expanded = 2 * r**2 * eta - 3 * r * x**2 - x**3 - 2 * r * eta * x - eta * x**2
        assert value == expanded
        assert 2 * r**2 / (3 * r) == 2 * r / 3


def shift_generator(eta, state):
    scalar, velocity, density = state
    # Critical r=1, F=D=1, beta=-2. A(eta)-iI removes a common phase.
    return (
        -1j * (eta + 1) * scalar - 2 * density,
        1j * scalar - 1j * velocity + 3 * density,
        -velocity - 1j * density,
    )


def norm(values):
    return sqrt(sum(abs(value)**2 for value in values))


def transfer(order, scale, steps):
    # The simple-root projector at eta=0 is -(A(0)-iI)^2/9.
    # Project e_1 onto the repeated cluster to obtain a generalized eigenvector.
    initial = (1 + 0j, 0j, 0j)
    twice = shift_generator(0, shift_generator(0, initial))
    initial = tuple(value + image / 9 for value, image in zip(initial, twice))
    assert norm(shift_generator(0, initial)) > 0
    assert norm(shift_generator(0, shift_generator(0, initial))) < 1e-14

    def rate(time, values):
        eta = time**order / scale**2
        return tuple(scale * value for value in shift_generator(eta, values))

    def add(values, slopes, step):
        return tuple(value + step * slope for value, slope in zip(values, slopes))

    state = initial
    step = 0.4 / steps
    for index in range(steps):
        time = index * step
        a = rate(time, state)
        b = rate(time + step / 2, add(state, a, step / 2))
        c = rate(time + step / 2, add(state, b, step / 2))
        d = rate(time + step, add(state, c, step))
        average = tuple((aa + 2 * bb + 2 * cc + dd) / 6 for aa, bb, cc, dd in zip(a, b, c, d))
        state = add(state, average, step)

    return norm(state) / norm(initial)


if __name__ == "__main__":
    check_gap_coefficient()
    print("Exact determinant coefficient fixes the linear squared gap.")
    for order in (4, 6, 8):
        gain_ratios = []
        for scale in (2, 4, 8, 16):
            coarse = transfer(order, scale, 800)
            fine = transfer(order, scale, 1600)
            assert abs(fine - coarse) < 2e-6 * fine
            gain_ratios.append(fine / scale)
        assert 0.1 < gain_ratios[-1] < 2
        assert abs(gain_ratios[-1] - gain_ratios[-2]) < 0.1
        print(f"order={order} norm gain divided by the predicted power:",
              ", ".join(f"{ratio:.6f}" for ratio in gain_ratios))
