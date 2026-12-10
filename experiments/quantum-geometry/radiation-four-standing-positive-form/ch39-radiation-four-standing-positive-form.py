"""Replay positive coherent-state matrix elements in four oscillator modes."""

from math import comb, exp, factorial, isclose


def radial_moment(occupation, weight, radius, steps):
    shape = occupation + 4
    width = radius / steps

    def density(t):
        return weight(t) * exp(-t) * t ** (shape - 1) / factorial(shape - 1)

    total = density(0) + density(radius)
    for index in range(1, steps):
        total += (4 if index % 2 else 2) * density(width * index)
    return total * width / 3


def verify():
    # The radial variable is |z|²/2. The angular integration gives a
    # Gamma(occupation+4) probability law for each normalized Hermite vector.
    radius = 30
    for occupation in range(8):
        normalization = radial_moment(occupation, lambda _: 1, radius, 4096)
        assert isclose(normalization, 1, abs_tol=1e-4)
        bounded = radial_moment(occupation, lambda t: exp(t / 4), 20, 4096)
        widened = radial_moment(occupation, lambda t: exp(t / 4), 50, 4096)
        exact = (4 / 3) ** (occupation + 4)
        assert 0 < bounded < widened
        assert isclose(widened, exact, abs_tol=1e-5)

    # The weight (1-t)² on 0≤t≤1 is a compact nonnegative perturbation.
    weight = lambda t: (1 - t) ** 2
    vacuum_shift = radial_moment(0, weight, 1, 4096)
    exact_trace = 1 / 360  # integral of (1-t)² t³/3!
    trace = sum(comb(occupation + 3, 3) *
                radial_moment(occupation, weight, 1, 4096)
                for occupation in range(12))
    assert 0 < vacuum_shift < exact_trace
    assert isclose(trace, exact_trace, abs_tol=1e-10)
    print("8 Gaussian cutoff moments, a positive vacuum shift and the trace sum passed")


if __name__ == "__main__":
    verify()
