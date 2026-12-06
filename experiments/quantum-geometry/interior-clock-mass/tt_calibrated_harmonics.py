"""Replay two radiative phase readings and their independent vacuum references."""

from math import acos, ceil, cos, exp, fsum, log, pi, sqrt


def gaussian(y):
    return exp(-y * y / 2) / sqrt(2 * pi)


def cosine_integral(density, r, half_steps):
    # At either endpoint both shifted Gaussian tails are below 1e-30.
    step = 14 / half_steps
    return step * fsum(
        density(j * step) * cos(r * j * step)
        for j in range(-half_steps, half_steps + 1)
    )


def half_fringe_strength(overlap):
    low, high = 0.0, sqrt(2 * log(2))
    for _ in range(60):
        mid = (low + high) / 2
        if (1 - overlap * mid**2) * exp(-mid**2 / 2) > 0.5:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def ratio_interval(signal, blank, radius):
    assert blank > radius
    corners = [(signal + ds) / (blank + db)
               for ds in (-radius, radius) for db in (-radius, radius)]
    return min(corners), max(corners)


def residual_upper(signals, blanks, radius):
    lo, hi = ratio_interval(signals[0], blanks[0], radius)
    _, hi_second = ratio_interval(signals[1], blanks[1], radius)
    return 1 + hi_second - 2 * max(0.0, lo, -hi)**2


def sufficient_block_size(signals, blanks, confidence_error=0.05):
    # With high probability measured means lie within epsilon of predictions.
    # Every mean in the measured confidence box is then within 2 epsilon.
    low, high = 0.0, min(blanks) / 4
    for _ in range(60):
        mid = (low + high) / 2
        if residual_upper(signals, blanks, 2 * mid) < 0:
            low = mid
        else:
            high = mid
    epsilon = 0.99 * low
    return ceil(2 * log(8 / confidence_error) / epsilon**2)


def replay(overlap):
    r = half_fringe_strength(overlap)
    # The two incoming amplitudes have modulus one and opposite phases in
    # phase space (alpha and -alpha). Rotate the pair as a whole to match.
    projected_shift = acos(1 - overlap * r**2) / r
    assert projected_shift <= 2 * sqrt(overlap)

    def one_quantum(y):
        return (1 - overlap + overlap * y**2) * gaussian(y)

    def coherent_pair(y):
        return (gaussian(y - projected_shift) + gaussian(y + projected_shift)) / 2

    for steps in (140, 280):
        samples = [[cosine_integral(density, k * r, steps) for k in (1, 2)]
                   for density in (gaussian, one_quantum, coherent_pair)]
        blank, quantum, coherent = samples
        for i, strength in enumerate((r, 2 * r)):
            closed_blank = exp(-strength**2 / 2)
            assert abs(blank[i] - closed_blank) < 3e-15
            assert abs(quantum[i] - closed_blank * (1 - overlap * strength**2)) < 3e-15
            assert abs(coherent[i] - closed_blank * cos(projected_shift * strength)) < 3e-15
        assert abs(quantum[0] - 0.5) < 3e-15 and abs(coherent[0] - 0.5) < 3e-15
        assert abs(residual_upper(coherent, blank, 0)) < 2e-14
        assert abs(residual_upper(quantum, blank, 0) + 2 * overlap**2 * r**4) < 2e-14

    click_gap = (coherent[1] - quantum[1]) / 2
    assert abs(click_gap - blank[1] * overlap**2 * r**4) < 3e-15
    print(f"s={overlap:g} r={r:.9f}  P_quantum={(1+quantum[1])/2:.12f}  "
          f"P_pair={(1+coherent[1])/2:.12f}  gap={click_gap:.7g}  "
          f"sufficient trials/block={sufficient_block_size(quantum, blank):.4g}")


if __name__ == "__main__":
    for s in (0.5, 0.1, 0.01, 0.000167):
        replay(s)
