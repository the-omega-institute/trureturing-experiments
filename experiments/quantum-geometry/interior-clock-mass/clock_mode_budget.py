"""Replay the minimum dimensionless mode weight from finite clock holds (NumPy)."""

import math

import numpy as np


def minimum_weight(moments):
    """Numerical Schur complement for the stated examples, with relative rank tolerance."""
    c = np.asarray(moments, dtype=complex)
    scale = np.max(np.abs(c))
    if scale == 0:
        return 0.0
    c = c / scale
    if abs(c[0].imag) > 1e-10:
        return math.inf
    lags = np.subtract.outer(np.arange(len(c)), np.arange(len(c)))
    gram = 2 * np.where(lags >= 0, c[abs(lags)], c[abs(lags)].conj())
    eigenvalues, vectors = np.linalg.eigh(gram)
    tolerance = 1e-10 * max(1.0, eigenvalues[-1])
    if eigenvalues[0] < -tolerance:
        return math.inf
    base = -c[0].real - 2 * np.r_[0, np.cumsum(c[1:])]
    offsets = vectors.conj().T @ base
    slopes = vectors.conj().T @ np.full(len(c), 1j)
    live = eigenvalues > tolerance
    null_slopes = slopes[~live]
    null_offsets = offsets[~live]
    if np.linalg.norm(null_slopes) > 1e-9:
        t = -np.vdot(null_slopes, null_offsets).real / np.vdot(null_slopes, null_slopes).real
    else:
        # The range conditions leave t free. Minimize the remaining weighted norm.
        t = -np.vdot(slopes[live], offsets[live] / eigenvalues[live]).real / np.sum(
            np.abs(slopes[live]) ** 2 / eigenvalues[live]
        )
    if np.linalg.norm(null_offsets + t * null_slopes) > 1e-8:
        return math.inf
    return scale * np.sum(np.abs(offsets[live] + t * slopes[live]) ** 2 / eigenvalues[live])


def measured_moments(modes, holds):
    """Simulate the two observables from physical A, occupation and frequency times step."""
    k = np.arange(holds + 1)
    loss = np.zeros_like(k, dtype=float)
    phase = -0.173 * k
    for amplitude, occupation, angle in modes:
        loss += amplitude * (2 * occupation + 1) * (1 - np.cos(angle * k)) / 2
        phase += amplitude * (angle * k - np.sin(angle * k))
    c = np.r_[2 * loss[1], np.diff(loss, 2) + 0.5j * np.diff(phase, 2)]
    return loss, c


def main():
    angle = math.acos(3 / 5)
    loss, c = measured_moments([(5 / 4, 1 / 2, angle)], 2)
    np.testing.assert_allclose(c, [1, 0.6 + 0.4j])
    np.testing.assert_allclose(minimum_weight(c), 2.5)
    print(f"thermal two-hold example: L={loss[1:]}, C1={c[1]:.3f}, B_min={minimum_weight(c):.3f}")
    assert math.isinf(minimum_weight([1, 1]))  # PSD, represented only at zero sampled angle
    assert math.isinf(minimum_weight([1, 2]))  # indefinite
    assert minimum_weight([0, 0]) == 0
    np.testing.assert_allclose(minimum_weight([2.5]), 1.25)

    # Three distinct active angles with a complex first moment. Rank three, five holds.
    modes = [(5 / 4, 1 / 2, angle), (0.85, 0, 2.18)]
    _, moments = measured_moments(modes, 5)
    expected = sum(amplitude * (2 * occupation + 1) for amplitude, occupation, _ in modes)
    np.testing.assert_allclose(minimum_weight(moments), expected)
    print(f"singular five-hold history: B_min={minimum_weight(moments):.6f}")

    ell = -math.log(3 / 8)
    for n in range(2, 13):
        angles = (2 * np.arange(n) + 1) * math.pi / n
        for ratio in [-1, -0.31, 0, 0.63, 1]:
            curvature = ratio * 4 * ell * math.tan(math.pi / (2 * n))
            weights = (2 * ell + curvature / (2 * np.tan(angles / 2))) / (n * (1 - np.cos(angles)))
            assert min(weights) > -1e-12
            modes = [(max(0, w), 0, u) for w, u in zip(weights, angles)]
            loss, moments = measured_moments(modes, n)
            np.testing.assert_allclose(moments[1:], 0.5j * curvature, atol=1e-11)
            np.testing.assert_allclose([loss[-1], sum(weights), minimum_weight(moments)], n * ell)
    print(f"55 half-grid histories, including both singular endpoints; N=7 budget={7 * ell:.9f}")

    # A separate continuous hold series, with a known physical frequency floor.
    omega = angle / 0.001  # rad/s
    window = 0.020  # seconds, beginning at zero
    times = np.linspace(0, window, 8193)
    losses = 1.25 * (1 - np.cos(omega * times))
    twice_mean = np.mean(losses[:-1] + losses[1:])
    exact = 2.5 * (1 - np.sin(omega * window) / (omega * window))
    np.testing.assert_allclose(twice_mean, exact, atol=1e-7)
    fraction = 1 / (omega * window)
    lo, hi = twice_mean / (1 + fraction), twice_mean / (1 - fraction)
    assert lo <= 2.5 <= hi
    robust_lower = 0.99**2 / (1.01 - 0.59)
    assert robust_lower > 2.25
    print(f"20 ms calibration: 2 mean L={twice_mean:.7f}, B in [{lo:.6f}, {hi:.6f}]")
    print(f"separate incompatible calibration ceiling 2.25, robust lower={robust_lower:.6f}")


if __name__ == "__main__":
    main()
