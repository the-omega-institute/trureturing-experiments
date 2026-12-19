"""Replay the total-occupation counting and a noncommuting volume fixture."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


def check_multiplicities():
    total = 0
    index = 0
    for shell in range(1, 129):
        assert index == shell * (shell - 1) // 2
        for remainder in range(1, shell + 1):
            index += 1
            total += shell**2
            assert total == index**2 + remainder * (shell - remainder)
    print("exact occupation indices checked:", index)


def check_propagation():
    weights = np.repeat(np.arange(1, 6, dtype=float) ** 2, np.arange(1, 6))
    count = len(weights)
    rng = np.random.default_rng(43)
    real = rng.normal(size=(count, count))
    imag = rng.normal(size=(count, count))
    raw = real + 1j * imag
    coupling = (raw + raw.conj().T) / (2 * np.sqrt(count))
    correction = raw.conj().T @ raw / count
    diagonal = np.diag(weights)
    damping = diagonal + correction
    assert np.linalg.norm(coupling @ damping - damping @ coupling) > 1
    assert np.linalg.eigvalsh(damping - diagonal).min() > -1e-12

    c = 1.0
    delta = 0.035
    duration = 0.4

    def derivative(time, flat):
        matrix = flat.reshape(count, count)
        hamiltonian = (1 + 0.3 * np.sin(2 * time)) * coupling + time * diagonal
        return ((-1j * hamiltonian - delta * damping) @ matrix).ravel()

    evolution = solve_ivp(
        derivative,
        (0, duration),
        np.eye(count, dtype=complex).ravel(),
        rtol=2e-11,
        atol=2e-13,
    )
    assert evolution.success, evolution.message
    final = evolution.y[:, -1].reshape(count, count)
    singular = np.linalg.svd(final, compute_uv=False)
    indices = np.arange(1, count + 1)
    volume_log_bound = -c * delta * duration * np.cumsum(weights)
    observed_volume_log = np.cumsum(np.log(singular))
    assert np.all(observed_volume_log <= volume_log_bound + 1e-9)
    singular_log_bound = volume_log_bound / indices
    assert np.all(np.log(singular) <= singular_log_bound + 1e-9)
    assert np.all(singular_log_bound <= -c * delta * duration * indices)

    comparison = np.exp(-c * delta * duration * weights)
    assert np.all(np.cumsum(np.log(comparison)) <= volume_log_bound + 1e-12)
    assert np.max(np.abs(np.cumsum(np.log(comparison)) - volume_log_bound)) < 1e-11
    for power in (0.5, 1.0, 2.0):
        bound = 1 / np.expm1(power * c * delta * duration)
        assert np.sum(singular**power) < bound
    for threshold in (0.5, 0.8, 0.95, 0.99):
        rank_bound = np.log(1 / threshold) / (c * delta * duration)
        assert np.count_nonzero(singular > threshold) <= rank_bound
    print("noncommuting singular values:", singular[[0, 4, 9, 14]])
    print("largest volume log excess:", np.max(observed_volume_log - volume_log_bound))


def check_finite_section_tails():
    weights = np.repeat(np.arange(1, 8, dtype=float), np.arange(1, 8))
    size = len(weights)
    delta = 0.12
    duration = 0.6
    hamiltonian = np.diag(weights**2 * 0.5).astype(complex)
    for j in range(size - 1):
        value = (1 + 0.3j) * min(weights[j], weights[j + 1])**2
        hamiltonian[j, j + 1] = value
        hamiltonian[j + 1, j] = value.conjugate()
    damping = np.diag(weights**2)
    generator = -1j * hamiltonian - delta * damping
    full = expm(duration * generator)
    full_singular = np.linalg.svd(full, compute_uv=False)
    differences = []
    for cutoff in (2, 4, 5, 6):
        count = cutoff * (cutoff + 1) // 2
        padded = np.zeros_like(full)
        padded[:count, :count] = expm(duration * generator[:count, :count])
        singular = np.linalg.svd(padded, compute_uv=False)
        error = np.linalg.svd(padded - full, compute_uv=False)
        for k in range(1, (size + 1) // 2 + 1):
            assert error[2 * k - 2] <= singular[k - 1] + full_singular[k - 1] + 1e-12
            assert error[2 * k - 2] <= 2 * np.exp(-delta * duration * k) + 1e-12
        # Directly verify the two-sided occupation tail inequality.
        end_weight_norm = (
            np.linalg.norm(weights[:, None] * padded, ord=2)
            + np.linalg.norm(padded * weights[None, :], ord=2)
        )
        for shell in range(1, 7):
            rank = shell * (shell + 1) // 2
            tails = (
                np.linalg.norm(padded[rank:, :], ord=2)
                + np.linalg.norm(padded[:, rank:], ord=2)
            )
            assert tails <= end_weight_norm / (shell + 1) + 1e-12
        differences.append(float(error[0]))
    print("finite-section operator errors against the seven-shell fixture:", differences)


if __name__ == "__main__":
    check_multiplicities()
    check_propagation()
    check_finite_section_tails()
