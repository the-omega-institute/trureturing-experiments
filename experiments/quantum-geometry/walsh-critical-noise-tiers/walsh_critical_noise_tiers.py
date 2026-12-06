"""Replay exact two-attempt whitening at the adjacent-capacity boundaries."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def shear_parameters():
    offset_squared = Q(1, 60)
    u = offset_squared + Q(1, 4)
    eigenvalue, gap = Q(5, 3), Q(16, 15)
    # The Gram matrix has trace 2+u and determinant one.
    assert eigenvalue + 1 / eigenvalue == 2 + u
    assert eigenvalue - 1 / eigenvalue == gap
    assert gap**2 == u * (u + 4)
    p = Q(4, 7) * (2 + offset_squared) / eigenvalue
    assert p == Q(121, 175)
    # The squared overlap of the bottom Gram rays is half one plus the
    # dot product of their unit Pauli directions.
    dot = (u**2 + 4 * offset_squared - 1) / gap**2
    overlap_squared = (1 + dot) / 2
    assert overlap_squared == 1 - 1 / gap**2 == Q(31, 256)
    return p, overlap_squared


def verify_boundary(p, overlap_squared, joint, walsh, verify_rows):
    q = 1 - p
    signal = 1 - overlap_squared
    weight = Q(1) if joint else 1 / (1 + overlap_squared)
    k = q**2 * weight * signal**2
    assert k == (Q(59049, 802816) if joint else Q(59049, 900032))
    assert 0 < k < Q(1, 2)
    eta = (1 - 2 * k) / (1 - k)
    opposite = eta / 2
    assert 0 < eta < 1 and k == (1 - eta) / (2 - eta)

    noise_limit = Q(1, 100)
    minimum_signal = (1 - noise_limit) * signal + noise_limit / 2
    assert signal > Q(1, 2)
    max_repair = (k - q**2 * weight * minimum_signal**2) / (2 * p * q * minimum_signal)
    assert 0 < max_repair < Q(1, 2)

    # At the endpoint both-fail alone loses correct probability. The
    # repair uses only the two flags with exactly one failure.
    limiting_ratio = opposite * q**2 * weight * (signal - Q(1, 4))
    for delta in (noise_limit, Q(1, 1000), Q(1, 10000)):
        noisy_signal = (1 - delta) * signal + delta / 2
        main_correct = q**2 * weight * noisy_signal**2
        main_wrong = q**2 * weight * (delta / 2)**2
        assert main_correct < k

        repair = (k - main_correct) / (2 * p * q * noisy_signal)
        assert 0 < repair <= max_repair < Q(1, 2)
        correct = main_correct + 2 * p * q * repair * noisy_signal
        wrong = main_wrong + 2 * p * q * repair * delta / 2
        assert correct == k and wrong > main_wrong > 0
        error = opposite * wrong
        assert limiting_ratio < error / delta**2 < limiting_ratio * (1 + 2 * delta)
        verify_rows(walsh, eta, correct, wrong, error)

    access = "joint" if joint else "fixed side first"
    print(f"{access}: k={k}, eta={eta}, all eight output rows certified.")


def main():
    parent = Path(__file__).resolve().parent.parent
    noisy = run_path(str(parent / "walsh-depolarizing-failures/walsh_depolarizing_failures.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    p, overlap_squared = shear_parameters()
    for joint in (True, False):
        verify_boundary(p, overlap_squared, joint, walsh, noisy["verify_rows"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
