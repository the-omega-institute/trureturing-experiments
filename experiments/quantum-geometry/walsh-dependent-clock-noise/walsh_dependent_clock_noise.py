"""Replay exact joint whitening under three noise laws with the same marginals."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def orbit_weights(t, invert):
    # After row rescaling by a^(m-j)b^j and column rescaling by
    # (a/b)^m for the swapped rays, each parity has columns 1 and
    # (t/(1-t))^j in its possible weights j.
    ratio = t / (1 - t)
    for copies in (1, 2, 3):
        for parity in (0, 1):
            weights = tuple(range(parity, copies + 1, 2))
            assert 1 <= len(weights) <= 2
            if len(weights) == 2:
                assert ratio**weights[0] != ratio**weights[1]

    # Tensor overlap Gram matrix for (a,b), (a,-b), (b,a), (b,-a).
    # At four copies all entries are rational, since the one-copy
    # overlaps are zero, ±(a²-b²), or ±2ab off the diagonal.
    diagonal = (2 * t - 1)**4
    cross = (4 * t * (1 - t))**2
    gram = ((1, diagonal, cross, 0), (diagonal, 1, 0, cross),
            (cross, 0, 1, diagonal), (0, cross, diagonal, 1))
    determinant, inverse = invert(gram)
    assert determinant > 0
    endpoint_inner = (t**2, t**2, (1 - t)**2, (1 - t)**2)
    coefficients = tuple(sum(a * b for a, b in zip(row, endpoint_inner)) for row in inverse)
    assert all(sum(a * b for a, b in zip(row, coefficients)) == expected
               for row, expected in zip(gram, endpoint_inner))
    spin_zero = 1 - sum(a * b for a, b in zip(endpoint_inner, coefficients))
    spin_one = 1 - t**4 - (1 - t)**4

    mix = t * (1 - t)
    assert spin_zero == 6 * mix**2 / ((1 - 2 * mix)**2 + 12 * mix**2)
    assert spin_zero == Q(145951875, 1622461448)
    assert spin_one == Q(865576575, 2147483648)
    return spin_zero, spin_one


def check_pauli_marginal(delta):
    weights = (1 - 3 * delta / 4,) + (delta / 4,) * 3
    assert min(weights) > 0 and sum(weights) == 1
    # On its own Pauli direction a nonidentity conjugation fixes
    # the direction, and on the other two it reverses the sign.
    for axis in range(1, 4):
        multiplier = sum(w if i in (0, axis) else -w for i, w in enumerate(weights))
        assert multiplier == 1 - delta


def verify_models(p, t, directed_weights, walsh, verify_rows):
    q = 1 - p
    k, eta = Q(1, 2000), Q(1998, 1999)
    assert k == (1 - eta) / (2 - eta)
    failure_mass = q**4
    capacities = tuple(failure_mass * weight for weight in directed_weights)
    assert k < capacities[0] < capacities[1] < failure_mass
    assert capacities[0] == Q(248207393286, 304338276300625)
    for capacity in capacities:
        calibration = k / capacity
        assert 0 < calibration < 1 and capacity * calibration == k

    signal = 1 - t
    assert k < failure_mass * signal**4
    opposite = eta / 2
    for delta in (Q(1, 100), Q(1, 1000), Q(1, 10000)):
        check_pauli_marginal(delta)
        verify_rows(walsh, eta, k, Q(0), Q(0))

        independent_correct = ((1 - delta) * signal + delta / 2)**4
        replacement_correct = (1 - delta) * signal**4 + delta / 16
        for conditional_correct, conditional_wrong, power in (
            (independent_correct, (delta / 2)**4, 4),
            (replacement_correct, delta / 16, 1),
        ):
            calibration = k / (failure_mass * conditional_correct)
            assert 0 < calibration < 1
            correct = failure_mass * calibration * conditional_correct
            wrong = failure_mass * calibration * conditional_wrong
            assert correct == k
            error = opposite * wrong
            assert 0 < opposite * k / 16 <= error / delta**power < opposite * k / 8
            verify_rows(walsh, eta, correct, wrong, error)
        print(f"delta={delta}: zero, fourth-power and linear errors verified on all eight labels.")

    # The support and positive Pauli weights also apply at full depolarization.
    check_pauli_marginal(Q(1))
    verify_rows(walsh, eta, k, Q(0), Q(0))
    print(f"Shared Pauli noise reaches exact whitening at k={k}; capacity={capacities[0]}.")


def main():
    parent = Path(__file__).resolve().parent.parent
    fan = run_path(str(parent / "timelike-riemann-fan/ch39-timelike-riemann-fan.py"))
    tiers = run_path(str(parent / "walsh-critical-noise-tiers/walsh_critical_noise_tiers.py"))
    noisy = run_path(str(parent / "walsh-depolarizing-failures/walsh_depolarizing_failures.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    p, t = tiers["shear_parameters"]()
    directed_weights = orbit_weights(t, fan["invert"])
    verify_models(p, t, directed_weights, walsh, noisy["verify_rows"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
