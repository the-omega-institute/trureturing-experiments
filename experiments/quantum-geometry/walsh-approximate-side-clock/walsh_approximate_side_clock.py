"""Check finite-copy discrimination bounds for approximate Walsh whitening."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def verify_rule(labels, rows, targets, eta, retention, flips):
    """Replay a symmetric instrument specified by two pairs of spin expectations."""
    true_keep, opposite_keep = retention
    true_flip, opposite_flip = flips
    assert all(0 <= keep and 0 <= flip and keep + flip <= 1
               for keep, flip in zip(retention, flips))

    true_mass = 1 - eta / 2
    opposite_mass = eta / 2
    noise = eta / 8
    leakage = 3 * noise * (1 - opposite_mass / true_mass)
    success = true_mass * (true_keep + true_flip) + opposite_mass * (opposite_keep + opposite_flip)
    assert 0 < success <= 1

    errors = []
    for (true_spin, true_spectator), row, target in zip(labels, rows, targets):
        output = [Q(0)] * len(labels)
        for i, ((spin, _spectator), weight) in enumerate(zip(labels, row)):
            keep, flip = ((true_keep, true_flip) if spin == true_spin
                          else (opposite_keep, opposite_flip))
            output[i] += weight * keep
            for j, (output_spin, _) in enumerate(labels):
                if output_spin != spin:
                    output[j] += weight * flip / 4
        assert sum(output) == success
        matching = sum(weight for (spin, _), weight in zip(labels, output) if spin == true_spin)
        misses = sum(weight for (spin, spectator), weight in zip(labels, output)
                     if spin == true_spin and spectator != true_spectator)
        assert matching == true_mass * true_keep + opposite_mass * opposite_flip
        assert misses >= 3 * noise * (true_keep + opposite_flip)
        conditional_error = sum(abs(weight / success - goal) for weight, goal in zip(output, target)) / 2
        assert success * conditional_error >= misses - 3 * noise * matching / true_mass
        assert success * conditional_error >= leakage * opposite_flip
        assert true_mass * true_flip >= (Q(1, 2) - conditional_error) * success - opposite_mass
        errors.append(conditional_error)
    return success, max(errors)


def main():
    parent = Path(__file__).resolve().parent.parent
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    prior = run_path(str(parent / "walsh-repeated-side-clock/walsh_repeated_side_clock.py"))
    dot, binomial_pair, minimum_cost_test = (
        prior["dot"], prior["binomial_pair"], prior["minimum_cost_test"]
    )
    labels = walsh["LABELS"]
    eta = Q(1, 2)
    odds = (2 - eta) / eta
    gain_required = (1 - eta) / (2 - eta)
    rows = tuple(walsh["pinched_walsh_row"](label, eta) for label in labels)
    targets = tuple(walsh["whiten"](row) for row in rows)
    print("copies\tdeterministic error\ttype-II leakage")
    for copies in (1, 2, 4, 8, 16, 32):
        first, second = binomial_pair(copies)
        gains = [a - b / odds for a, b in zip(first, second)]
        flip = minimum_cost_test(gains, second, gain_required)
        true_flip, opposite_flip = dot(first, flip), dot(second, flip)
        assert true_flip - opposite_flip / odds == gain_required
        success, error = verify_rule(
            labels, rows, targets, eta, (1 - true_flip, 1 - opposite_flip), (true_flip, opposite_flip)
        )
        assert success == 1 and error == opposite_flip / 8
        if copies == 1:
            assert error == Q(1, 40)

        # Two legal heralded rules with different success patterns.
        weighted_scale = tuple(Q(k + 1, copies + 1) for k in range(copies + 1))
        for scale in (tuple(Q(1, 2) for _ in first), weighted_scale):
            keep = tuple(weight * (1 - route) for weight, route in zip(scale, flip))
            heralded_flip = tuple(weight * route for weight, route in zip(scale, flip))
            verify_rule(labels, rows, targets, eta,
                        (dot(first, keep), dot(second, keep)),
                        (dot(first, heralded_flip), dot(second, heralded_flip)))
        print(copies, error, opposite_flip, sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
