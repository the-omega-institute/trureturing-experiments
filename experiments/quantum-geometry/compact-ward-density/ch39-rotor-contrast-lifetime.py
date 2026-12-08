"""Replay repeated conserving scattering on a single rotor–store energy shell."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def mode_outputs(level, limit, command):
    if abs(level) == limit:
        return ((0, level, 1),)
    return ((-1, level + 1, command), (1, level - 1, 1))


def density_step(state, limit, command):
    """Trace the fresh outgoing mode after applying the scattering isometry."""
    reference = Counter()
    pair = Counter()
    active = 0
    for (left, right), weight in state.items():
        if left == right and abs(left) < limit:
            active += weight
        for left_output, right_output in product(mode_outputs(left, limit, command),
                                                 mode_outputs(right, limit, command)):
            m, left_recoil, left_phase = left_output
            n, right_recoil, right_phase = right_output
            if m == n:
                denominator = 1 if m == 0 else 2
                reference[left_recoil, right_recoil] += weight / denominator
            if left_recoil == right_recoil and m and n:
                pair[m, n] += weight * left_phase * right_phase / 2
    assert pair[1, 1] == pair[-1, -1] == active / 2
    assert pair[1, -1] == pair[-1, 1]
    assert sum(weight for (n, m), weight in reference.items() if n == m) == 1
    return reference, active, pair[1, -1]


def coherence_weights(state, limit):
    return {n: state.get((n + 2, n), Q(0)) for n in range(1 - limit, limit - 2)}


def coherence_step(weights):
    return {n: (weights.get(n - 1, Q(0)) + weights.get(n + 1, Q(0))) / 2 for n in weights}


def coherence_budget(weights, limit):
    return sum(abs(weight) * (n + limit) * (limit - 2 - n)
               for n, weight in weights.items())


def active_budget(state, limit):
    return sum(weight * (limit**2 - n**2) for (n, m), weight in state.items() if n == m)


def check_budgets(pure_density, store_after):
    for limit in range(2, 9):
        def potential(n):
            return (n + limit) * (limit - 2 - n)

        assert potential(-limit) == potential(limit - 2) == 0
        for n in range(1 - limit, limit - 2):
            assert potential(n) - Q(potential(n - 1) + potential(n + 1), 2) == 1
        for n in range(-limit, limit + 1):
            for mode, recoil, _ in mode_outputs(n, limit, -1):
                original = (n, limit**2 - n**2)
                assert store_after(original, mode) == (recoil, limit**2 - recoil**2)
                assert original[0] == recoil + mode and abs(recoil) <= limit

    limit = 4
    state = pure_density((-3, -1, 1, 3))
    weights = coherence_weights(state, limit)
    visibility_total = coherence_budget(weights, limit)
    active_total = active_budget(state, limit)
    assert (visibility_total, active_total) == (Q(19, 4), 11)
    visibility_prefix = active_prefix = Q(0)
    first_visibilities = []
    for _ in range(16):
        next_state, active, off_diagonal = density_step(state, limit, 1)
        assert density_step(state, limit, -1) == (next_state, active, -off_diagonal)
        visibility = 2 * abs(off_diagonal)
        assert visibility == sum(weights.values())
        first_visibilities.append(visibility)
        visibility_prefix += visibility
        active_prefix += active
        weights = coherence_step(weights)
        state = next_state
        assert weights == coherence_weights(state, limit)
        assert visibility_prefix + coherence_budget(weights, limit) == visibility_total
        assert active_prefix + active_budget(state, limit) == active_total

    assert first_visibilities[:4] == [Q(3, 4), Q(1, 2), Q(1, 2), Q(3, 8)]
    print("First four unconditional visibilities:", ", ".join(map(str, first_visibilities[:4])))
    print(f"Cumulative unconditional visibility {visibility_total}, expected active rounds {active_total}")
    return visibility_total


def histories(level, limit, command):
    paths = [((), level, 0, 1)]
    for _ in range(3):
        paths = [(history + (mode,), recoil, count + (mode != 0), phase * step_phase)
                 for history, level, count, phase in paths
                 for mode, recoil, step_phase in mode_outputs(level, limit, command)]
    return paths


def joint_record_density(state, limit, command):
    """Trace three outgoing records for a reference with no opposite-parity coherence."""
    levels = {level for pair in state for level in pair}
    paths = {level: histories(level, limit, command) for level in levels}
    joint = Counter()
    for (left, right), weight in state.items():
        if weight == 0:
            continue
        assert (left - right) % 2 == 0
        for (a, n, count_a, phase_a), (b, m, count_b, phase_b) in product(paths[left], paths[right]):
            if n == m:
                # Same-parity inputs ending at equal recoil have same-parity active counts.
                assert (count_a + count_b) % 2 == 0
                joint[a, b] += weight * Q(phase_a * phase_b, 2**((count_a + count_b)//2))
    assert sum(weight for (a, b), weight in joint.items() if a == b) == 1
    return joint


def check_joint_record(pure_density):
    state = pure_density((-3, 3))
    all_plus, all_minus = (1, 1, 1), (-1, -1, -1)
    clicks = {}
    angle_products = {}
    for command in (-1, 1):
        joint = joint_record_density(state, 4, command)
        assert joint[all_plus, all_plus] == joint[all_minus, all_minus] == Q(1, 16)
        assert joint[all_plus, all_minus] == joint[all_minus, all_plus] == Q(command, 16)
        for t in range(3):
            coherence = sum(weight for (a, b), weight in joint.items()
                            if a[t] == 1 and b[t] == -1 and a[:t] == b[:t] and a[t+1:] == b[t+1:])
            assert coherence == 0
        clicks[command] = (joint[all_plus, all_plus] + joint[all_minus, all_minus]
                           + 2 * joint[all_plus, all_minus]) / 2
        # The flagged cosine moment is X/2 on the two active modes.
        angle_products[command] = Q(1, 8) * sum(
            joint[history, tuple(-mode for mode in history)]
            for history in product((-1, 1), repeat=3)
        )
    assert clicks[1] == Q(1, 8) and clicks[-1] == 0
    assert angle_products == {-1: Q(-1, 64), 1: Q(1, 64)}
    for _ in range(12):
        state, _, off_diagonal = density_step(state, 4, 1)
        assert off_diagonal == 0
    print("Three-output joint off-diagonal b/16 with zero single-output spin-two contrast")
    print(f"Joint projector click gap {clicks[1] - clicks[-1]}")
    angle_gap = angle_products[1] - angle_products[-1]
    print(f"Local three-angle cosine product gap {angle_gap}")
    return angle_gap


def check_tidal_budget(folder, visibility_total, angle_gap):
    pulse = run_path(str(folder / "ch39-causal-elastic-shear.py"))
    fourth = pulse["fourth_pulse_derivative"]()
    factor = visibility_total / 2
    pulse_bounds = tuple(fourth * endpoint for endpoint in pulse["angular_enclosure"]())
    lower, upper = (factor * endpoint for endpoint in pulse_bounds)
    assert Q("0.0730039476716") < lower < upper < Q("0.0730039476762")
    print(f"Sum of per-slot tide factors {factor}")
    print("Summed normalized coefficients at the per-slot sample u=4 lie in "
          "[0.0730039476716, 0.0730039476762]")
    lower, upper = (angle_gap * (endpoint / 2)**3 for endpoint in pulse_bounds)
    assert Q("1.1345097385e-7") < lower < upper < Q("1.1345097388e-7")
    print("Three-slot normalized tide product gap in [1.1345097385e-7, 1.1345097388e-7]")


def main():
    folder = Path(__file__).resolve().parent
    baseline = run_path(str(folder / "ch39-angular-recoil-store.py"))
    pure_density = baseline["pure_density"]
    visibility_total = check_budgets(pure_density, baseline["store_after"])
    angle_gap = check_joint_record(pure_density)
    check_tidal_budget(folder, visibility_total, angle_gap)


if __name__ == "__main__":
    main()
