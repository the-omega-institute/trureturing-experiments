"""Compare rotor and energy-store preparations for the elastic shear source."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def total_energy(reference):
    rotor, store = reference
    return rotor**2 + store


def store_after(reference, mode):
    rotor, store = reference
    recoil = rotor - mode
    return recoil, store + rotor**2 - recoil**2


def pure_density(support):
    return {(left, right): Q(1, len(support))
            for left, right in product(support, repeat=2)}


def reference_marginal(state, subsystem):
    result = Counter()
    for (left, right), weight in state.items():
        if left[1 - subsystem] == right[1 - subsystem]:
            result[left[subsystem], right[subsystem]] += weight
    return result


def output_pair(state, command, *, balanced=True):
    """Trace out the rotor and store after the conserved scattering map."""
    support = {left for left, _ in state}
    columns = {}
    for reference in support:
        rotor, _ = reference
        modes = (-1, 1) if balanced else (rotor,)
        column = []
        for mode in modes:
            assert mode in (-1, 1)
            destination = store_after(reference, mode)
            assert destination[1] >= 0
            assert mode + destination[0] == rotor
            assert total_energy(destination) == total_energy(reference)
            assert store_after(destination, -mode) == reference
            column.append((mode, destination))
        columns[reference] = column
    outputs = [output for column in columns.values() for output in column]
    assert len(outputs) == len(set(outputs))

    result = Counter()
    for (left, right), weight in state.items():
        for (m, left_store), (n, right_store) in product(columns[left], columns[right]):
            if left_store == right_store:
                phase = command if m != n else 1
                result[m, n] += phase * weight / (2 if balanced else 1)
    assert result[-1, -1] == result[1, 1] == Q(1, 2)
    assert result[-1, 1] == result[1, -1]
    return result


def check_recoil_store():
    rotor_levels = (-3, -1, 1, 3)
    correlated = pure_density(tuple((n, 16 - n*n) for n in rotor_levels))
    rotor = reference_marginal(correlated, 0)
    store = reference_marginal(correlated, 1)
    product_control = {((n, e), (m, f)): a*b
                       for (n, m), a in rotor.items()
                       for (e, f), b in store.items()}
    energy_dephased = {(left, right): weight for (left, right), weight in correlated.items()
                       if left[1] == right[1]}
    assert all(reference_marginal(control, 0) == rotor
               and reference_marginal(control, 1) == store
               for control in (product_control, energy_dephased))
    assert {total_energy(left) for left, _ in energy_dephased} == {16}
    assert {total_energy(left) for left, _ in product_control} == {8, 16, 24}
    assert energy_dephased == {
        **{pair: weight / 2 for pair, weight in pure_density(((-3, 7), (3, 7))).items()},
        **{pair: weight / 2 for pair, weight in pure_density(((-1, 15), (1, 15))).items()},
    }

    stationary_limit = pure_density(((-1, 7), (1, 7)))
    cases = (("fixed-energy correlated", correlated, Q(3, 4)),
             ("product of marginals", product_control, Q(1, 4)),
             ("fixed-energy separable", energy_dephased, Q(1, 4)),
             ("stationary store balanced limit", stationary_limit, Q(1, 2)))
    for label, reference, visibility in cases:
        for command in (-1, 1):
            output = output_pair(reference, command)
            assert 2 * output[1, -1] == command * visibility
        print(f"{label}: visibility {visibility}")
    assert 2 * output_pair(stationary_limit, 1, balanced=False)[1, -1] == 1
    print("Unbalanced conserving control with an independent stationary store: visibility 1")
    return cases[:3]


def check_orientation_transfer(cases):
    # These eight angles exactly integrate the degree-four trigonometric
    # products in the spin-two readout. The cos/sin values recur after pi.
    orientations = ((1, 0), (0, 1), (-1, 0), (0, -1)) * 2
    for _, _, visibility in cases:
        for command in (-1, 1):
            weights = [Q(1 + command * visibility * cosine, len(orientations))
                       for cosine, _ in orientations]
            assert min(weights) >= 0 and sum(weights) == 1
            assert sum(p * c for p, (c, _) in zip(weights, orientations)) == command * visibility / 2
            assert sum(p * s for p, (_, s) in zip(weights, orientations)) == 0

    # The radial transverse envelope dominates every rotated cube.
    for y, z in product((Q(i, 8) for i in range(-8, 9)), repeat=2):
        radial_factor = (1 - (y*y + z*z)/2)**2
        cube_factor = (1 - y*y) * (1 - z*z)
        assert radial_factor - cube_factor == (y*y - z*z)**2/4

    baseline = run_path(str(Path(__file__).with_name("ch39-causal-elastic-shear.py")))
    no_arrival, _ = baseline["check_support_and_envelope"](baseline["stress_symbols"]())
    assert no_arrival == Q(47, 16)
    fourth = baseline["fourth_pulse_derivative"]()
    baseline_lower, baseline_upper = (fourth * bound for bound in baseline["angular_enclosure"]())
    intervals = (("0.0115269391060", "0.0115269391068"),
                 ("0.0038423130353", "0.0038423130357"),
                 ("0.0038423130353", "0.0038423130357"))
    print(f"Branch tides agree before u={no_arrival} at R>1")
    for (label, _, visibility), (lower, upper) in zip(cases, intervals):
        factor = visibility / 2
        assert Q(lower) < factor * baseline_lower < factor * baseline_upper < Q(upper)
        print(f"{label}: tide factor {factor}, outgoing normalized tide in [{lower}, {upper}]")


if __name__ == "__main__":
    check_orientation_transfer(check_recoil_store())
