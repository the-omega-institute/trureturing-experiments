"""Exact echo controls for a calibrated one-qubit midpoint."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

echo = run_path(str(Path(__file__).with_name("ch39-hopf-holonomy-channel.py")))
ONE, I, J, K = (echo[name] for name in ("ONE", "I", "J", "K"))
loop, act, dot = (echo[name] for name in ("loop", "act", "dot"))
multiply, conjugate, hopf = (echo[name] for name in ("multiply", "conjugate", "hopf"))
phase_mean = echo["phase_mean"]

BLOCH_BASIS = (I, J, K)
QUARTER_TURN = (1, 1, 0, 0)


def rotate(rotor, ray):
    squared_norm = dot(rotor, rotor)
    product = multiply(multiply(rotor, ray), conjugate(rotor))
    return tuple(Q(component, squared_norm) for component in product)


def choi_fidelity(outputs, target):
    overlaps = sum(dot(result, rotate(target, axis))
                   for result, axis in zip(outputs, BLOCH_BASIS))
    return (1 + overlaps) / 4


def certify_midpoint(holonomy, expected_alignment):
    inverse = tuple(zip(*holonomy))
    alignment = dot(I, act(holonomy, I))
    assert alignment == expected_alignment
    assert act(inverse, phase_mean(holonomy, ONE)) == (0, alignment, 0, 0)

    pauli_axes = (ONE, I, J, K)
    weights = ((1 + 3*alignment)/4,) + ((1 - alignment)/4,)*3
    assert min(weights) >= 0 and sum(weights) == 1
    expected_fidelities = (1, 1, (1 + alignment)/2)
    for gate, expected in zip((ONE, I, QUARTER_TURN), expected_fidelities):
        # Omit the common square-root normalization of the gate rotor.
        physical_gate = act(holonomy, gate)
        for q in (ONE, I, J, K, (Q(3, 5), 0, Q(4, 5), 0)):
            after_gate = multiply(physical_gate, act(holonomy, q))
            returned = act(inverse, after_gate)
            ray = tuple(Q(component, dot(returned, returned)) for component in hopf(returned))
            assert ray == rotate(gate, hopf(q))

        # A retained Pauli label gives a standard quantum process with memory.
        outputs = []
        for axis in BLOCH_BASIS:
            branches = [
                rotate(pauli, rotate(gate, rotate(pauli, axis)))
                for pauli in pauli_axes
            ]
            outputs.append(tuple(
                sum(weight*component for weight, component in zip(weights, coordinate))
                for coordinate in zip(*branches)
            ))
        assert choi_fidelity(outputs, gate) == expected

    return expected_fidelities[-1]


def main():
    original = ((5, 0, 0, 0), (3, 4, 0, 0), (3, 0, 4, 0))
    print("book triangle: geometry = 1, calibrated quantum process =",
          certify_midpoint(loop(*original), Q(15, 17)))
    right_holonomy = loop(ONE, I, J)
    print("right triangle: geometry = 1, calibrated quantum process =",
          certify_midpoint(right_holonomy, Q(0)))

    # A different lift of the identity gate has identical midpoint readout.
    inverse = tuple(zip(*right_holonomy))
    for representative in (ONE, I, J, K, (Q(3, 5), 0, Q(4, 5), 0)):
        midpoint = act(right_holonomy, representative)
        shifted = multiply(midpoint, I)
        assert hopf(shifted) == hopf(midpoint)
        reversed_ray = hopf(act(inverse, shifted))
        assert reversed_ray == tuple(-component for component in hopf(representative))
    print("right triangle: phase-shifted identity lift return = 0")

    # Both calibration Choi infidelities are at most (1/20)^2.
    root_error_sum = 2*Q(1, 20)
    coefficient_upper = Q(1, 100)
    robust_bound = (1 + coefficient_upper)/2 + 2*root_error_sum + root_error_sum**2/2
    assert robust_bound == Q(71, 100)
    print("right triangle: quantum bound with calibration tolerances =", robust_bound)


if __name__ == "__main__":
    main()
