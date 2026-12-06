"""Exact echo controls for a calibrated one-qubit midpoint."""
from fractions import Fraction as Q
from itertools import product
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


def certify_native_two_gate(holonomy):
    target = (Q(1, 2),)*4
    native = act(holonomy, target)
    units = tuple((Q(1, 2), *(Q(sign, 2) for sign in signs))
                  for signs in product((1, -1), repeat=3))
    assert native == (Q(1, 2), Q(-1, 2), Q(1, 2), Q(1, 2))
    left_first, left_second = next(
        (first, second)
        for first, second in product(range(8), repeat=2)
        if multiply(units[second], units[first]) == native
    )
    right_second = units.index(conjugate(units[0]))
    native_word = (8*left_first, 8*left_second + right_second)
    identity_word = (0, 9*right_second)
    inverse = tuple(zip(*holonomy))

    for word, gate in ((identity_word, ONE), (native_word, target)):
        for representative in (ONE, I, J, K):
            state = act(holonomy, representative)
            for index in word:
                left, right = divmod(index, 8)
                state = multiply(multiply(units[left], state), conjugate(units[right]))
            assert hopf(act(inverse, state)) == rotate(gate, hopf(representative))

    # The saturating quantum control detects the Bell-state branch and applies
    # the target to the stored input with probability beta squared.
    alpha_squared = target[0]**2
    beta_squared = 1 - alpha_squared
    outputs = [
        tuple(alpha_squared*x + beta_squared*y for x, y in zip(axis, rotate(target, axis)))
        for axis in BLOCH_BASIS
    ]
    assert choi_fidelity(outputs, target) == 1-alpha_squared*beta_squared == Q(13, 16)
    identity_residual = Q(1, 70)
    midpoint_error = Q(1, 100)
    # eta <= sqrt(2 epsilon) <= 1/70 for epsilon <= 1/10000.
    assert Q(2, 10000) <= identity_residual**2
    assert (alpha_squared + identity_residual + midpoint_error)**2 + beta_squared < Q(91, 100)**2
    assert (Q(91, 100) + target[0]*identity_residual)**2 < Q(17, 20)
    print("native identity and rotation words =", identity_word, native_word,
          "sharp standard fidelity =", Q(13, 16), "robust upper bound <", Q(17, 20))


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
    certify_native_two_gate(right_holonomy)


if __name__ == "__main__":
    main()
