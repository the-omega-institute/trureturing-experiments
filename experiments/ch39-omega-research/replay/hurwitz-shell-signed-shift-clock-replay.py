#!/usr/bin/env python3
"""Check signed shift, scratch return, adjoint, and eigenphase by integers."""

from collections import Counter
from itertools import product


def signed_shift_gates(bits):
    branch = [("branch", j) for j in range(bits)]
    index = [("index", j) for j in range(bits)]
    addend = [("addend", j) for j in range(bits)]
    carries = [("carry", 0), *addend[:-1]]
    selected = ("selected", 0)
    high = ("index", bits)

    copy = [("T", selected, digit, scratch) for digit, scratch in zip(index, addend)]
    majority = []
    unmajority = []
    for a, b, c in zip(addend, branch, carries):
        majority.extend([("XOR", a, b), ("XOR", a, c), ("T", b, c, a)])
        unmajority.extend([("XOR", c, b), ("XOR", a, c), ("T", b, c, a)])

    gates = [
        *copy,
        *majority,
        ("Z", addend[-1]),
        ("CZ", selected, high),
        *reversed(unmajority),
        *reversed(copy),
    ]
    assert Counter(gate[0] for gate in gates) == {
        "T": 4 * bits,
        "XOR": 4 * bits,
        "Z": 1,
        "CZ": 1,
    }
    return gates


def run(gates, wires):
    sign = 0
    for gate, *args in gates:
        if gate == "T":
            first, second, target = args
            wires[target] ^= wires[first] & wires[second]
        elif gate == "XOR":
            control, target = args
            wires[target] ^= wires[control]
        elif gate == "Z":
            (target,) = args
            sign ^= wires[target]
        else:
            first, second = args
            assert gate == "CZ"
            sign ^= wires[first] & wires[second]
    return sign


def verify(bits):
    size = 1 << bits
    modulus = 2 * size
    gates = signed_shift_gates(bits)
    for selected, index, branch in product(range(2), range(modulus), range(size)):
        wires = {("selected", 0): selected, ("carry", 0): 0}
        for j in range(bits):
            wires["branch", j] = (branch >> j) & 1
            wires["addend", j] = 0
        for j in range(bits + 1):
            wires["index", j] = (index >> j) & 1
        original = wires.copy()

        sign = run(gates, wires)
        total = branch + selected * index
        expected = original.copy()
        for j in range(bits):
            expected["branch", j] = (total >> j) & 1
        assert wires == expected
        assert sign == (total // size) % 2
        new_branch = total % size
        assert (sign * size - branch) % modulus == (selected * index - new_branch) % modulus

        assert run(reversed(gates), wires) == sign
        assert wires == original
    return 2 * modulus * size


if __name__ == "__main__":
    cases = sum(verify(bits) for bits in range(1, 8))
    print(f"Verified {cases} signed shifts, clean adjoints, and exact Fourier exponents.")
