# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Certify the shortest zeta-zero prefix detecting every feasible repeated orthogonal triple."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))
words = [model["endpoint_word"](i) for i in range(64)]
vertices = tuple(product((-1, 1), repeat=3))


def simultaneous_sign_class(left, right):
    return min(left + right, tuple(-x for x in left + right))


def rotor_class(address):
    left, right = words[address & 63], words[address >> 6]
    if abs(left[0]) != 2 or abs(right[0]) != 2:
        return None
    return simultaneous_sign_class(tuple(a // left[0] for a in left[1:]),
                                   tuple(a // right[0] for a in right[1:]))


def signed_address(height, logarithms):
    address = 0
    for coordinate, frequency in enumerate(logarithms):
        side, axis = divmod(coordinate, 3)
        for step in (0, 1):
            cosine = ((step + 1)*height*frequency).cos()
            assert cosine > 0 or cosine < 0
            if cosine < 0:
                address |= 1 << (6*side + 3*step + axis)
    return address


def main():
    ctx.prec = 100
    logarithms = [arb(prime).log() for prime in (2, 3, 5, 7, 11, 13)]
    classes = [rotor_class(address) for address in range(4096)]
    multiplicities = Counter(c for c in classes if c is not None)
    assert len(multiplicities) == 32 and set(multiplicities.values()) == {32}
    witness = (3, -2, -1, 2)
    conjugate = (3, 2, 1, -2)
    dot, multiply = model["dot"], model["multiply"]
    witness_classes = {
        simultaneous_sign_class(left, right) for left in vertices for right in vertices
        if dot(multiply(multiply(conjugate, (0, *left)), witness)[1:], right) == -dot(witness, witness)
    }
    last_class = (-1, 1, 1, 1, -1, -1)
    assert witness_classes == {last_class}
    first = {}
    witness_hits = []
    inactive_indices = []
    observed_classes = {}
    previous = arb(0)
    for index, zero in enumerate(acb.zeta_zeros(1, 384), 1):
        height = zero.imag
        assert height > previous
        previous = height
        address = signed_address(height, logarithms)
        observed = classes[address]
        observed_classes[index] = observed
        if observed is None:
            inactive_indices.append(index)
        else:
            first.setdefault(observed, index)
        if observed == last_class:
            witness_hits.append(index)
        if index == 383:
            assert set(multiplicities) - set(first) == {last_class}
        if index == 384:
            assert address == 3845 and observed == last_class
            assert arb("658.17561441860539") < height < arb("658.17561441860541")
    assert set(first) == set(multiplicities) and witness_hits == [384]
    active_indices = sorted(first.values())
    weighted = {i: 1 for i in active_indices}
    weighted[inactive_indices[0]] = 96
    uniform = {i: 1 for i in active_indices + inactive_indices[:96]}
    target_units = Counter({**dict.fromkeys(multiplicities, 1), None: 96})
    for design, expected_size in ((weighted, 33), (uniform, 128)):
        units = Counter()
        for index, weight in design.items():
            units[observed_classes[index]] += weight
        assert len(design) == expected_size and units == target_units
    print("Inactive zero indices among the first 384", len(inactive_indices))
    print("Weighted and equal-weight design sizes", len(weighted), len(uniform))
    print("First index for each of the 32 signed classes", sorted(first.values()))
    print("Separating ray and its positive prefix indices", witness, witness_hits)


if __name__ == "__main__":
    main()
