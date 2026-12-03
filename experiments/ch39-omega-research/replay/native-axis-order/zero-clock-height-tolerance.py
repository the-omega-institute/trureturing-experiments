# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Certify the common height-error radius for exact Haar designs on the first 384 zeros."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("zero-clock-orthogonal-support.py")))
primes = (2, 3, 5, 7, 11, 13)
target_class = (-1, 1, -1, -1, -1, 1)


def class_boundaries(logarithms):
    cuts = []
    for coordinate, frequency in enumerate(logarithms):
        side, axis = divmod(coordinate, 3)
        for step in (0, 1):
            bit = 6*side + 3*step + axis
            divisor = 2*(1+step)*frequency
            index = 0
            while True:
                cut = (2*index+1)*arb.pi()/divisor
                if cut > 670:
                    break
                assert cut < 670
                cuts.append((cut, bit, coordinate, step, index))
                index += 1
    cuts.sort(key=lambda entry: float(entry[0]))
    assert all(left[0] < right[0] for left, right in zip(cuts, cuts[1:]))
    address = 0
    current = model["rotor_class"](address)
    transitions = []
    for cut, bit, coordinate, step, index in cuts:
        address ^= 1 << bit
        following = model["rotor_class"](address)
        if following != current:
            transitions.append((cut, current, following, (coordinate, step, index)))
        current = following
    return transitions


def main():
    ctx.prec = 120
    logarithms = [arb(p).log() for p in primes]
    transitions = class_boundaries(logarithms)
    margin = 749*arb.pi()/(4*logarithms[-1]) - acb.zeta_zero(96).imag
    assert arb("0.009502520866446397") < margin < arb("0.009502520866446399")
    groups = defaultdict(list)
    next_boundary = 0
    for index, zero in enumerate(acb.zeta_zeros(1, 384), 1):
        height = zero.imag
        while transitions[next_boundary][0] < height:
            next_boundary += 1
        assert 0 < next_boundary < len(transitions)
        before, after = transitions[next_boundary-1:next_boundary+1]
        assert before[0] < height < after[0] and before[2] == after[1]
        address = model["signed_address"](height, logarithms)
        label = model["rotor_class"](address)
        assert label == after[1]
        left, right = height - before[0], after[0] - height
        assert left < right or right < left
        stability = min(left, right)
        groups[label].append((index, stability))
        if index == 96:
            assert address == 429 and label == target_class
            assert right < left and after[2] is None
            assert after[3] == (5, 1, 374)
            assert address & (1 << 11) == 0 and model["rotor_class"](address ^ (1 << 11)) is None
    assert len(groups) == 33 and [index for index, _ in groups[target_class]] == [96]
    stable = {}
    for label, readings in groups.items():
        if label == target_class:
            continue
        stable[label] = [index for index, radius in readings if radius > margin]
    assert all(stable[label] for label in stable)
    assert len(stable[None]) >= 96
    chosen = [96] + [indices[0] for label, indices in stable.items() if label is not None]
    assert len(chosen) == 32
    print("Sharp common height-error supremum", margin)
    print("Stable inactive indices", len(stable[None]), "of", len(groups[None]))
    print("Optimizing active representatives", sorted(chosen))


if __name__ == "__main__":
    main()
