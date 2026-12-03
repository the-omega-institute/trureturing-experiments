# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Certify the all-ordinate supremum for independent fractional clock errors."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

gate = run_path(str(Path(__file__).with_name("zero-clock-orthogonal-support.py")))
critical_class = (-1, -1, -1, 1, -1, -1)


def verify_witness():
    ray = (1, -3, 2, -2)
    conjugate = (1, 3, -2, 2)
    multiply = gate["model"]["multiply"]
    dot = gate["model"]["dot"]
    hits = set()
    for left, right in product(gate["vertices"], repeat=2):
        rotated = multiply(multiply(conjugate, (0, *left)), ray)[1:]
        if dot(rotated, right) == -dot(ray, ray):
            hits.add(gate["simultaneous_sign_class"](left, right))
    assert hits == {critical_class}


def nearest_cut(height, clocks):
    """Return the first fractional sign-change distance and the nominal address."""
    address = 0
    cuts = []
    for period, bit, prime, harmonic in clocks:
        phase = height / period
        n = int(phase.floor().unique_fmpz())
        assert n < phase < n+1
        offset = phase - (n + arb(1)/2)
        assert offset < 0 or offset > 0
        positive = (offset < 0) == (n % 2 == 0)
        if not positive:
            address |= 1 << bit
        cuts.append((abs(offset)*period/height, bit, prime, harmonic, 2*n+1, offset > 0))
    cuts.sort(key=lambda item: float(item[0]))
    assert all(left[0] < right[0] for left, right in zip(cuts, cuts[1:]))
    return address, cuts[0]


def main():
    ctx.prec = 128
    verify_witness()
    primes = (2, 3, 5, 7, 11, 13)
    clocks = []
    for coordinate, prime in enumerate(primes):
        side, axis = divmod(coordinate, 3)
        for harmonic in (1, 2):
            bit = 6*side + 3*(harmonic-1) + axis
            period = arb.pi()/(harmonic*arb(prime).log())
            clocks.append((period, bit, prime, harmonic))
    classes = [gate["rotor_class"](a) for a in range(4096)]
    active = {label for label in classes if label is not None}
    assert len(active) == 32 and sum(label is not None for label in classes) == 1024
    for address, label in enumerate(classes):
        if label is not None:
            assert all(classes[address ^ (1 << bit)] is None for bit in range(12))

    critical_height = acb.zeta_zero(1036).imag
    rate = 1 - 4461*arb.pi()/(4*arb(11).log()*critical_height)
    assert arb("0.00007201492746583029") < rate < arb("0.00007201492746583030")
    cap = arb.pi()/(4*arb(13).log())
    assert arb("4251.95401504944") < cap/rate < arb("4251.95401504945")
    representatives = defaultdict(list)
    previous = arb(0)
    for start in range(1, 3801, 100):
        for index, zero in enumerate(acb.zeta_zeros(start, 100), start):
            height = zero.imag
            assert height > previous
            previous = height
            address, cut = nearest_cut(height, clocks)
            margin, bit, prime, harmonic, numerator, left = cut
            label = classes[address]
            if index == 1036:
                assert height.overlaps(critical_height)
                assert label == critical_class and address == 1518
                assert (bit, prime, harmonic, numerator, left) == (10, 11, 2, 4461, True)
                assert address & (1 << bit) and classes[address ^ (1 << bit)] is None
                assert margin.overlaps(rate)
                representatives[label].append(index)
            elif margin > rate:
                representatives[label].append(index)
            else:
                assert margin < rate
    assert previous > 4314 and previous*rate > cap
    assert representatives[critical_class] == [1036]
    assert all(representatives[label] for label in active)
    first = sorted(representatives[label][0] for label in active)
    assert len(first) == 32 and first[-1] == 1325
    assert len(representatives[None]) == 278 and representatives[None][95] == 166
    print("Supremum (independent fractional rate errors)", rate)
    print("Analytic height cutoff", cap/rate, "last audited ordinate", previous)
    print("First simultaneously sufficient prefix", first[-1])
    print("Active indices for all smaller radii", first)
    print("Strictly sign-stable inactive indices", len(representatives[None]))


if __name__ == "__main__":
    main()
