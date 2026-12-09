from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    history = run_path(str(Path(__file__).with_name(
        "orthogonal-native-history-record-replay.py"
    )))
one = history["one"]
action = history["action"]
dot = history["dot"]
catalogue = history["catalogue"]
pulse_coefficients = history["pulse_coefficients"]


def transform(vector, observer):
    swap, first_sign, second_sign = observer
    first, second = vector[2:]
    if swap:
        first, second = second, first
    return (*vector[:2], first_sign * first, second_sign * second)


def guarded_path(word):
    normal = one
    for address in word:
        left, right = catalogue[address]
        yield pulse_coefficients(normal, left, right)
        successor = action(left, right, normal)
        assert dot(normal, successor) == Fraction(1, 2)
        normal = successor
    assert normal == one


def main():
    signal = (1, 32, 1, 19, 32, 50, 1, 13, 7, 11)
    reference = (11, 41, 1, 19, 50, 32, 1, 13, 14, 1)
    observers = tuple(product((False, True), (-1, 1), (-1, 1)))
    trace_pairs = tuple(zip(guarded_path(signal), guarded_path(reference)))
    possible = []
    for signal_trace, reference_trace in trace_pairs:
        assert tuple(value[:2] for value in signal_trace) == tuple(
            value[:2] for value in reference_trace
        )
        transverse = [value[2:] for value in reference_trace]
        transverse = [(a, b) for a, b in transverse if a or b]
        assert transverse
        if all(a * d == b * c for (a, b), (c, d) in combinations(transverse, 2)):
            # For rank one, the second extension is the reflection in this line.
            # A coordinate line or a diagonal has a signed permutation reflection.
            a, b = transverse[0]
            assert not (a and b) or abs(a) == abs(b)
        matches = {
            observer for observer in observers
            if all(transform(ref, observer) == sig
                   for ref, sig in zip(reference_trace, signal_trace))
        }
        assert matches
        possible.append(matches)
    assert len(possible) == 10 and not set.intersection(*possible)
    for axes in permutations(range(1, 4)):
        for signs in product((-1, 1), repeat=3):
            assert any(
                (ref[0], *(sign * ref[axis] for sign, axis in zip(signs, axes))) != sig
                for signal_trace, reference_trace in trace_pairs
                for ref, sig in zip(reference_trace, signal_trace)
            )
    counts = {observer: 0 for observer in possible[0]}
    for matches in possible[1:]:
        counts = {observer: min(cost + (observer != previous)
                                for previous, cost in counts.items())
                  for observer in matches}
    assert min(counts.values()) == 5
    print("PASS: 48 global signed permutations excluded, and the axial observer needs five changes.")


if __name__ == "__main__":
    main()
