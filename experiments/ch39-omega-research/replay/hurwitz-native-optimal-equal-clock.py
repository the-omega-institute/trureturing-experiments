"""Exact shortest-clock certificate for the orthogonal third-stage spinors."""

from fractions import Fraction
from heapq import heappop, heappush
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "clock", Path(__file__).with_name("zero-pis-four-call-clock-lattice.py")
)
clock = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clock)

INITIAL = (2, 5, 3, 16)
TARGET = (-11, 8, 10, -3)
IDENTITY = clock.ONE, clock.ONE


def optimal_product(start, target):
    norm = clock.register.norm(start)
    palette = [(gate.address, Fraction(clock.dot(start, gate.numerator(start)), 4*norm))
               for gate in clock.GATES]
    palette = [(address, overlap) for address, overlap in palette if 0 < overlap < 1]
    best = {IDENTITY: Fraction(1)}
    queue = [(-Fraction(1), IDENTITY)]
    while queue:
        priority, state = heappop(queue)
        score = -priority
        if best[state] != score:
            continue
        left, right = state
        image = clock.multiply(clock.multiply(left, start), clock.conjugate(right))
        if image == target:
            return score
        for address, overlap in palette:
            child = clock.compose(state, clock.KEYS[address])
            candidate = score * overlap
            if candidate > best.get(child, 0):
                best[child] = candidate
                heappush(queue, (-candidate, child))
    raise ValueError("target outside the acute orbit")


def literal_word(root_word, prefix=IDENTITY):
    lookup = {key: address for address, key in clock.KEYS.items()}
    word = []
    for address in root_word:
        root = clock.KEYS[address]
        inverse = tuple(clock.conjugate(rotor) for rotor in prefix)
        word.append(lookup[clock.compose(clock.compose(prefix, root), inverse)])
        prefix = clock.compose(prefix, root)
    return word


def check_common_padding():
    from math import prod

    paths = ((3,), (385, 21, 22, 21, 385))
    prefixes = (IDENTITY, clock.KEYS[3])
    aggregate = Fraction(1)
    results = []
    for prefix, own, other in zip(prefixes, paths, reversed(paths), strict=True):
        left, right = prefix
        start = clock.multiply(clock.multiply(left, INITIAL), clock.conjugate(right))
        target, overlaps = clock.follow(
            [clock.GATES_BY_ADDRESS[a] for a in literal_word(own, prefix)], start
        )
        aggregate *= prod(overlaps)
        doubled = tuple(30030 // a for a in own for _ in range(2))
        returns = tuple(b for a in other for b in (a, 30030 // a))
        image, padded_overlaps = clock.follow(
            [clock.GATES_BY_ADDRESS[a] for a in literal_word(doubled + returns, prefix)],
            start,
        )
        assert image == target
        results.append(prod(padded_overlaps))
    assert results == [aggregate**2] * 2


def main():
    from math import prod

    optimum = Fraction(292628480, 466948881)
    assert optimal_product(INITIAL, TARGET) == optimum
    for root_word, endpoint in (((385, 21, 21, 78, 22), INITIAL),
                                ((385, 21, 22, 21, 385), TARGET)):
        word = literal_word(root_word)
        image, overlaps = clock.follow([clock.GATES_BY_ADDRESS[g] for g in word], INITIAL)
        assert image == endpoint and prod(overlaps) == optimum
        print(f"{word} gives {endpoint} with overlaps {list(map(str, overlaps))}.")
    print(f"The exact optimal common overlap product is {optimum}.")
    check_common_padding()
    print("Two distinct native starting frames retain their endpoints at one common clock.")


if __name__ == "__main__":
    main()
