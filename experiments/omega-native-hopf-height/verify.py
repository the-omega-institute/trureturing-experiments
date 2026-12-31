"""Replay the fixed native table and certify Pell-controlled Hopf errors."""
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import islice, product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
import sys


@dataclass(frozen=True)
class Row:
    source: int
    target: int
    letter: int


@dataclass(frozen=True)
class Cycle:
    word: tuple
    rows: tuple


def conjugate(q):
    return (q[0], *(-entry for entry in q[1:]))


def multiply_scale(q, factor):
    return tuple(factor * entry for entry in q)


def norm_squared(q):
    return sum(entry**2 for entry in q)


def make_table(native, words):
    multiply = native["multiply"]
    letters = native["LETTERS"]
    signs = tuple(sigma for sigma in native["SIGNS"] if sigma[0] * sigma[1] * sigma[2] == 1)
    count = len(signs) * sum(map(len, words))
    tags = tuple(islice((q for q in native["tags"]() if q % 3 == 2), count))
    assert len(tags) == len(set(tags)) == count == 2840
    assert all(q > 2 and all(q % k for k in range(2, isqrt(q) + 1)) for q in tags)
    remaining = iter(tags)
    families = {}
    table = []
    for sigma in signs:
        x0 = (0, 0, 1, 0)
        y0 = (0, 0, 0, sigma[0])
        right = (Q(1, 2), *(Q(k, 2) for k in sigma))
        left = multiply(multiply(y0, right), conjugate(x0))
        assert left[0] == Q(1, 2)
        alpha = tuple(int(2 * entry) for entry in left[1:])
        assert alpha in native["SIGNS"]
        forward = letters.index(native["gate"](alpha, sigma))
        reverse = letters.index(native["gate"](
            tuple(-entry for entry in alpha), tuple(-entry for entry in sigma)
        ))
        moves = {(0, 0): 0, (1, 1): 0, (0, 1): forward, (1, 0): reverse}
        cycles = []
        for word in words:
            phase_tags = [next(remaining) for _ in word]
            cycle = tuple(
                Row(phase_tags[t], phase_tags[(t + 1) % len(word)],
                    moves[bit, word[(t + 1) % len(word)]])
                for t, bit in enumerate(word)
            )
            cycles.append(Cycle(tuple(word), cycle))
            table.extend(cycle)
        families[sigma] = ((x0, y0), tuple(cycles))
    assert next(remaining, None) is None and len(table) == 2840
    return tuple(table), families


def replay_launch(native, table, family, sigma, a, b):
    assert gcd(a, b) == 1
    z = (a, *(b * entry for entry in sigma))
    payloads = tuple(native["multiply"](point, z) for point in family[0])
    norm = a * a + 3 * b * b
    assert all(norm_squared(payload) == norm for payload in payloads)
    assert all(gcd(row.source, 4 * norm) == 1 for row in table)
    assert sum(u * v for u, v in zip(*payloads, strict=True)) == 0

    matrices = {
        index: tuple(tuple(int(2 * entry) for entry in line) for line in native["LETTERS"][index])
        for index in {row.letter for row in table}
    }
    images = tuple(
        {index: native["apply"](matrix, payload) for index, matrix in matrices.items()}
        for payload in payloads
    )
    divisors = tuple({index: gcd(*image) for index, image in data.items()} for data in images)
    assert all(norm_squared(image) == 4 * norm for data in images for image in data.values())
    assert all(norm_squared(native["apply"](matrix, (1, 0, 0, 0))) == 4
               for matrix in matrices.values())

    checked = 0
    states = set()
    for cycle in family[1]:
        for phase, (bit, intended) in enumerate(zip(cycle.word, cycle.rows, strict=True)):
            state = multiply_scale(payloads[bit], intended.source)
            assert state not in states
            states.add(state)
            next_bit = cycle.word[(phase + 1) % len(cycle.word)]
            next_row = cycle.rows[(phase + 1) % len(cycle.rows)]
            assert intended.target == next_row.source
            assert images[bit][intended.letter] == multiply_scale(payloads[next_bit], 2)
            passing = [
                row for row in table
                if divisors[bit][row.letter] * intended.source * row.target % (2 * row.source) == 0
            ]
            assert passing == [intended]
            checked += len(table)
    assert len(states) == 710
    return payloads, checked


def verify_pell(native, table, family):
    interval = native["I"]
    scale = 10**18
    sqrt_floor = isqrt(2 * scale * scale)
    sqrt_two = interval(Q(sqrt_floor, scale), Q(sqrt_floor + 1, scale))
    p, q = 1, 1
    checked = 0
    sigma = (1, -1, -1)
    excesses = []
    for m in range(1, 9):
        assert p * p - 2 * q * q == (-1)**m
        a, b = q, 3 * q + 2 * p
        divisor = gcd(a, b)
        a, b = a // divisor, b // divisor
        norm = a * a + 3 * b * b
        if m in (1, 4, 8):
            (x, y), pairs = replay_launch(native, table, family, sigma, a, b)
            checked += pairs
            w = (0, b * b - a * a, 2 * b * (b - a), 2 * b * (b + a))
            assert native["multiply"](conjugate(x), y) == w
            assert norm_squared(w) == norm * norm

            projection = Q(w[1], norm)**2
            assert projection < Q(1, 2)
            weight = 1 / (2 * (1 - projection))
            assert (1 - weight) + weight * projection == Q(1, 2)
            normal_numerator = interval(Q(w[3], norm)) - sqrt_two * Q(w[2], norm)
            excess = 2 * weight * normal_numerator * normal_numerator / 3
            assert 0 < excess.lo <= excess.hi
            assert excess.hi * q**4 < 1
            excesses.append(excess)
            print(f"Pell {m}: q={q}, relative e-excess in "
                  f"[{float(excess.lo):.10g}, {float(excess.hi):.10g}].")
        assert p <= 2 * q
        p, q = p + 2 * q, p + q
    assert all(left.lo > right.hi for left, right in zip(excesses, excesses[1:]))
    return checked


def replay(joint, kernel):
    expected_hashes = {
        joint: "989dfdcbd7411d0b632044ceab2f1772696c1c06f9f8fbbd668ff7f39c9a5a1a",
        joint.with_name("hopf24-masks.json"):
            "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2",
        kernel: "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c",
    }
    for path, expected in expected_hashes.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path

    sys.argv = [str(joint), str(kernel)]
    earlier = run_path(str(joint))
    native, words = earlier["K"], earlier["words"]
    assert len(words) == 23 and sum(map(len, words)) == 710
    assert all(2 <= len(word) <= 41 and set(word) == {0, 1} for word in words)
    assert min(weight.lo for weight in earlier["weights"]) > 0
    assert Q(6, 5) * earlier["mass"] < Q(9, 10)
    for lag, row in enumerate(earlier["matrix"], 1):
        assert row == [
            Q(6, 5) * Q(sum(bit != word[(t + lag) % len(word)]
                            for t, bit in enumerate(word)), len(word))
            for word in words
        ]

    table, families = make_table(native, words)
    checked = 0
    for sigma, family in families.items():
        _, checks = replay_launch(native, table, family, sigma, 1, 0)
        checked += checks
    checked += verify_pell(native, table, families[(1, -1, -1)])
    print(f"Fixed table: {len(table) + 1:,} rows including the hold; "
          f"{checked:,} addressed state–row checks over the base and Pell launches.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Use python3 -I -B verify.py JOINT_VERIFIER KERNEL")
    replay(*(Path(value).resolve() for value in sys.argv[1:]))
