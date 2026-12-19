"""Find and independently check exact axial factorizations over primes 5 and 13."""

from collections import deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import argparse
import gzip
import json


HERE = Path(__file__).resolve().parent
ONE = (1, 0, 0, 0)
AXES = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
AXIAL = (
    (1, -2, 0, 0), (1, 0, -2, 0), (1, 0, 0, -2),
    (3, -2, 0, 0), (3, 0, -2, 0), (3, 0, 0, -2),
)
TARGETS = {
    "commutator": (-7, 16, -16, 8),
    "alternating": (1, 2, 2, 4),
}


def multiply(left, right):
    w, x, y, z = left
    a, b, c, d = right
    return (
        w*a - x*b - y*c - z*d,
        w*b + x*a + y*d - z*c,
        w*c - x*d + y*a + z*b,
        w*d + x*c - y*b + z*a,
    )


def conjugate(state):
    return state[0], *(-entry for entry in state[1:])


def reduce_state(state, modulus):
    return tuple(
        entry.numerator * pow(entry.denominator, -1, modulus) % modulus
        for entry in state
    )


def canonical(value):
    divisor = gcd(*value)
    if next(entry for entry in value if entry) < 0:
        divisor = -divisor
    return tuple(entry // divisor for entry in value)


def quaternion_power(value, exponent):
    if exponent < 0:
        value = conjugate(value)
    result = ONE
    for _ in range(abs(exponent)):
        result = canonical(multiply(result, value))
    return result


def norm_representatives(prime):
    bound = isqrt(prime)
    even = range(-bound + (bound % 2), bound + 1, 2)
    return [
        q for q in product(range(1, bound + 1, 2), even, even, even)
        if sum(entry**2 for entry in q) == prime and q < conjugate(q)
    ]


def verify(certificate):
    generators = [quaternion_power(value, 2) for value in AXIAL]
    for name, factors in certificate.items():
        result = ONE
        for index, exponent in factors:
            assert 0 <= index < len(generators) and exponent
            result = canonical(multiply(result, quaternion_power(generators[index], exponent)))
        assert result == quaternion_power(TARGETS[name], 6), name
        length = sum(abs(exponent) for _, exponent in factors)
        print(f"{name}: exact projective equality with {length} rational axial factors")


def build_coset_table():
    from sympy.combinatorics.coset_table import modified_coset_enumeration_r
    from sympy.combinatorics.free_groups import free_group
    from types import SimpleNamespace

    five, thirteen = norm_representatives(5), norm_representatives(13)
    names = ",".join(f"x{index}" for index in range(len(five) + len(thirteen)))
    free, *letters = free_group(names)
    quaternion_letters = {}
    for value, letter in zip([*five, *thirteen], letters):
        quaternion_letters[value] = letter
        quaternion_letters[conjugate(value)] = letter**-1
    first = {q: word for q, word in quaternion_letters.items() if sum(x*x for x in q) == 5}
    second = {q: word for q, word in quaternion_letters.items() if sum(x*x for x in q) == 13}
    reordered = {
        canonical(multiply(y, x)): fy * fx
        for y, fy in second.items() for x, fx in first.items()
    }
    assert len(reordered) == len(first) * len(second) == 84
    relators = [
        fx * fy * reordered[canonical(multiply(x, y))]**-1
        for x, fx in first.items() for y, fy in second.items()
    ]
    squares = [quaternion_letters[q]**2 for q in AXIAL]
    presentation = SimpleNamespace(generators=free.generators, relators=relators)
    table = modified_coset_enumeration_r(presentation, squares, max_cosets=5000)
    assert table.is_complete() and len(table.omega) == 672
    return table, first


def find_factorizations(table, first):
    a, b = first[(1, 2, 0, 0)], first[(1, 0, 2, 0)]
    words = {
        "commutator": (a * b * a**-1 * b**-1)**6,
        "alternating": (a * b)**6,
    }
    certificate = {}
    symbols = {word.array_form[0][0]: index for index, word in enumerate(table._grp.generators)}
    for name, target in words.items():
        state = 0
        factorization = table._grp.identity
        for index in range(len(target)):
            column = table.A_dict[target[index]]
            factorization *= table.P[state][column]
            state = table.table[state][column]
        assert state == 0
        certificate[name] = [(symbols[symbol], exponent) for symbol, exponent in factorization.array_form]
    return certificate


def cover_certificate(table, first):
    five = AXIAL[:3]
    root = 0
    representatives = {root: (0, "", table._grp.identity)}
    pending = deque([root])
    while pending:
        state = pending.popleft()
        _, path, correction = representatives[state]
        for index, value in enumerate(five):
            for exponent in (1, -1):
                column = table.A_dict[first[value]**exponent]
                target = table.table[state][column]
                if target in representatives:
                    continue
                letter = chr(ord("a" if exponent == 1 else "A") + index)
                representatives[target] = (
                    len(representatives), path + letter, correction * table.P[state][column]
                )
                pending.append(target)
    assert len(representatives) == 336
    symbols = {word.array_form[0][0]: index for index, word in enumerate(table._grp.generators)}

    def encode(word):
        pieces = []
        for symbol, exponent in word.array_form:
            base = ord("a" if exponent > 0 else "A")
            pieces.append(chr(base + symbols[symbol]) * abs(exponent))
        return "".join(pieces)

    rows = []
    for state, (_, path, correction) in representatives.items():
        edges = []
        for value in five:
            column = table.A_dict[first[value]]
            target = table.table[state][column]
            index, _, target_correction = representatives[target]
            support_word = correction * table.P[state][column] * target_correction**-1
            edges.append([index, encode(support_word)])
        rows.append([path, edges])
    return rows


def verify_cover(rows):
    def alphabet(values):
        return {
            chr(base + index): signed
            for index, value in enumerate(values)
            for base, signed in ((ord("a"), value), (ord("A"), conjugate(value)))
        }

    five_alphabet = alphabet(AXIAL[:3])
    square_alphabet = alphabet([quaternion_power(value, 2) for value in AXIAL])

    def evaluate(word, letters):
        result = ONE
        for letter in word:
            result = canonical(multiply(result, letters[letter]))
        return result

    @lru_cache(maxsize=4096)
    def chunk_product(chunk):
        return evaluate(chunk, square_alphabet)

    def square_product(word):
        result = ONE
        for start in range(0, len(word), 48):
            result = canonical(multiply(result, chunk_product(word[start:start + 48])))
        return result

    paths, edges = zip(*rows)
    representatives = [evaluate(path, five_alphabet) for path in paths]
    assert paths[0] == "" and len(rows) == 336
    assert sum(len(path) % 2 == 0 for path in paths) == 168
    for letter in range(3):
        assert {row[letter][0] for row in edges} == set(range(len(rows)))
    for index, row in enumerate(edges):
        assert len(row) == 3
        for letter, (target, square_word) in enumerate(row):
            assert (len(paths[index]) - len(paths[target])) % 2 == 1
            left = canonical(multiply(representatives[index], AXIAL[letter]))
            right = canonical(multiply(square_product(square_word), representatives[target]))
            assert left == right, (index, letter)
    print("All 1,008 exact norm-five transitions verified, with 168 even coset representatives.")


def verify_third_prime_identity():
    circles = [
        (Fraction(3, 5), *(Fraction(4 * entry, 5) for entry in axis[1:]))
        for axis in AXES
    ]
    i_turn, j_turn, k_turn = circles
    g = Fraction(-15, 17), Fraction(8, 17), 0, 0
    product = ONE
    for factor in (
        g, conjugate(j_turn), conjugate(i_turn), conjugate(k_turn),
        g, k_turn, conjugate(i_turn), conjugate(j_turn), g,
    ):
        product = multiply(product, factor)
    assert product == tuple(Fraction(entry, 15625) for entry in (7401, 13760, 168, 0))
    assert reduce_state(product, 3) == (0, 2, 0, 0)
    assert reduce_state(product, 8) == ONE and reduce_state(product, 7) == (2, 5, 0, 0)
    reduced_i, reduced_j = [reduce_state(turn, 41) for turn in (i_turn, j_turn)]
    mixed = reduce_state(multiply(reduced_i, reduced_j), 41)
    assert reduced_i == (17, 9, 0, 0) and mixed == (2, 30, 30, 40)
    for state, exponent, sign in ((reduced_i, 5, 1), (mixed, 7, 40)):
        power = ONE
        for _ in range(exponent):
            power = reduce_state(multiply(power, state), 41)
        assert power == (sign, 0, 0, 0)
    print("Exact 5/17 identity, modulo-eight and modulo-seven labels, and the orders at 41 verified.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--generate", action="store_true")
    parser.add_argument("--generate-cover", action="store_true")
    parser.add_argument("--verify-cover", action="store_true")
    args = parser.parse_args()
    path = HERE / "native-hopf-mixed-prime-factorization.json"
    cover_path = HERE / "native-hopf-five-thirteen-cover.json.gz"
    if args.generate or args.generate_cover:
        table, first = build_coset_table()
    if args.generate:
        certificate = find_factorizations(table, first)
        verify(certificate)
        path.write_text(json.dumps(certificate, separators=(",", ":")) + "\n")
    if args.generate_cover:
        cover = cover_certificate(table, first)
        verify_cover(cover)
        verify_third_prime_identity()
        with gzip.open(cover_path, "wt", encoding="utf-8") as output:
            json.dump(cover, output, separators=(",", ":"))
    if args.verify_cover:
        with gzip.open(cover_path, "rt", encoding="utf-8") as source:
            verify_cover(json.load(source))
        verify_third_prime_identity()
    if not (args.generate or args.generate_cover or args.verify_cover):
        verify(json.loads(path.read_text()))


if __name__ == "__main__":
    main()
