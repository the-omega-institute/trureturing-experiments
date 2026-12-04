"""Projective congruence exclusions for the two fixed long-first targets."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


INNER = run_path(str(Path(__file__).with_name("waist-three-six-fixed-inner-elimination.py")))
PRIMES = (19, 31, 43, 59, 71, 83)


def projective_rows(terms, degree, coordinate, prime):
    staged = [[0] * (degree + 1) for _ in range(degree + 1)]
    if coordinate == prime:
        powers = [int(power == degree) for power in range(degree + 1)]
    else:
        powers = [pow(coordinate, power, prime) for power in range(degree + 1)]
    for (a, b, c), coefficient in terms.items():
        staged[b][a] = (staged[b][a] + coefficient * powers[c]) % prime
    return [INNER["nmod_poly"](row, prime) for row in staged]


def covered_signs(reset, phase, prime):
    masks = []
    for c in range(prime + 1):
        first = projective_rows(reset, 8, c, prime)
        active = set()
        for signs, terms in phase.items():
            second = projective_rows(terms, 6, c, prime)
            if INNER["has_projective_common_root"](first, second, prime):
                active.add(signs)
        masks.append(active)
    return masks


def main():
    for target in (4, 6):
        _, reset, phase, _ = INNER["MODEL"]["equations"](target)
        primitive = INNER["primitive_integer_terms"]
        reset_terms = primitive(reset)
        phase_terms = {}
        for outer_first, outer_last, middle_first, third, fifth in product((-1, 1), repeat=5):
            signs = outer_first, outer_last, middle_first, 1, third, fifth
            phase_terms[signs] = primitive(phase(signs))
        sign_bits = {sign: 1 << index for index, sign in enumerate(phase_terms)}
        counts = Counter({sum(sign_bits.values()): 1})
        local = {}
        for prime in PRIMES:
            local[prime] = covered_signs(reset_terms, phase_terms, prime)
            masks = Counter(sum(sign_bits[sign] for sign in active) for active in local[prime])
            combined = Counter()
            for (first, first_count), (second, second_count) in product(counts.items(), masks.items()):
                combined[first & second] += first_count * second_count
            counts = combined
            if prime == 31:
                assert sum(counts.values()) == 640
                assert counts[0] == {4: 100, 6: 106}[target]
        assert sum(counts.values()) == 10_218_700_800
        assert counts[0] == {4: 2_071_056_556, 6: 2_894_705_648}[target]
        print(f"Target {target}: {counts[0]} of {sum(counts.values())} projective classes excluded.")
        if target == 6:
            assert len(local[19][0]) == 20 and not local[19][0] & local[31][30]
            print("Target 6 excludes c = 0 mod 19 and c = -1 mod 31.")


if __name__ == "__main__":
    main()
