#!/usr/bin/env python3
"""Combine branchwise first-control offset exclusions at distinct primes."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

from flint import nmod_poly


def reciprocal(value, prime):
    if value in (0, prime):
        return prime - value
    return -pow(value, -1, prime) % prime


def largest_masks(sets):
    retained = []
    for mask in sorted(sets, key=lambda value: (-value.bit_count(), value)):
        if not any(mask & other == mask for other in retained):
            retained.append(mask)
    return retained


def find_cover(excluded, target):
    histories = {0: ()}
    for prime, masks in excluded.items():
        expanded = dict(histories)
        for residue, excluded_here in enumerate(masks):
            for prior, chosen in histories.items():
                mask = prior | (excluded_here & target)
                if mask == prior:
                    continue
                candidate = (*chosen, (prime, residue))
                if mask not in expanded or len(candidate) < len(expanded[mask]):
                    expanded[mask] = candidate
        if target in expanded:
            return expanded[target]
        # For finding a cover, a superset of an exclusion mask is at least as useful.
        histories = {mask: expanded[mask] for mask in largest_masks(expanded)}
    return None


def chinese_remainder(chosen):
    value, modulus = 0, 1
    for prime, residue in chosen:
        value += modulus * ((residue - value) * pow(modulus, -1, prime) % prime)
        modulus *= prime
    assert all(value % prime == residue for prime, residue in chosen)
    return value, modulus


def transport_fibre(data, left, right, prime):
    (dt, ds, dw), terms = data
    a, b = left
    x, y = right
    lt = [pow(a, i, prime) * pow(b, dt - i, prime) % prime for i in range(dt + 1)]
    rt = [pow(x, j, prime) * pow(y, ds - j, prime) % prime for j in range(ds + 1)]
    coefficients = [0] * (dw + 1)
    for (i, j, k), value in terms.items():
        coefficients[k] += int(value) * lt[i] * rt[j]
    return dw, nmod_poly(coefficients, prime)


def graph_has_root(reset, phase, tests, offset, prime):
    squares = {x * x % prime for x in range(prime)}
    for a, b in [*((t, 1) for t in range(prime)), (1, 0)]:
        left, right = (a, b), (a + offset * b, b - offset * a)
        df, f = transport_fibre(reset, left, right, prime)
        dh, h = transport_fibre(phase, left, right, prime)
        roots = [prime] if f.degree() < df and h.degree() < dh else []
        if f or h:
            roots.extend(int(value) for value, _ in f.gcd(h).roots())
        else:
            roots.extend(range(prime))
        if not roots:
            continue
        fibres = [(square, *transport_fibre(data, left, right, prime)) for square, data in tests]
        for tau in roots:
            for square, degree, fibre in fibres:
                v = int(fibre[degree] if tau == prime else fibre(tau))
                if (square and v not in squares) or (not square and v != 0):
                    break
            else:
                return True
    return False


def verify_witness(geometry, finiteness, offset):
    from collections import Counter

    witness = ((31, 1), (59, 17), (67, 5), (71, 3), (79, 27), (83, 14), (103, 2))
    counts = Counter()
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for ring, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            f, h = [offset["integral_data"](equation) for equation in (reset, phase)]
            for prime, residue in witness:
                tests = ()
                if prime >= 59:
                    try:
                        tests = offset["certified_tests"](geometry, prime, ring, order, mounting, f, h, signs, index)
                    except (AssertionError, ValueError):
                        pass
                if not any(graph_has_root(f, h, tests, chart, prime)
                           for chart in (residue, reciprocal(residue, prime))):
                    counts[prime] += 1
                    print(order, mounting, signs, index, prime, residue, bool(tests), flush=True)
                    break
            else:
                raise AssertionError((order, mounting, signs, index))
    assert sum(counts.values()) == 32
    assert chinese_remainder(witness) == (345133139233, 5876101180163)
    print("verified", dict(sorted(counts.items())), chinese_remainder(witness), flush=True)


def main():
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    offset = run_path(str(root / "waist-four-four-offset-residues.py"))
    if sys.argv[1:] == ["--verify"]:
        verify_witness(geometry, finiteness, offset)
        return
    extra_primes = tuple(map(int, sys.argv[1:]))
    assert all(prime % 4 == 3 and prime > 59 for prime in extra_primes)
    primes = (3, 7, 11, 19, 23, 31, 43, 47, 59, *extra_primes)
    assert len(set(primes)) == len(primes)
    excluded = {prime: [0] * prime for prime in primes}
    strong_checks = defaultdict(int)
    mountings = defaultdict(int)
    rows = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for ring, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            f, h = (offset["integral_data"](equation) for equation in (reset, phase))
            bit = 1 << rows
            mountings[order, mounting] |= bit
            for prime in primes:
                tests = ()
                if prime >= 59:
                    try:
                        tests = offset["certified_tests"](geometry, prime, ring, order, mounting, f, h, signs, index)
                    except (ValueError, AssertionError):
                        if prime == 59:
                            raise
                    else:
                        strong_checks[prime] += 1
                image = offset["allowed_offsets"](f, h, prime, tests)
                for residue in range(prime):
                    if residue not in image and reciprocal(residue, prime) not in image:
                        excluded[prime][residue] |= bit
            rows += 1
            print("checked", rows, order, mounting, signs, index, flush=True)
    assert rows == 32
    for prime, masks in excluded.items():
        print("residue masks", prime, len(set(masks)), max(mask.bit_count() for mask in masks), flush=True)
    print("marked checks", dict(sorted(strong_checks.items())), flush=True)
    for chart, target in (*mountings.items(), ("all", (1 << rows) - 1)):
        chosen = find_cover(excluded, target)
        value = chinese_remainder(chosen) if chosen else None
        print(chart, chosen, value, flush=True)


if __name__ == "__main__":
    main()
