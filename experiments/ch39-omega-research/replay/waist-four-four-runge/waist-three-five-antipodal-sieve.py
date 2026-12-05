"""Use one signed sector to extend the coupled Jacobi sieve beyond 359 and 431."""

import json
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import ctx


ROOT = Path(__file__).resolve().parent
SECTORS = ((-1, 1, 1), (1, 1, 1), (1, 1, -1))
OLD_PERIOD = 1713600
NEW_PRIMES = (383, 419, 439, 463, 491)
EMPTY_ALL_POSITIVE = (((156, 250),), ((65, 162),), ((229, 395),), ((296, 108),), ((29, 63), (454, 385)))
PRIOR_EMPTY = {359: ((14, 14), (282, 14), (282, 345)),
               431: ((358, 61), (124, 61), (124, 370))}
WITNESSES_491 = ((1713721, 7), (6854509, 5), (-10281525, 6))
EXPECTED_COUNTS = ((2268870, 17735450250), (2268870, 17735450250), (2151990, 16574613210))


def torsion_points(model):
    add = run_path(str(ROOT/'waist-pinned-genus-one.py'))['add_rational']
    curve = model['CURVE']
    generator, shift = (Q(1395025), Q(468728400)), (Q(0), Q(0))
    unshifted = generator, add(generator, generator, curve), (generator[0], -generator[1])
    return (None, *unshifted, shift, *(add(point, shift, curve) for point in unshifted))


def membership_table(rows, index):
    for row in rows:
        mask = np.zeros(row['period'], dtype=bool)
        mask[row['allowed'][index]] = True
        yield mask


def passes_prior(sector, index, prior, coverage_71, labels):
    assert prior['old_modulus'] == 428400 and OLD_PERIOD == 4*prior['old_modulus']
    exponents = np.arange(int(index >= 4), OLD_PERIOD, 2, dtype=np.int64)
    for mask in membership_table(prior['projected_constraints'], index):
        exponents = exponents[mask[exponents % len(mask)]]
    for prime, label in ((71, None), (359, PRIOR_EMPTY[359][SECTORS.index(sector)]),
                         (431, PRIOR_EMPTY[431][SECTORS.index(sector)])):
        row = labels[prime][index]
        flags = [sector in coverage_71[value] if prime == 71 else value != label for value in row]
        exponents = exponents[np.array(flags)[exponents % len(flags)]]
    return exponents


def count_survivors(sector, prior, coverage_71, labels, empty):
    common_period = lcm(OLD_PERIOD, *(len(labels[p][0]) for p in NEW_PRIMES))
    assert common_period == 13446619200
    old_count, retained = 0, 0
    for index in range(8):
        exponents = passes_prior(sector, index, prior, coverage_71, labels)
        old_count += len(exponents)
        # Two different added primes constrain the same lift modulo 19. The
        # physical radius test makes those constraints disjoint by sector.
        surviving = np.full(len(exponents), common_period//OLD_PERIOD, dtype=np.int64)
        used_lift_moduli = set()
        for p, empty_labels in zip(NEW_PRIMES, empty, strict=True):
            row = labels[p][index]
            forbidden = [n for n, label in enumerate(row) if label in empty_labels and n % 2 == (index >= 4)]
            if not forbidden:
                continue
            shared = gcd(OLD_PERIOD, len(row))
            lift_modulus = len(row)//shared
            assert lift_modulus in (7, 19, 59) and lift_modulus not in used_lift_moduli
            used_lift_moduli.add(lift_modulus)
            for residue in {n % shared for n in forbidden}:
                removed_lifts = sum(n % shared == residue for n in forbidden)
                compatible = exponents % shared == residue
                assert 0 < removed_lifts < lift_modulus and np.all(surviving[compatible] % lift_modulus == 0)
                surviving[compatible] -= removed_lifts*(surviving[compatible]//lift_modulus)
        retained += int(surviving.sum())
    assert (old_count, retained) == EXPECTED_COUNTS[SECTORS.index(sector)]
    print(sector, 'original', old_count, 'new period', common_period, 'retained', retained,
          'removed', old_count*(common_period//OLD_PERIOD)-retained, flush=True)


def main():
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    full = run_path(str(ROOT/'waist-three-five-mordell-431-full.py'))
    signed = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    torsion = torsion_points(model)
    seed = full['SEED']
    for prime, witness in ((2, 19), (3, 23), (5, 79), (7, 43), (19, 433), (59, 457)):
        assert model['ensure_saturation'](prime, seed, torsion) == witness
    labels = {p: full['translate_labels'](model, p, torsion) for p in (71, 359, 431, *NEW_PRIMES)}
    original_scan = full['scan']
    coverage_71, _ = original_scan(model, signed, 71, full['marked_halves'](model, 71))
    # Run the archived enumeration with only the all-positive target sector.
    original_scan.__globals__['SECTORS'] = (SECTORS[1],)
    empty_by_prime = []
    for p, empty_representatives, group_order, seed_order in zip(
            NEW_PRIMES, EMPTY_ALL_POSITIVE, (360, 392, 456, 456, 472), (36, 98, 114, 38, 236), strict=True):
        marks = full['marked_halves'](model, p)
        assert len(marks) == group_order and len(labels[p][0]) == seed_order
        results, regular = original_scan(model, signed, p, marks, regularity=True)
        assert results == regular
        assert tuple(key for key, sectors in results.items() if SECTORS[1] not in sectors) == empty_representatives
        empty = tuple(zip(*(((-pow(t, -1, p) % p, r), (t, r), (t, -r % p))
                            for t, r in empty_representatives), strict=True))
        empty_by_prime.append(empty)
        for sector, missing_labels in zip(SECTORS, empty, strict=True):
            for missing in missing_labels:
                assert model['SCREEN']['screen'](model['ORDER'], model['MOUNTING'], 1, p,
                                                target_class=missing, target_signs=sector) == {missing: False}
                parameters = [(n, j) for j, row in enumerate(labels[p]) for n, value in enumerate(row) if value == missing]
                print(p, sector, 'empty', missing, 'half', marks[missing], 'exponent-torsion pairs', parameters, flush=True)
    prior = json.loads((ROOT/'waist-three-five-mordell-constraints.json').read_text())
    intervals = run_path(str(ROOT/'waist-three-five-mordell-431-progression.py'))
    prove_real = run_path(str(ROOT/'waist-three-five-mordell-359.py'))['real_witness']
    ctx.prec = 448
    for sector, empty, (exponent, index) in zip(SECTORS, zip(*empty_by_prime, strict=True), WITNESSES_491, strict=True):
        count_survivors(sector, prior[str(sector)], coverage_71, labels, empty)
        assert exponent % OLD_PERIOD in passes_prior(sector, index, prior[str(sector)], coverage_71, labels)
        assert labels[491][index][exponent % 236] in empty[-1]
        prove_real(model, intervals, exponent, torsion[index], sector)


if __name__ == '__main__':
    main()
