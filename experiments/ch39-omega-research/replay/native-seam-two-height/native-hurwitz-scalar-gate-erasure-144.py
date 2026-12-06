"""Exact three-family margin-table test for one-erasure fixed scalar probes."""

from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


def geometry(gates, erasure):
    rays = gates['native_core']()
    readings = gates['signatures'](rays, tuple(product(rays, repeat=2)))
    grade = [i for i, value in enumerate(readings[0, 0]) if value != 1]
    cosets = [set(range(4)), {4, 7, 9, 10}, {5, 6, 8, 11}]
    families = [[i for i in grade if i//12 in c] for c in cosets]
    assert list(map(len, families)) == [16, 16, 16]
    tests = {q: tuple(frozenset(i for i in family if row[i] == 4) for family in families)
             for q, row in readings.items() if all(row[i] != 1 for i in grade)}
    assert len(tests) == 48
    parts = erasure['build_pencils']({q: sets[:2] for q, sets in tests.items()})
    pencils = [(*part, tuple(sorted({c for a, b, c in tests.values() if a in part[0]},
                                    key=lambda v: tuple(sorted(v))))) for part in parts]
    assert all(len(pencil[2]) == 4 for pencil in pencils)
    labels = [erasure['labels_for'](pencils, index, family)
              for index, family in enumerate(families)]
    coordinates = {}
    latin = [[[-1]*4 for _ in range(4)] for _ in range(3)]
    queries = {}
    for query, sets in tests.items():
        k = next(k for k, pencil in enumerate(pencils) if sets[0] in pencil[0])
        a, b, c = (pencils[k][i].index(answer) for i, answer in enumerate(sets))
        coordinates[query] = 4*k+a
        assert latin[k][a][b] == -1
        latin[k][a][b] = c
        queries[k, a, b] = query
    assert all(sorted(row) == [0, 1, 2, 3] for table in latin for row in table)
    assert all(sorted(column) == [0, 1, 2, 3] for table in latin for column in zip(*table))

    def left_inverse_action(a, b):
        product_q = gates['multiply'](gates['conjugate'](rays[a]), rays[b])
        index = next(i for i, ray in enumerate(rays)
                     if product_q in (tuple(2*x for x in ray), tuple(-2*x for x in ray)))
        return index

    permutations = set()
    for p0, r0 in tests:
        perm = [None]*12
        for p, r in tests:
            j = coordinates[p, r]
            image = coordinates[left_inverse_action(p0, p), left_inverse_action(r0, r)]
            assert perm[j] in (None, image)
            perm[j] = image
        assert sorted(perm) == list(range(12))
        permutations.add(tuple(perm.index(i) for i in range(12)))
    return labels, latin, queries, permutations, readings


def canonical(profile, permutations):
    flat = tuple(value for pencil in profile for value in pencil)
    return all(flat <= tuple(flat[i] for i in permutation) for permutation in permutations)


def search(labels, latin, profiles, permutations, matrices):
    counts = [0, 0, 0]
    third = {k: set(v) for k, v in profiles[2].items()}
    all_pairs = tuple(combinations(range(48), 2))
    for totals, left_group in profiles[0].items():
        if totals not in third:
            continue
        left_representatives = [profile for profile in left_group if canonical(profile, permutations)]
        for left, right in product(left_representatives, profiles[1].get(totals, ())):
            bounds = sorted(
                ((sum(left[k][a[k]]+right[k][b[k]] for k in range(3))-2)//2, a, b)
                for a, b in product(*labels[:2])
            )
            for m0, m1, m2 in product(*(matrices(a, b) for a, b in zip(left, right, strict=True))):
                counts[0] += 1
                if any(m0[a[0]][b[0]]+m1[a[1]][b[1]]+m2[a[2]][b[2]] > lim
                       for lim, a, b in bounds):
                    continue
                counts[1] += 1
                tables = m0, m1, m2
                third_weights = []
                for table, assignment in zip(tables, latin, strict=True):
                    weights = [0]*4
                    for a, b in product(range(4), repeat=2):
                        weights[assignment[a][b]] += table[a][b]
                    third_weights.append(tuple(weights))
                if tuple(third_weights) not in third[totals]:
                    continue
                counts[2] += 1
                cells = [(k,a,b,latin[k][a][b]) for k in range(3)
                         for a,b in product(range(4), repeat=2) for _ in range(tables[k][a][b])]
                strings = [
                    sum(1 << j for j, cell in enumerate(cells) if point[cell[0]] == cell[i+1])
                    for i, family in enumerate(labels) for point in family
                ]
                if all((strings[a]^strings[b]).bit_count() >= 2 for a, b in all_pairs):
                    return cells, counts
    return None, counts


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('budget', type=int, choices=(10, 11))
    budget = parser.parse_args().budget
    root = Path(__file__).resolve().parent
    gates = run_path(str(root/'native-hurwitz-scalar-gate-budget.py'))
    erasure = run_path(str(root/'native-hurwitz-scalar-gate-erasure.py'))
    labels, latin, queries, permutations, readings = geometry(gates, erasure)
    marginal = erasure['feasible_marginals']
    marginal.__globals__['BUDGET'] = budget
    profiles = list(map(marginal, labels))
    print('Marginal profiles', [sum(map(len, family.values())) for family in profiles], flush=True)
    print('Permutations', len(permutations), flush=True)
    cells, counts = search(labels, latin, profiles, permutations, erasure['matrices'])
    print('Tables', counts, flush=True)
    if cells is None:
        print(f'EXCLUDED budget {budget} in a shift of 48', flush=True)
    else:
        print([queries[k,a,b] for k,a,b,_ in cells], flush=True)


if __name__ == '__main__':
    main()
