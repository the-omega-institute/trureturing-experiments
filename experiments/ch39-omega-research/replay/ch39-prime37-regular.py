"""Exact shell norm parity, finite-field rank, and Eisenstein lifts."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from runpy import run_path

Q = 37
CHORD = 804
SOURCES = {
    "ch39-shell-clock-holonomy.py": {
        "commit": "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "sha256": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    },
    "ch39-grounded-shell-prime-transitions.json": {
        "commit": "0f66ffb57accee8b1a209ce261d3259de86f0de1",
        "sha256": "0792cff1ab0e43f7cadf20401b8e14059aea1e715f9b72ce667ccb4885c3d126",
    },
}
ROOTS = ((1, 0), (0, 1), (-1, -1))  # 1, omega, omega^2 in the basis (1, omega).


def factor(n):
    assert n > 0
    factors = {}
    divisor = 2
    while divisor * divisor <= n:
        while n % divisor == 0:
            factors[divisor] = factors.get(divisor, 0) + 1
            n //= divisor
        divisor += 1
    if n > 1:
        factors[n] = 1
    return factors


def check_norms(sites, edges, residues):
    norm_rows = Counter()
    odd_support = {}
    chord_edges = set()
    ideal_edges = {root: set() for root in residues}
    for (i, j), (_, _, (u, v)) in edges.items():
        length = sum((a - b)**2 for a, b in zip(sites[i], sites[j]))
        assert gcd(u, v) == 1 and edges[j, i][2] == (u, -v)
        if length == CHORD:
            chord_edges.add((i, j))
        # i sqrt(3) = 1 + 2 omega.
        for root in residues:
            if (u + (1 + 2 * root) * v) % Q == 0:
                ideal_edges[root].add((i, j))
        if i < j:
            norm = u*u + 3*v*v
            norm_rows[length, norm] += 1
            for prime, exponent in factor(norm).items():
                support = odd_support.setdefault(prime, set())
                if exponent % 2:
                    support.add((i, j))
    assert len(chord_edges) == 12
    matches = [prime for prime, support in odd_support.items()
               if support == {(i, j) for i, j in chord_edges if i < j}]
    assert matches == [Q]
    assert ideal_edges[residues[0]] == {(j, i) for i, j in ideal_edges[residues[1]]}
    assert ideal_edges[residues[0]].isdisjoint(ideal_edges[residues[1]])
    assert set.union(*ideal_edges.values()) == chord_edges
    assert {sum(i < j for i, j in support) for support in ideal_edges.values()} == {3}
    assert {norm: count for (length, norm), count in norm_rows.items() if length == CHORD} == {4773: 6}
    return {
        "norms_by_chord": [
            [length, norm, count, factor(norm)] for (length, norm), count in sorted(norm_rows.items())
        ],
        "prime_odd_edge_counts": {prime: len(es) for prime, es in sorted(odd_support.items())},
        "unique_prime": matches[0],
        "ideal_zero_directed_edges_by_omega_residue": {
            r: sorted(ideal_edges[r]) for r in residues
        },
    }


def rank_mod(vectors):
    pivots = {}
    for vector in vectors:
        row = [x % Q for x in vector]
        for i, pivot_row in pivots.items():
            if row[i]:
                multiple = row[i]
                row = [(x - multiple*y) % Q for x, y in zip(row, pivot_row)]
        first = next((i for i, x in enumerate(row) if x), None)
        if first is not None:
            inverse = pow(row[first], -1, Q)
            pivots[first] = [x*inverse % Q for x in row]
    return len(pivots)


def shifted(eigenvalue, operator, vector):
    return tuple(a - eigenvalue*b for a, b in zip(operator(vector), vector))


def polynomial_action(operator, coefficients, vector):
    """Apply a polynomial with ascending coefficients using Horner's rule."""
    value = (0,) * len(vector)
    for coefficient in reversed(coefficients):
        value = tuple(a + coefficient*b for a, b in zip(operator(value), vector))
    return value


def eisenstein_product(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c - b*d


def check_representation(sites, edges, pole, active, residues):
    interior = [i for i in range(len(sites)) if sites[i] != pole]
    n = len(interior)
    assert n == 18
    index = {i: k for k, i in enumerate(interior)}
    degrees = Counter(i for i, _ in edges)
    adjacency = tuple(tuple(index[j] for j in interior if (i, j) in edges) for i in interior)
    inverse = tuple(index[sites.index((sites[i][2], sites[i][0], sites[i][1]))] for i in interior)

    def laplacian(vector):
        return tuple(degrees[i]*x - sum(vector[j] for j in neighbors)
                     for i, x, neighbors in zip(interior, vector, adjacency))

    def rotate(vector):
        # R e_(x,y,z) = e_(y,z,x).
        return tuple(vector[i] for i in inverse)

    def difference(vector):
        power = tuple(x % Q for x in vector)
        for _ in range((Q - 1) // 3):
            power = tuple(x % Q for x in laplacian(power))
        return tuple((a - b) % Q for a, b in zip(rotate(vector), power))

    basis = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    assert all(rotate(rotate(rotate(e))) == e and
               rotate(laplacian(e)) == laplacian(rotate(e)) for e in basis)
    exponent = (Q - 1) // 3
    cubic = {p: pow(p, exponent, Q) for p in active}
    assert cubic == {11: 1, 17: 26, 19: 10}

    # f_p(t) = f(t)/(t-p), using the square-free shell polynomial from the source.
    fixed_factors = ((-1, 1), (191, -28, 1), (-2201, 537, -41, 1))
    active_columns = []
    spectrum = Counter()
    seeds = {}
    for p in active:
        factors = (*fixed_factors, *((-other, 1) for other in active if p != other))
        scalar = 1
        columns = basis
        for coefficients in factors:
            scalar *= sum(c*p**i for i, c in enumerate(coefficients))
            columns = [polynomial_action(laplacian, coefficients, col) for col in columns]
        assert scalar % Q and all(not any(shifted(p, laplacian, col)) for col in columns)
        assert sum(col[i] for i, col in enumerate(columns)) == 3*scalar
        assert rank_mod(columns) == 3
        assert rank_mod([shifted(p, laplacian, e) for e in basis]) == n - 3
        active_columns.extend(columns)

        for eigen in (1, *residues):
            stacked = [shifted(p, laplacian, e) + shifted(eigen, rotate, e) for e in basis]
            assert rank_mod(stacked) == n - 1
            spectrum[(eigen - cubic[p]) % Q] += 1

        for k, root in enumerate(ROOTS):
            # Fourier projector numerator I + omega^(-k)R + omega^(-2k)R^2.
            inverse_root = ROOTS[-k % 3]
            for j, col in enumerate(columns):
                lifts = tuple((a + b*inverse_root[0] + c*root[0],
                               b*inverse_root[1] + c*root[1])
                              for a, b, c in zip(col, rotate(col), rotate(rotate(col))))
                reductions = [tuple((a + r*b) % Q for a, b in lifts) for r in residues]
                if all(any(vector) for vector in reductions):
                    break
            else:
                raise AssertionError((p, k))
            assert rotate(lifts) == tuple(eisenstein_product(root, entry) for entry in lifts)
            assert all(not any(shifted(p, laplacian, part)) for part in zip(*lifts))
            for r, vector in zip(residues, reductions):
                assert not any(x % Q for x in shifted(pow(r, k, Q), rotate, vector))
            seeds[p, k] = interior[j]

    assert rank_mod(active_columns) == 9
    rank = rank_mod([difference(col) for col in active_columns])
    assert rank == 6 and spectrum == {0: 3, 9: 1, 12: 1, 16: 1, 21: 1, 25: 1, 28: 1}
    ambient_rank = rank_mod([difference(e) for e in basis])
    assert ambient_rank == 13
    choices = []
    for root in residues:
        for orientation in (1, -1):
            k_at_p = {p: next(k for k in range(3) if pow(root, k*orientation, Q) == cubic[p])
                      for p in active}
            assert sorted(k_at_p.values()) == [0, 1, 2]
            choices.append({
                "omega_residue": root,
                "R_exponent": orientation,
                "omega_exponents_for_fixed_R_by_p": k_at_p,
                "lift_seed_shell_index_by_p": {p: seeds[p, k] for p, k in k_at_p.items()},
            })
    return {
        "ambient_dimension": n,
        "active_dimension": 9,
        "power_exponent": exponent,
        "p_to_cubic_residue": cubic,
        "rank_on_active": rank,
        "kernel_dimension_on_active": spectrum[0],
        "difference_eigenvalue_multiplicities_on_active": dict(sorted(spectrum.items())),
        "rank_on_ambient": ambient_rank,
        "regular_character_in_characteristic_zero": [len(cubic), 0, 0],
        "lifts": choices,
    }


def certificate():
    root = Path(__file__).resolve().parent
    for name, source in SOURCES.items():
        assert sha256((root / name).read_bytes()).hexdigest() == source["sha256"], name
    shell = run_path(str(root / "ch39-shell-clock-holonomy.py"))
    transfer = json.loads((root / "ch39-grounded-shell-prime-transitions.json").read_text())
    levels = {row["level"]: row["integer"] for row in transfer["levels"]}
    windows = [row for row in transfer["windows"] if row["prime_power"] is not None]
    assert len(transfer["windows"]) == 36 and len(windows) == 3
    for row in windows:
        low, high = row["levels"]
        assert levels[low] == 1 and levels[high] == row["prime_power"]
        assert row["dimension_per_direction"] == 3
    active = tuple(sorted(row["prime_power"] for row in windows))
    sites, edges, _ = shell["build"]()
    assert len(sites) == 19 and len(edges) == 270 and factor(Q) == {Q: 1}
    residues = tuple(r for r in range(Q) if (r*r + r + 1) % Q == 0)
    assert residues == (10, 26)
    return {
        "sources": SOURCES,
        "vertices": len(sites),
        "undirected_edges": len(edges) // 2,
        "norms": check_norms(sites, edges, residues),
        "representation": check_representation(sites, edges, shell["POLE"], active, residues),
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
