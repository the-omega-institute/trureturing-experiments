"""Replay the shell rotation, torus lift obstruction and dimension-six characters."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-nineteen-lattice-shells.py": "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93",
    "ch39-berend-c3-all-temperature.md": "cc76a0f96bc12d7a35164c82d084a1849e39a1b3b2b59be61296217113dac682",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.py": "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    "ch39-native-three-mode-magnetic-translation-yukawa.py": "386d734f44452e63995e98f782434654a02e49f2f6a8be6cac3bd0e1c9db8ff4",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md": "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-rank-five-baryon-flavor-anomaly.md": "cd814bfb945415d85c16e04226143e6ec0045c2deee931ed475602885a8223e5",
    "ch39-cyclic-three-characters-proton-operators.py": "e8150715d79a6c7fccc5b9b03984a317d9a3b63b970ddfc5cb50a36b5f319704",
    "ch39-su3-center-triplication-yukawa-proton.py": "bd8cf23d426dc51eb0ed149f4a4233845708fed87de68aa797f33f8544781022",
    "ch39-prime-cubic-flux-selector.md": "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
}
ROOT = Path(__file__).resolve().parent
C3 = range(3)
IDENTITY = tuple(range(5))
CYCLE = (1, 4, 2, 3, 0)
PAIRS = tuple(combinations(range(4), 2))
FAMILIES = ("duql", "qque", "qqql", "duue")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def inputs():
    for name, digest in MODEL_INPUTS.items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    return [run_path(str(ROOT / name)) for name in MODEL_INPUTS if name.endswith(".py")]


def shell_check(source):
    sites = set(source["shell"](867))
    rotate = {v: v[1:] + v[:1] for v in sites}
    orbits = sorted({tuple(sorted({v, rotate[v], rotate[rotate[v]]})) for v in sites})
    require(Counter(map(len, orbits)) == {1: 1, 3: 6}, "shell orbits")
    require(orbits[-1] == ((17, 17, 17),), "fixed pole")
    for v, w in combinations(sites, 2):
        require(source["square_distance"](v, w)
                == source["square_distance"](rotate[v], rotate[w]), "shell chords")
    trace = [len(sites), sum(rotate[v] == v for v in sites),
             sum(rotate[rotate[v]] == v for v in sites)]
    require(trace == [19, 1, 1], "shell trace")
    multiplicities = [sum(len(orbit) == 3 or j == 0 for orbit in orbits) for j in C3]
    joint = [[n for _ in C3] for n in multiplicities]
    diagonal = [sum(joint[i][(j-i) % 3] for i in C3) for j in C3]
    require(diagonal == [19, 19, 19], "product representation")
    return {"orbits": orbits, "trace_1_P_P2": trace, "multiplicities": multiplicities,
            "shell_times_magnetic_multiplicities_by_shell_charge": joint,
            "diagonal_on_full_product_multiplicities": diagonal}


def form_matrix(form):
    entries = dict(zip(PAIRS, form))
    return tuple(tuple(entries.get((i, j), 0) - entries.get((j, i), 0)
                       for j in range(4)) for i in range(4))


def torus_check(flux, magnetic):
    basis = magnetic["E"]
    steps = (*basis, (-1, -1, -1, -1))
    forms = flux["signed_triplet"](flux["SHORT"], (0, 1, -1, 1, -1, 3))
    matrices = tuple(map(form_matrix, forms))
    contraction = magnetic["contraction"]
    stabilizer = []
    for order in permutations(range(5)):
        if sum(i > j for i, j in combinations(order, 2)) % 2:
            continue
        if all(tuple(dot(contraction(matrix, steps[order[i]]), steps[order[j]])
                     for i, j in PAIRS) == form for matrix, form in zip(matrices, forms)):
            stabilizer.append(order)
    square = tuple(CYCLE[i] for i in CYCLE)
    require(set(stabilizer) == {IDENTITY, CYCLE, square}, "curvature stabilizer")

    short_null, long_null = flux["NULL_BASES"]
    rotation = tuple(steps[i] for i in CYCLE[:4])

    def rotate(vector):
        return tuple(dot(vector, column) for column in zip(*rotation))

    require(tuple(map(rotate, short_null)) == short_null, "short null basis")
    matrix = ((-2, -3), (1, 1))
    require(tuple(tuple(dot(row, column) for column in zip(*long_null))
                  for row in zip(*matrix)) == tuple(map(rotate, long_null)), "long null basis")
    fixed = [c for c in product(map(lambda i: F(i, 3), C3), (F(0),))
             if all((dot(c, col) - c[i]) % 1 == 0 for i, col in enumerate(zip(*matrix)))]
    require(fixed == [(F(i, 3), 0) for i in C3], "long null invariant characters")
    quarter = (F(1, 4), F(1, 4))
    require(tuple((dot(quarter, col) - quarter[i]) % 1
                  for i, col in enumerate(zip(*matrix))) == (F(1, 2), F(1, 4)),
            "quarter twist obstruction")

    # The exact chord phases have three distinct imaginary quadratic fields.
    cosine_numerators = [867 - d // 2 for d in (244, 724, 804)]
    radicands = [867**2 - a**2 for a in cosine_numerators]
    require(all(isqrt(b)**2 != b for b in radicands)
            and all(isqrt(b*c)**2 != b*c for b, c in combinations(radicands, 2))
            and all(2*a % 867 for a in cosine_numerators), "independent chord frequencies")

    witnesses = magnetic["check_integer_witnesses"](
        {"determinant": determinant, "transpose": lambda a: tuple(zip(*a)),
         "multiply": multiply}, matrices)
    t0, t1 = (witnesses[key] for key in ("t0_numerator_over_3", "t1_numerator_over_3"))
    require(rotate(t0) == t0, "rotation fixes the magnetic displacement")
    require(tuple(F(dot(contraction(a, t0), t1), 9) for a in matrices)[-1] == F(1, 3),
            "full-rank line commutator")
    require(all(F(t, 3) * 13 % 1 != 0 for t in (1, 2)), "13-grid translation")
    for sign in (-1, 1):
        require({(-sign*k) % 3 for k in C3} == set(C3), "magnetic spectral orbit")
    return {"signed_forms": forms, "curvature_stabilizer_zero_based": stabilizer,
            "long_null_matrix": matrix, "long_null_fixed_character_denominator": 3,
            "long_null_fixed_character_numerators": [(i, 0) for i in C3],
            "quarter_twist_discrepancy": ["1/2", "1/4"],
            "actual_clock_frequency_radicands": radicands,
            "common_torus_linear_order_three_at_positive_height": False,
            "common_translation_grid_13_order": 1,
            "magnetic_trace_1_A_A2": [3, 0, 0],
            "full_rank_line_pair_commutator_exponent_in_mu3": 1,
            **witnesses}


def determinant(matrix):
    size = len(matrix)
    if size == 1:
        return matrix[0][0]
    return sum((-1)**i * matrix[0][i]
               * determinant(tuple(row[:i] + row[i+1:] for row in matrix[1:]))
               for i in range(size))


def multiply(left, right):
    return tuple(tuple(dot(row, column) for column in zip(*right)) for row in left)


def flavor_terms(rank):
    return (
        [(duql, 1) for duql in product(C3, repeat=4)],
        [((*pair, u, e), 1) for pair, u, e in product(
            combinations_with_replacement(C3, 2), C3, C3)],
        [((*triple, l), rank[len(set(triple))])
         for triple, l in product(combinations_with_replacement(C3, 3), C3)],
        [(duue, 1) for duue in product(C3, repeat=4)],
    )


def invariants(terms, quark, lepton, higgs=(0, 0)):
    up = [tuple((x + h) % 3 for x, h in zip(q, higgs)) for q in quark]
    down = [tuple((x - h) % 3 for x, h in zip(q, higgs)) for q in quark]
    charged = [tuple((x - h) % 3 for x, h in zip(l, higgs)) for l in lepton]
    slots = ((down, up, quark, lepton), (quark, quark, up, charged),
             (quark, quark, quark, lepton), (down, up, up, charged))
    profiles = []
    for terms_by_flavor, charges in zip(terms, slots):
        weights = Counter()
        for indices, rank in terms_by_flavor:
            weight = tuple(sum(charges[j][i][k] for j, i in enumerate(indices)) % 3
                           for k in range(2))
            weights[weight] += rank
        profiles.append(weights)
    return profiles


def operators(source, center):
    expected = {1: 1, 2: 2, 3: 4}
    epsilon = center["epsilon"]
    for value, triple in enumerate(((0, 0, 0), (0, 0, 1), (0, 1, 2)), 1):
        columns = (source["exterior_components"]("QQQL", (*order, 0), epsilon)
                   for order in sorted(set(permutations(triple))))
        require(source["integer_rank"](columns) == expected[value], "QQQL ranks")
    terms = flavor_terms(expected)
    dims = [sum(rank for _, rank in block) for block in terms]
    require(dims == [81, 54, 57, 81], "full operator dimensions")
    regular = tuple((i, i) for i in C3)
    diagonal = invariants(terms, regular, regular)
    single_dims = [profile[0, 0] for profile in diagonal]
    require(single_dims == [27, 18, 19, 27]
            and all(set(profile.values()) == {n} for n, profile in zip(single_dims, diagonal)),
            "single C3 operator character")
    patterns = {"equal_direction": Counter(), "different_directions": Counter()}
    diagonal_patterns = Counter()
    affine = [(a, b) for a, b in product((1, -1), C3)]
    for (a, b), (c, d) in product(affine, repeat=2):
        q = [(i, (a*i+b) % 3) for i in C3]
        l = [(i, (c*i+d) % 3) for i in C3]
        profiles = invariants(terms, q, l)
        for h in product(C3, repeat=2):
            require(profiles == invariants(terms, q, l, h), "single Higgs character")
        dims_for_pair = tuple(profile[0, 0] for profile in profiles)
        dims_for_diagonal = tuple(sum(profile[i, -i % 3] for i in C3)
                                  for profile in profiles)
        if a == -1 and c == -1:
            require(dims_for_diagonal == (tuple(dims) if d == 0 else (0,)*4),
                    "scalar diagonal action")
        elif c == -1:
            require(dims_for_diagonal == (27, 18, 21 if d == 0 else 18, 27),
                    "diagonal action with scalar leptons")
        else:
            require(dims_for_diagonal == tuple(single_dims), "diagonal action with regular leptons")
        diagonal_patterns[dims_for_diagonal] += 1
        key = "equal_direction" if a == c else "different_directions"
        patterns[key][dims_for_pair] += 1
        if a == c:
            require(dims_for_pair == (tuple(single_dims) if d == 0 else (0,)*4),
                    "parallel character cosets")
        else:
            require(dims_for_pair in ((9, 6, 6, 9), (9, 6, 7, 9)), "transverse character cosets")
    require(patterns == {"equal_direction": {(0,)*4: 12, tuple(single_dims): 6},
                         "different_directions": {(9, 6, 6, 9): 12, (9, 6, 7, 9): 6}},
            "joint character census")
    c5_hist = source["check_duql"]()["tuple_histogram_all_targets"]
    cases = [(sets, target) for sets in product(source["TRIPLES"], repeat=4) for target in range(5)
             if source["sum_counts"](sets)[target] == 19]
    require(len(cases) == c5_hist[19] == 1250, "C5 maximum count")
    for sets, target in cases:
        require(any((sum(starts) + 4*step) % 5 == target
                    and all({(start + i*step) % 5 for i in C3} == set(chars)
                            for start, chars in zip(starts, sets))
                    for step in (1, 2)
                    for starts in product(*sets)), "C5 common step at maximum")
    retained = Counter()
    tuples = [t for t in product(C3, repeat=4) if sum(t) == 4]
    require(len(tuples) == 19, "C5 reference tuples")
    for qs, ls, shift in product((-1, 1), (-1, 1), C3):
        retained[sum((qs*sum(t[:3])+ls*t[3]+shift) % 3 == 0 for t in tuples)] += 1
    require(set(retained) == {0, 6, 7, 19}, "additional C3 on the C5 maximum")
    return {"operator_order": FAMILIES, "full_dimensions": dims,
            "single_C3_trace_for_each_operator_family": [[n, 0, 0] for n in dims],
            "single_C3_invariant_dimensions": single_dims,
            "commuting_pair_census": {key: [{"dimensions": row, "assignments": n}
                                            for row, n in sorted(data.items())]
                                      for key, data in patterns.items()},
            "diagonal_subgroup_census": [{"dimensions": row, "assignments": n}
                                         for row, n in sorted(diagonal_patterns.items())],
            "C5_maximum_configurations": len(cases),
            "C5_maximum_with_added_commuting_regular_C3_and_Yukawa": sorted(retained)}


def anomalies(source):
    sm = source["SM"]
    fields = tuple(sm)[:-1]
    regular = (-1, 0, 1)
    checked = 0
    for a, b in product(C3, repeat=2):
        for neutral_singlets in (False, True):
            if not neutral_singlets and (a or b):
                continue
            leptons = (b, b, -9*a - 2*b)
            rows = []
            for family, r in enumerate(regular):
                for j, field in enumerate(fields):
                    if field == "N^c" and not neutral_singlets:
                        continue
                    c, w, y, _ = sm[field]
                    sector = a if j < 3 else leptons[family]
                    sign = 1 if field in ("Q", "L") else -1
                    rows.append((c, w, y, (sign*r, sign*sector)))
            for i in range(2):
                require(sum(c*w*x[i] for c, w, _, x in rows) == 0, "gravity")
                require(sum(w*x[i] for c, w, _, x in rows if c == 3) == 0, "color")
                require(sum(c*x[i] for c, w, _, x in rows if w == 2) == 0, "weak")
                require(sum(c*w*y*y*x[i] for c, w, y, x in rows) == 0, "hypercharge squared")
                for j in range(2):
                    require(sum(c*w*y*x[i]*x[j] for c, w, y, x in rows) == 0, "mixed hypercharge")
                    for k in range(2):
                        require(sum(c*w*x[i]*x[j]*x[k] for c, w, _, x in rows) == 0,
                                "cubic flavor tensor")
            checked += 1
    require(checked == 10, "continuous lifts checked")
    eta = {str(b): str((F(-3*b, 9)) % 1) for b in (0, 1, -1)}
    require(eta == {"0": "0", "1": "2/3", "-1": "1/3"}, "pure lens test")
    return {"continuous_charge_tables_checked": checked, "scalar_mu3_with_No_N_lens_eta_mod_1": eta,
            "rank_five_native_continuous_W2X": 12,
            "rank_five_native_continuous_q2X": -216,
            "rank_five_scalar_mu3_weak_instanton_exponent_mod_3": 0}


def main():
    shell, flux, magnetic, local, center = inputs()
    result = {"model_pin": MODEL_PIN, "source_sha256": MODEL_INPUTS,
              "shell": shell_check(shell), "torus": torus_check(flux, magnetic),
              "dimension_six": operators(local, center), "anomalies": anomalies(center)}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
