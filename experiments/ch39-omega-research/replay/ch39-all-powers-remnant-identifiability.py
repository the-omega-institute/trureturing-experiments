"""Exact replay of Z/3 characters on the common five-link integer powers."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
ORIGINAL = run_path(str(ROOT / "ch39-arithmetic-remnant-identifiability.py"))
FIELDS = ORIGINAL["FIELDS"]
YUKAWA = ORIGINAL["YUKAWA"]
DOT = ORIGINAL["dot"]
HYPERCHARGE = dict(zip(FIELDS, ORIGINAL["HYPERCHARGE"], strict=True))
PROBES = {
    "QQQL": (("Q", 3), ("L", 1)),
    "duue": (("d^c", -1), ("u^c", -2), ("e^c", -1)),
    "LdddH": (("d^c", -3), ("L", -1), ("H", 1)),
}
SPECIAL = (0, 1, 2, 3, 5, 7, 9)


def square_class(number):
    root = 1
    for divisor in range(2, isqrt(number) + 1):
        while number % (divisor * divisor) == 0:
            number //= divisor * divisor
            root *= divisor
    return root, number


def connection_certificate():
    source = run_path(str(ROOT / "ch39-sm-clock38-representation-indices.py"))
    closed = source["closed"]
    edges, _ = closed["paths"]()
    size, shift, steps = (closed[key] for key in ("N", "shift", "STEPS"))
    for start in product(range(size), repeat=4):
        position, a, b = start, 0, 0
        for direction, step in enumerate(steps):
            p, r = edges.get((position, direction), (0, 0))
            a, b = a + p, b + r
            position = shift(position, step)
        assert position == start and (a, b) == (0, 0)
    addresses = set(edges.values())
    assert {(1, 0), (0, 1)} <= addresses

    def plaquette(start, i, j):
        paths = (edges.get((start, i), (0, 0)),
                 edges.get((shift(start, steps[i]), j), (0, 0)),
                 edges.get((shift(start, steps[j]), i), (0, 0)),
                 edges.get((start, j), (0, 0)))
        return tuple(a + b - c - d for a, b, c, d in zip(*paths, strict=True))

    plaquettes = (plaquette((0, 0, 0, 0), 0, 1), plaquette((0, 0, 0, 0), 2, 3))
    assert plaquettes == ((2, 0), (0, -2))
    cores = []
    for chord in (244, 724, 804):
        cosine = Fraction(1734 - chord, 1734)
        assert 1 < 2 * cosine < 2
        _, core = square_class(chord * (3468 - chord))
        cores.append(core)
    assert cores == [49166, 2534, 14874]
    assert all(isqrt(prod(part)) ** 2 != prod(part)
               for count in (1, 2, 3) for part in combinations(cores, count))

    reps = {name: (y, weak) for name, y, weak, _ in source["REPS"]}
    assert sum(len(weak) * colors for _, _, weak, colors in source["REPS"]) == 15
    reps.update(N=(0, (0,)), H=(3, (1, -1)))
    assert all(reps[name][0] == HYPERCHARGE[name] for name in FIELDS)
    weights = {
        (name, weak): (y, weak)
        for name, (y, weights) in reps.items() for weak in weights
    }
    return weights, {"five_step_starts": size**4, "nonzero_edges": len(edges),
                     "closed_plaquette_addresses": plaquettes, "squarefree_cores": cores}


def collision_ratios(weights, orientation):
    """Find all nonnegative finite intersections, retaining persistent identities separately."""
    ratios = set()
    pairs = combinations_with_replacement if orientation == -1 else combinations
    for (a, b), (c, d) in pairs(weights.values(), 2):
        slope = b - orientation * d
        if slope:
            ratios.add(Fraction(orientation * c - a, slope))
    return {ratio for ratio in ratios if ratio >= 0}


def powers(weights, h, s):
    assert (h - s) % 2 == 0
    return {label: (a*h + b*s)//2 for label, (a, b) in weights.items()}


def charges(q, l, t):
    return q, -q-t, -q+t, l, -l+t, -l-t, t


def phases(table):
    return tuple(sum(multiplicity * table[field] for field, multiplicity in terms) % 3
                 for terms in PROBES.values())


def phase_conditions(ratio, dual, q, l, t):
    if ratio in (1, "infinity", "origin") or (ratio == 5 and dual):
        return q == l == t == 0
    if ratio == 3:
        return l == t == 0
    if ratio == 5:
        return l == 0 and q == t
    if ratio == 2 and q != l:
        return False
    if ratio == 7 and q != t:
        return False
    return not (dual or ratio == 9) or (t + l) % 3 == 0


def enumerate_fields(weight_powers, include_n, dual):
    fields = FIELDS if include_n else tuple(field for field in FIELDS if field != "N")
    rows = YUKAWA if include_n else tuple(row[:5] + row[6:] for row in YUKAWA[:3])
    pairs = tuple(combinations_with_replacement(weight_powers.items(), 2))
    results = set()
    for candidate in product(range(3), repeat=len(fields)):
        if any(DOT(row, candidate) % 3 for row in rows):
            continue
        table = dict(zip(fields, candidate, strict=True))
        for ((left, _), k), ((right, _), other) in pairs:
            if k == other and table[left] != table[right]:
                break
            if dual and k == -other and (table[left] + table[right]) % 3:
                break
        else:
            results.add((table["Q"], table["L"], table["H"]))
    return results


def nonzero_probe_coefficients():
    assert all(sum(m * HYPERCHARGE[field] for field, m in terms) == 0
               for terms in PROBES.values())
    certificate = run_path(str(ROOT / "ch39-baryon-triality-operator-floor.py"))
    coefficients = {"QQQL": certificate["qqql"]()}
    # Distinct flavor labels resolve the repeated u fields or repeated d fields.
    for probe, labels in (("duue", ("d", "u1", "u2", "e")),
                          ("LdddH", ("d1", "d2", "d3", "L"))):
        target = [(labels[i], i, (0, 1, 0, 1)[i]) for i in range(4)]
        coefficient = 0
        for colors in permutations(range(3)):
            for s, r in product(range(2), repeat=2):
                spins = (s, 1-s, r, 1-r)
                word = list(zip(labels, (*colors, 3), spins, strict=True))
                coefficient += (certificate["sign"](colors) * (-1)**(s+r)
                                * certificate["monomial_coefficient"](word, target))
        coefficients[probe] = coefficient
    assert coefficients == {"QQQL": 4, "duue": 1, "LdddH": 1}
    return coefficients


def continuous_lift(triple):
    model = run_path(str(ROOT / "ch39-flavor-remnant-proton-model.py"))
    multiplet = model["Multiplet"]
    q, l, t = (4 * value for value in triple)
    light_charges = charges(q, l, t)
    assert all(DOT(row, light_charges) == 0 for row in YUKAWA)
    light = [multiplet(name, color, weak, HYPERCHARGE[name], x, 3)
             for name, (color, weak), x in zip(
                 FIELDS[:-1], ((1, 2), (-1, 1), (-1, 1), (0, 2), (0, 1), (0, 1)),
                 light_charges[:-1], strict=True)]
    k = 3 * (3*q + l)//2
    heavy = [multiplet(f"heavy{i}", 0, weak, y, x + t*(y//3))
             for i, (weak, y, x) in enumerate(
                 ((2, 3, -k), (2, -3, -k), (1, 6, k), (1, -6, k), (1, 0, k), (1, 0, k)))]
    anomalies, doublets = model["anomalies"](light + heavy)
    assert anomalies == (0,)*11 and doublets == 14
    assert all((a.x + b.x) % 3 == 0 for a, b in zip(heavy[::2], heavy[1::2], strict=True))
    return {"light_X": light_charges, "spectator_X": [field.x for field in heavy],
            "sterile_majorana_with_X3_condensate": light_charges[5] % 3 == 0}


def classify(weights):
    ratios = collision_ratios(weights, 1)
    assert ratios == set(SPECIAL) and collision_ratios(weights, -1) == ratios
    opposite_identities = {
        (left, right)
        for (left, (a, b)), (right, (c, d)) in combinations_with_replacement(weights.items(), 2)
        if (a + c, b + d) == (0, 0)
    }
    assert opposite_identities == {
        (("L", 1), ("H", -1)), (("L", -1), ("H", 1)), (("N", 0), ("N", 0)),
    }
    cases = [(str(r), 1 if r % 2 else 2, r if r % 2 else 2*r) for r in SPECIAL]
    cases += [("generic", 1, 11), ("infinity", 0, 2), ("origin", 0, 0)]
    original = powers(weights, 1, 1)
    field_pairs = (("Q", "d^c"), ("Q", "H"), ("u^c", "L"))
    for left, right in field_pairs:
        assert {k for (field, _), k in original.items() if field == left} & {
            k for (field, _), k in original.items() if field == right}
    equalities = tuple(tuple(int(f == a) - int(f == b) for f in FIELDS)
                       for a, b in field_pairs)
    determinant = ORIGINAL["determinant"]((*YUKAWA, *equalities))
    assert determinant == -1

    results, witnesses = {}, {(0, 0, 0)}
    for label, h, s in cases:
        ratio = int(label) if label.isdecimal() else label
        groups = defaultdict(list)
        for (name, weak), k in powers(weights, h, s).items():
            suffix = {0: "", 1: "+", -1: "-"}[weak]
            groups[k].append(name + suffix)
        summary = {"sample_h_s": (h, s), "equal_signed_powers": [
            labels for _, labels in sorted(groups.items()) if len(labels) > 1]}
        for dual in (False, True):
            solution = {triple for triple in product(range(3), repeat=3)
                        if phase_conditions(ratio, dual, *triple)}
            for hh, ss in {(h, s), (-h, s), (h, -s), (3*h, 3*s)}:
                weight_powers = powers(weights, hh, ss)
                assert enumerate_fields(weight_powers, True, dual) == solution
                without_n = {key: value for key, value in weight_powers.items() if key[0] != "N"}
                assert enumerate_fields(without_n, False, dual) == solution
            fibers = {}
            for triple in sorted(solution):
                table = dict(zip(FIELDS, charges(*triple), strict=True))
                outcome = phases(table)
                q, l, t = triple
                assert outcome == (l, l, (t-l) % 3)
                fibers.setdefault(outcome, triple)
            witnesses.update(fibers.values())
            summary["dual" if dual else "equal"] = {
                "assignments": len(solution),
                "phase_witnesses": [{"phase": phase, "q_l_t": triple}
                                    for phase, triple in fibers.items()],
            }
        results[label] = summary
    lifts = [{"q_l_t": triple, **continuous_lift(triple)} for triple in sorted(witnesses)]
    return {"original_yukawa_collision_determinant": determinant,
            "classes": results, "continuous_lifts_with_N": lifts}


if __name__ == "__main__":
    weights, certificate = connection_certificate()
    result = {**certificate, **classify(weights), "probe_coefficients": nonzero_probe_coefficients()}
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
