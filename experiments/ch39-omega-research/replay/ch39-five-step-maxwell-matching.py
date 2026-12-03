"""Exhaust the ten original plaquette families in the complex Fourier symbol."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

SOURCE = "cbee7c1dca55196ca0df07180ae6517696f3058a"
INPUT = "ch39-two-wilson-local-hypercharge.json"
DIGEST = "eb42fed6df0be466eded26f74aeadbaff3fc03572215c8254ee38ef88e539834"
DIRECTIONS = tuple(range(5))
FACES = tuple(combinations(DIRECTIONS, 2))
LABELS = tuple(f"{i+1}{j+1}" for i, j in FACES)
EDGE_BIT = {face: 1 << number for number, face in enumerate(FACES)}
FULL = (1 << len(FACES)) - 1
PRESCRIBED = EDGE_BIT[0, 1] | EDGE_BIT[0, 4]
ZERO = (0, 0, 0, 0)
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)
PERIOD = 16


def add(left, right, scale=1):
    return tuple(a + scale*b for a, b in zip(left, right, strict=True))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def path_row(i, j):
    """Walk the signed square and expand each fifth edge as the ordered closure."""
    here = ZERO
    terms = [Counter() for _ in range(4)]
    for axis, sign in ((i, 1), (j, 1), (i, -1), (j, -1)):
        there = add(here, STEPS[axis], sign)
        tail = here if sign == 1 else there
        if axis < 4:
            terms[axis][tail] += sign
        else:
            point = add(tail, STEPS[4])
            for k in range(4):
                terms[k][point] -= sign
                point = add(point, STEPS[k])
            assert point == tail
        here = there
    assert here == ZERO
    return tuple({shift: c for shift, c in term.items() if c} for term in terms)


def loop_mask(vertices):
    return sum(EDGE_BIT[tuple(sorted((i, j)))]
               for i, j in zip(vertices, vertices[1:] + vertices[:1], strict=True))


def independent_graph_classification():
    short_cycles = {}
    for size in (3, 4):
        for cycle in permutations(DIRECTIONS, size):
            short_cycles.setdefault(loop_mask(cycle), cycle)
    assert len(short_cycles) == 25
    good = {mask for mask in range(FULL + 1) if all(mask & c for c in short_cycles)}
    return good, short_cycles


def subsets_of_size_three():
    triples = list(combinations(range(len(FACES)), 3))
    masks = [sum(1 << i for i in triple) for triple in triples]
    inside = tuple(tuple(k for k, bits in enumerate(masks) if mask & bits == bits)
                   for mask in range(FULL + 1))
    return triples, inside


def minor(rows, face_triple, pivot):
    """Integer Laurent polynomial of the determinant after omitting pivot."""
    columns = tuple(j for j in range(4) if j != pivot)
    terms = Counter()
    for order in permutations(range(3)):
        sign = (-1)**sum(order[i] > order[j] for i, j in combinations(range(3), 2))
        factors = (rows[face][columns[order[i]]].items() for i, face in enumerate(face_triple))
        for ((p, a), (q, b), (r, c)) in product(*factors):
            terms[add(add(p, q), r)] += sign*a*b*c
    return tuple((shift, c) for shift, c in terms.items() if c)


def cyclotomic_check(rows, graph_good):
    triples, inside = subsets_of_size_three()
    minors = [[minor(rows, triple, pivot) for triple in triples] for pivot in range(4)]
    # In the Z-basis (1,z,...,z^7) of Z[z]/(z^8+1), each coefficient of
    # any minor is bounded in absolute value by the sum of absolute coefficients
    # of its Laurent polynomial. Evaluate the reduced vector as a signed
    # integer in this base. Leading-term dominance makes zero testing exact.
    bound = max(sum(abs(c) for _, c in term) for group in minors for term in group)
    base = 2*bound + 1
    powers = [base**k for k in range(8)]
    powers += [-value for value in powers]
    shifts = sorted({shift for group in minors for poly in group for shift, _ in poly})
    shift_number = {shift: number for number, shift in enumerate(shifts)}
    minors = [[tuple((shift_number[shift], c) for shift, c in poly) for poly in group]
              for group in minors]

    def nonzero_minors(mode):
        # The row symbols kill d. Its first nonzero component can be removed
        # without changing rank, since the omitted column is a combination of the rest.
        pivot = next(i for i, frequency in enumerate(mode) if frequency)
        values = [powers[dot(shift, mode) % PERIOD] for shift in shifts]
        return (sum(c*values[number] for number, c in poly) != 0 for poly in minors[pivot])

    binary_good = set(range(FULL + 1))
    binary_shifts = list(product((0, 8), repeat=4))[1:]
    for mode in binary_shifts:
        nonzero = list(nonzero_minors(mode))
        binary_good = {mask for mask in binary_good if any(nonzero[k] for k in inside[mask])}
    assert binary_good == graph_good

    # Supersets of every passing inclusion-minimal mask pass the same symbol.
    minimal = sorted(mask for mask in binary_good if all(
        mask ^ bit not in binary_good for bit in EDGE_BIT.values() if mask & bit))
    orbits_checked = 0
    nonzero_modes_covered = 0
    odd = range(1, PERIOD, 2)
    for mode in product(range(PERIOD), repeat=4):
        if mode == ZERO:
            continue
        orbit = {tuple(galois*k % PERIOD for k in mode) for galois in odd}
        if mode != min(orbit):
            continue
        # A Galois conjugate has exactly the same vanishing minors.
        nonzero = list(nonzero_minors(mode))
        for mask in minimal:
            assert any(nonzero[k] for k in inside[mask]), (mode, mask)
        orbits_checked += 1
        nonzero_modes_covered += len(orbit)
    assert nonzero_modes_covered == PERIOD**4-1
    return minimal, {
        "period": PERIOD,
        "cyclotomic_polynomial": "X^8+1",
        "minor_coefficient_bound": bound,
        "nonzero_complex_characters_covered": nonzero_modes_covered,
        "nonzero_galois_orbits_checked": orbits_checked,
        "binary_characters_used_to_reject_failing_subsets": len(binary_shifts),
        "subsets_classified": FULL+1,
        "full_rank_modulo_gauge_and_constants": 3*nonzero_modes_covered,
        "two_prescribed_family_rank": 2*PERIOD**4-PERIOD**3-PERIOD,
    }


def binary_data(rows, i, j):
    """Real two-direction mode with r_i=r_j=-1 and other r=+1."""
    frequencies = tuple(8 if axis in (i, j) else 0 for axis in DIRECTIONS)
    r = tuple((-1)**(k//8) for k in frequencies)
    closure = tuple((-1)**(sum(frequencies[:axis])//8) for axis in DIRECTIONS)
    assert dot(closure, tuple(value-1 for value in r)) == 0
    evaluated = [tuple(sum(c*(-1)**((dot(shift, frequencies[:4])//8)%2)
                           for shift, c in term.items()) for term in row)
                 for row in rows]
    return frequencies[:4], closure, evaluated


def check_witnesses(rows, short_cycles, good):
    witnesses = []
    for cycle_mask, cycle in sorted(short_cycles.items()):
        if len(cycle) == 3:
            i, j, k = cycle
            x = {i: -1, k: 1}
        else:
            i, k, j, l = cycle
            x = {k: 1, l: -1}
        mode, closure, evaluated = binary_data(rows, i, j)
        assert sum(x.values()) == 0
        amplitude = [closure[a]*x.get(a, 0) for a in DIRECTIONS]
        phases = [dot(row, amplitude[:4]) for row in evaluated]
        curved = sum(1 << h for h, value in enumerate(phases) if value)
        assert curved and curved & cycle_mask == curved
        witnesses.append({
            "omitted_cycle": [axis+1 for axis in cycle],
            "mode_k_16": mode,
            "independent_link_amplitudes": amplitude[:4],
            "nonzero_face_amplitudes": {e: f for e, f in zip(LABELS, phases, strict=True) if f},
        })
    assert all(any(mask & cycle == 0 for cycle in short_cycles) for mask in range(FULL+1)
               if mask not in good)
    return witnesses


def check_action_weights(rows):
    # Comparing x_k=1,x_l=1 with x_k=1,x_l=-1 isolates w_ij
    # even if all the other nine diagonal weights may change.
    contrasts = []
    for i, j in FACES:
        k, l, _ = sorted(set(DIRECTIONS) - {i, j})
        mode, closure, evaluated = binary_data(rows, i, j)
        a = [0]*5
        b = [0]*5
        a[i], a[k] = -closure[i], closure[k]
        b[i], b[l] = -closure[i], closure[l]
        contrast = [4*dot(row, a[:4])*dot(row, b[:4]) for row in evaluated]
        assert contrast == [16 if face == (i, j) else 0 for face in FACES]
        contrasts.append({"mode_k_16": mode, "first_amplitude": a[:4],
                          "second_amplitude": b[:4], "square_difference": contrast})
    return contrasts


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    raw = Path(__file__).with_name(INPUT).read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    source = json.loads(raw)
    positivity = source["actual_zero_and_spectral_bounds"]
    weights = positivity["ten_half_traces_1e12"]
    assert positivity["witness_zero_index"] == 35
    assert len(weights) == 10 and all(lower > 178_000_000_000 for lower, _ in weights)
    rows = [path_row(i, j) for i, j in FACES]
    for label, original in zip(("12", "15"), source["lattice"]["integer_edge_occurrences"],
                               strict=True):
        row = rows[LABELS.index(label)]
        assert {(tuple(shift), axis-1): c for shift, axis, c in original} == {
            (shift, axis): c for axis, term in enumerate(row) for shift, c in term.items()}
    graph_good, short_cycles = independent_graph_classification()
    minimal, exact = cyclotomic_check(rows, graph_good)
    exact["two_prescribed_family_missing_curvature_dimension"] = (
        exact["full_rank_modulo_gauge_and_constants"]-exact["two_prescribed_family_rank"])
    assert exact["two_prescribed_family_rank"] == source["lattice"]["two_term_rank"]
    assert exact["full_rank_modulo_gauge_and_constants"] == source["lattice"]["all_ten_rank"]
    counts = Counter(mask.bit_count() for mask in graph_good)
    counts_prescribed = Counter(mask.bit_count() for mask in graph_good
                                if mask & PRESCRIBED == PRESCRIBED)
    assert [counts[n] for n in range(5, 11)] == [12, 125, 110, 45, 10, 1]
    assert [counts_prescribed[n] for n in range(5, 11)] == [2, 40, 51, 28, 8, 1]

    def names(mask):
        return [label for k, label in enumerate(LABELS) if mask & (1 << k)]

    cycles = [mask for mask in sorted(graph_good) if mask.bit_count() == 5]
    result = {
        "fixed_source_commit": SOURCE,
        "fixed_source_input_sha256": {INPUT: DIGEST},
        "gamma35_height_enclosure_1e12": positivity["witness_height_1e12"],
        "face_order": LABELS,
        "gamma35_weights_enclosures_1e12": weights,
        "exact_symbol": exact,
        "counts_by_number_of_faces": [counts[n] for n in range(11)],
        "counts_with_12_and_15_by_number_of_faces": [counts_prescribed[n] for n in range(11)],
        "minimum_number": min(counts),
        "minimum_number_with_12_and_15": min(counts_prescribed),
        "minimum_families": [names(mask) for mask in cycles],
        "minimum_families_with_12_and_15": [
            names(mask) for mask in cycles if mask & PRESCRIBED == PRESCRIBED],
        "all_passing_masks_in_face_order": sorted(graph_good),
        "inclusion_minimal_masks_in_face_order": minimal,
        "binary_kernel_witnesses": check_witnesses(rows, short_cycles, graph_good),
        "binary_action_weight_contrasts_in_face_order": check_action_weights(rows),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
