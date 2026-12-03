"""Exact replay for the two fixed high-flux connections in the four-axis e^c kernel."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, isqrt
from pathlib import Path


SOURCE = Path(__file__).with_name("ch39-equal-action-opposite-indices.json")
SOURCE_SHA256 = "dfc438e38c3aaa6c96674d7a063b6c5a2fb50b13c0ab8e311ef744084a82227f"
FACES = tuple(combinations(range(4), 2))
AXES = ((1, 0, 0, 0), (-1, 1, 0, 0), (0, 0, 1, 0), (0, 0, 1, 1))


def in_representation(old):
    curvature = tuple(
        -sum(value * (u[i] * v[j] - u[j] * v[i])
             for (i, j), value in zip(FACES, old))
        for u, v in combinations(AXES, 2)
    )
    toron_correction = tuple(
        -Q(sum(value * u[i] * u[j] for (i, j), value in zip(FACES, old)), 2)
        for u in AXES
    )
    return curvature, toron_correction


def pf(row):
    c12, c13, c14, c23, c24, c34 = row
    return c12 * c34 - c13 * c24 + c14 * c23


def centered(value, modulus):
    return (value + modulus // 2) % modulus - modulus // 2


def same_links(first, second, n):
    for (row_a, toron_a), (row_b, toron_b) in zip(first, second):
        assert all((a - b) % (n*n) == 0 for a, b in zip(row_a, row_b))
        assert all(((a - b) / n).denominator == 1 for a, b in zip(toron_a, toron_b))


def atan_bounds(inv):
    terms = [Q((-1)**k, (2*k+1)*inv**(2*k+1)) for k in range(8)]
    return sum(terms), sum(terms[:-1])


def pi_bounds():
    lower5, upper5 = atan_bounds(5)
    lower239, upper239 = atan_bounds(239)
    bounds = (Q(314159, 100000), Q(314160, 100000))
    assert bounds[0] < 16*lower5 - 4*upper239 < 16*upper5 - 4*lower239 < bounds[1]
    assert 3 < bounds[0] < bounds[1] < Q(22, 7)
    return bounds


def cosine_bounds(turns, pi):
    lower_x, upper_x = (2 * abs(turns) * p for p in pi)
    assert 0 <= lower_x <= upper_x <= pi[1]
    partial = [Q(0), Q(0)]
    for k in range(11):
        low_term = lower_x**(2*k) / factorial(2*k)
        high_term = upper_x**(2*k) / factorial(2*k)
        if k % 2:
            partial[0] -= high_term
            partial[1] -= low_term
        else:
            partial[0] += low_term
            partial[1] += high_term
    # Degree 20 has the same cosine Taylor polynomial as degree 21.
    remainder = upper_x**22 / factorial(22)
    return partial[0] - remainder, partial[1] + remainder


def energy_candidates(energy):
    assert energy % 30 == 0
    discriminant_total = 43*(energy // 30)
    bound = isqrt(discriminant_total // 8956)
    solutions = set()
    for b in range(-bound, bound+1):
        discriminant = discriminant_total - 8956*b*b
        root = isqrt(discriminant)
        if root*root == discriminant:
            for signed in (root, -root):
                if (signed - 17*b) % 43 == 0:
                    solutions.add(((signed - 17*b) // 43, b))
    return bound, sorted(solutions)


def trace_record(rows, modulus):
    # Each sorted exponent list stands for the sum of the corresponding unit roots.
    def exponents(power, face=None):
        return sorted((power*row[0] + (0 if face is None else row[face])) % modulus
                      for row in rows)

    anchors = Counter(row[0] % modulus for row in rows)
    assert sorted(anchors.values()) == [1, 1, 1, 2]
    assert all(row[2:5] == (0, 0, 0) for row in rows)
    records = {}
    for phase, multiplicity in sorted(anchors.items()):
        candidates = {row for row in rows if row[0] % modulus == phase}
        assert len(candidates) == 1
        records[phase] = (multiplicity, next(iter(candidates)))

    moments = [exponents(power) for power in range(1, 10)]
    mixed = {str(face): [exponents(power, index) for power in range(4)]
             for face, index in (("13", 1), ("34", 5))}
    # Verify the certificate of one common tuple per anchor eigenspace.
    for index, face in ((1, "13"), (5, "34")):
        for k, observed in enumerate(mixed[face]):
            assert observed == sorted(
                (k*phase + row[index]) % modulus
                for phase, (multiplicity, row) in records.items()
                for _ in range(multiplicity)
            )
    return {
        "anchor_power_trace_exponents_k_1_to_9": moments,
        "mixed_trace_exponents_k_0_to_3": mixed,
        "curvature_rows_with_multiplicity": [
            {"multiplicity": multiplicity, "row": row}
            for multiplicity, row in sorted(records.values())
        ],
        "matched_pfaffian_sum": sum(multiplicity*pf(row)
                                   for multiplicity, row in records.values()),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the certificate with assertions enabled.")
    payload = SOURCE.read_bytes()
    assert sha256(payload).hexdigest() == SOURCE_SHA256
    witness_a, witness_b = json.loads(payload)["examples"][0]["witnesses"]
    witnesses = (witness_a, witness_b)
    params = [(witness["a"], witness["b"]) for witness in witnesses]
    assert params == [(6423, -14534), (-5069, 14534)]
    original = ((1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3), (-1, -1, 1, -1, 1, -3))
    original += (original[0], (-1, 0, 0, 0, 0, 0))
    reference = tuple(map(in_representation, original))
    sampled = tuple(tuple(map(in_representation, witness["fluxes"])) for witness in witnesses)
    rows = tuple(tuple(row for row, _ in witness) for witness in sampled)
    indices = tuple(sum(map(pf, witness)) for witness in rows)
    assert indices == (-628456917, 151382091)
    for raw, changed in zip(witnesses, rows):
        assert [pf(row) for row in changed] == raw["line_indices"]
        assert all(sum(face) == 0 for face in zip(*changed))
    for witness in sampled:
        same_links(witness, reference, 13)
        same_links(witness[2:3], reference[2:3], 26)
    same_links(*sampled, 26)

    peak = max(abs(c) for witness in rows for row in witness for c in row)
    assert 208**2 < 2*peak < 416**2
    pi = pi_bounds()
    levels = []
    for j in range(8):
        n = 13*2**j
        modulus = n*n
        phases = tuple(tuple(tuple(centered(c, modulus) for c in row) for row in witness)
                       for witness in rows)
        no_alias = [all(2*abs(c) < modulus for row in witness for c in row)
                    for witness in rows]
        assert no_alias == [j >= 5, j >= 5]
        cut = [any(2*abs(c) == modulus for row in witness for c in row)
               for witness in phases]
        assert cut == [j == 1, j == 1]
        if 1 <= j <= 6:
            assert all(16*max(abs(c) for row in witness for c in row) >= modulus
                       for witness in phases)
        levels.append({
            "j": j, "n": n, "face_modulus": modulus,
            "all_faces_unaliased": no_alias, "has_minus_one_face_eigenvalue": cut,
            "centered_flux_rows": phases,
            "centered_flux_pfaffian_sums": [sum(map(pf, witness)) for witness in phases],
        })

    first = levels[2]
    trace_intervals = [(-3, -2), (3, 4)]
    face12 = [sorted(row[0] for row in witness) for witness in first["centered_flux_rows"]]
    for residues, (lower, upper) in zip(face12, trace_intervals):
        boxes = [cosine_bounds(Q(c, first["face_modulus"]), pi) for c in residues]
        assert lower < sum(lo for lo, _ in boxes) <= sum(hi for _, hi in boxes) < upper

    energy = witness_a["weighted_haar_energy"]
    assert energy == witness_b["weighted_haar_energy"] == 1320479594970
    bound, candidates = energy_candidates(energy)
    assert candidates == sorted(params + [(-a, -b) for a, b in params])
    assert [pair for pair in candidates if (pair[0]-1) % 338 == pair[1] % 338 == 0] == sorted(params)

    modulus = levels[5]["face_modulus"]
    tomography = [trace_record(witness, modulus) for witness in rows]
    assert tuple(record["matched_pfaffian_sum"] for record in tomography) == indices
    epsilon = Q(1, modulus**9)
    assert 2*epsilon*Q(modulus, 2)**9 < 1
    assert 2*epsilon*Q(modulus, 2)**3 < Q(8, modulus**2)

    n = levels[7]["n"]
    row_sums = [max(sum(map(abs, row)) for row in witness) for witness in rows]
    gap = 1 - 8*Q(22, 7)*max(row_sums)/n**2
    assert gap == Q(51321, 1211392) > Q(1, 25)
    reference_gap = 1 - 8*Q(22, 7)*5/26**2
    assert reference_gap > 0
    assert all(abs(index) > 10*52**4 for index in indices)
    assert all(abs(witness[2]) > 2*104**4
               for witness in (entry["line_indices"] for entry in witnesses))

    print(json.dumps({
        "source_sha256": SOURCE_SHA256, "parameters": params,
        "continuum_indices": indices, "peak_absolute_coordinate_flux": peak,
        "first_single_trace_grid": 52, "first_no_alias_grid": 416,
        "face12_residues_at_n52": face12,
        "unnormalized_real_trace_open_intervals": trace_intervals,
        "equal_action_integer_classification": {
            "weighted_action": energy, "b_absolute_upper_bound": bound, "parameters": candidates,
        },
        "dyadic_levels": levels,
        "n416_same_basepoint_trace_reconstruction": {
            "modulus": modulus, "strict_per_trace_absolute_error": str(epsilon),
            "witness_trace_exponents": tomography,
        },
        "overlap": {
            "n13_archived_index": [3, 3],
            "n26_same_links_for_pair": True,
            "n26_w_block_index_from_reference": 3,
            "first_unaliased_grid_certified_by_four_times_sum_bound": n,
            "maximum_line_l1_fluxes": row_sums, "strict_H_squared_lower_bound": str(gap),
            "certified_closed_mass_shift_radius": "1/5",
            "certified_index_at_n1664_and_later_dyadic_grids": indices,
            "total_chirality_rank_n52": 10*52**4,
            "per_line_chirality_rank_n104": 2*104**4,
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
