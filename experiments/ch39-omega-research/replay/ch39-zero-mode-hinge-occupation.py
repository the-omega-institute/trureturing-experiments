"""Replay the fixed zero-mode hinge occupation census with exact arithmetic."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb, lcm
from pathlib import Path

INPUTS = {
    "ch39-grounded-free-overlap.json": {
        "commit": "c2391d0190a1906d4eb4cbf1a5e62872e6cff580",
        "sha256": "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
    },
    "ch39-grounded-overlap-unit-flux.json": {
        "commit": "62e30244895b3e3d5a04ec6eebbad3d065386436",
        "sha256": "e16e5e0c1948ac21ffc0176441ca296d5832e2ec83e088e571c0cdb6e46463d2",
    },
}


def read_pin(name):
    payload = Path(__file__).with_name(name).read_bytes()
    if sha256(payload).hexdigest() != INPUTS[name]["sha256"]:
        raise ValueError(f"Pinned input SHA-256 mismatch for {name}")
    return json.loads(payload)


def shell_data():
    free_name, flux_name = INPUTS
    free, flux = read_pin(free_name), read_pin(flux_name)
    assert flux["projection_source"] == {**INPUTS[free_name], "file": free_name}
    shell, unit_flux = free["shell"], flux["unit_flux"]
    assert unit_flux["periodic_side"] == 3 and unit_flux["flux_k12_k34"] == [1, 1]
    assert flux["wilson_mass"] == "2P-I"
    plus, minus = (unit_flux["blocks"][sector] for sector in ("1", "-1"))
    assert plus["overlap"]["zero_modes"] == {"positive_chirality": 0, "negative_chirality": 1}
    assert plus["shell_multiplicity"] == shell["fixed_target_rank"] == 3
    assert minus["shell_multiplicity"] == shell["wilson_mass_minus_rank"] == 15
    assert minus["index_nplus_minus_nminus"] == 0
    assert unit_flux["overlap_zero_modes"] == {"positive_chirality": 0, "negative_chirality": 3}
    assert unit_flux["full_complex_dimension"] == 4 * 3**4 * 18

    sites = [tuple(site) for site in shell["grounded_site_order"]]
    assert len(sites) == len(set(sites)) == 18 and (17, 17, 17) not in sites
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    orbits = sorted({tuple(sorted((i, j, rotation[j]))) for i, j in enumerate(rotation)})
    assert len(orbits) == 6 and all(len(set(orbit)) == 3 for orbit in orbits)
    assert all(rotation[rotation[j]] == i for i, j in enumerate(rotation))
    hits = shell["retained_ground_to_target_windows"]
    assert set(hits) == {"11", "17", "19"}
    vectors = [hits[band]["fixed_line_vector"] for band in hits]
    norms = [sum(x*x for x in vector) for vector in vectors]
    assert norms == [hits[band]["fixed_line_vector_norm_squared"] for band in hits]
    assert norms == [6, 6, 90]
    assert all(len(v) == 18 and [v[i] for i in rotation] == v for v in vectors)
    assert all(sum(x*y for x, y in zip(u, v)) == 0 for u, v in combinations(vectors, 2))
    # The orthogonal-vector formula gives the diagonal of P/Tr(P).
    weights = [sum(Fraction(v[i]**2, norm) for v, norm in zip(vectors, norms)) / 3
               for i in range(18)]
    assert min(weights) > 0 and sum(weights) == 1
    denominator = lcm(*(weight.denominator for weight in weights))
    numerators = [int(weight * denominator) for weight in weights]
    return sites, orbits, numerators, denominator, unit_flux


def sign_sqrt3(a, b):
    """Sign of a + b sqrt(3) for rational a and b."""
    if a >= 0 and b >= 0:
        return int(a > 0 or b > 0)
    if a <= 0 and b <= 0:
        return -1
    difference = a*a - 3*b*b
    return ((difference > 0) - (difference < 0)) * (1 if a > 0 else -1)


def neighbors(counts, denominator):
    # Twice the denominator times q-p is 2n-3d+d sqrt(3).
    below = max((n for n in counts if sign_sqrt3(2*n - 3*denominator, denominator) < 0),
                default=None)
    above = min((n for n in counts if sign_sqrt3(2*n - 3*denominator, denominator) > 0),
                default=None)
    if below is None:
        closest = above
    elif above is None:
        closest = below
    else:
        # The sign at the midpoint decides which endpoint is closer.
        midpoint_sign = sign_sqrt3(below + above - 3*denominator, denominator)
        assert midpoint_sign != 0
        closest = below if midpoint_sign > 0 else above
    return {"closest": closest, "below": below, "above": above}


def census(blocks, numerators, denominator):
    # Exhaust the actual subsets of sites or of whole C3 orbits.
    weights = [sum(numerators[i] for i in block) for block in blocks]
    by_size = defaultdict(Counter)
    for size in range(len(blocks) + 1):
        for selection in combinations(range(len(blocks)), size):
            sites = sum(len(blocks[j]) for j in selection)
            numerator = sum(weights[j] for j in selection)
            by_size[sites][numerator] += 1

    # Independently form coefficients of the grouped generating polynomial.
    polynomial = Counter({(0, 0): 1})
    for (size, weight), multiplicity in Counter(zip(map(len, blocks), weights)).items():
        expanded = Counter()
        for (k, n), count in polynomial.items():
            for chosen in range(multiplicity + 1):
                key = (k + chosen*size, n + chosen*weight)
                expanded[key] += count * comb(multiplicity, chosen)
        polynomial = expanded
    assert polynomial == {(size, n): count for size, row in by_size.items()
                          for n, count in row.items()}

    size_states = Counter()
    for size, row in by_size.items():
        size_states.update(row)
        assert all(count == by_size[18-size][denominator-n] for n, count in row.items())
    assert sum(size_states.values()) == 2**len(blocks)
    nearest = neighbors(size_states, denominator)
    return {
        "total_marks": sum(size_states.values()),
        "distinct_occupations": len(size_states),
        "nearest": {
            relation: {
                "numerator": n,
                "count": size_states[n],
                "counts_by_size": {size: row[n] for size, row in by_size.items() if row[n]},
            } for relation, n in nearest.items()
        },
        "nearest_numerators_by_size": {size: neighbors(row, denominator)
                                       for size, row in by_size.items()},
        "counts_by_size_and_numerator": {size: dict(sorted(row.items()))
                                         for size, row in by_size.items()},
    }


def rank_checks(dimension):
    # Rank bounds may already exclude the target, before applying the field proof.
    permitted = [
        r for r in range(dimension + 1)
        if sign_sqrt3(2*max(0, r - dimension + 3) - 9, 3) < 0
        and sign_sqrt3(2*min(r, 3) - 9, 3) > 0
    ]
    assert permitted == list(range(2, dimension-1))
    return {"dimension": dimension, "interval_permitting_rank_range": [2, dimension-2],
            "ranks_attaining_exact_target_over_rational_or_CM_field": []}


def certificate():
    sites, orbits, numerators, denominator, flux = shell_data()
    marks = census([(i,) for i in range(18)], numerators, denominator)
    invariant = census(orbits, numerators, denominator)
    best = marks["nearest"]["closest"]["numerator"]
    assert best == invariant["nearest"]["closest"]["numerator"] == 171
    assert denominator == 270
    witness = next(selection for size in range(len(orbits) + 1)
                   for selection in combinations(orbits, size)
                   if sum(numerators[i] for orbit in selection for i in orbit) == best)
    q = Fraction(best, denominator)
    # Force is the signed derivative per unit total load, with 1/(8*pi) omitted.
    assert sign_sqrt3(3*q, -3*(1-q)) < 0
    assert sign_sqrt3(1, 1) > 0  # The target conjugate exceeds 1 by (1+sqrt(3))/2.
    return {
        "inputs": INPUTS,
        "normalization": {
            "joint_dimension": flux["full_complex_dimension"],
            "negative_chirality_zero_modes": 3,
            "shell_density": "P/3",
            "target_rational_plus_sqrt3_coefficients": ["3/2", "-1/2"],
            "occupation_denominator": denominator,
        },
        "grounded_sites_and_weight_numerators": list(zip(sites, numerators)),
        "orbits": [{"sites": [sites[i] for i in orbit],
                    "weight_numerator": sum(numerators[i] for i in orbit)} for orbit in orbits],
        "unconstrained": marks,
        "C3_invariant": invariant,
        "C3_witness": [[sites[i] for i in orbit] for orbit in witness],
        "closest_occupation": str(q),
        "closest_A_over_B": str(q/(1-q)),
        "closest_signed_residual_rational_plus_sqrt3_coefficients": [
            str(q - Fraction(3, 2)), "1/2"],
        "closest_signed_force_per_total_load_without_8pi_rational_plus_sqrt3_coefficients": [
            str(3*q), str(-3*(1-q))],
        "rank_checks": {"shell": rank_checks(len(sites)),
                        "joint": rank_checks(flux["full_complex_dimension"])},
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled")
    print(json.dumps(certificate(), indent=2))
