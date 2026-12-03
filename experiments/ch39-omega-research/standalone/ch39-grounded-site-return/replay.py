"""Replay the pole-grounded site return and its two actual-zero witnesses."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpz_mat


GRAPH = "ch39-shell-clock-holonomy.py"
CENSUS = "ch39-shell-zero-alias-height-300b.json"
PINS = {
    GRAPH: {
        "commit": "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "sha256": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    },
    CENSUS: {
        "commit": "ff96ff0f69548b4e759fb0ce6e395c471e931b14",
        "sha256": "84b1ac1e71c9ef23f7c9660b78392ae3acd81a6136af8c2de6929a02e2b20ee3",
    },
}
RAW_SITES = (0, 6, 9, 11, 14)
RADIUS_SQUARED, CUTOFF = 867, 804
DIGITS = 16


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned(inputs, name):
    data = (inputs / name).read_bytes()
    require(sha256(data).hexdigest() == PINS[name]["sha256"], f"pin mismatch for {name}")
    return data


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"unable to certify integer in {ball}")
    return int(value)


def interval(ball):
    ticks = ball * 10**DIGITS
    return [integer(ticks.lower().floor()), integer(ticks.upper().ceil())]


def graph_certificate(sites, edges):
    lex = sorted(x for x in product(range(isqrt(RADIUS_SQUARED) + 1), repeat=3)
                 if sum(a*a for a in x) == RADIUS_SQUARED)
    require(len(sites) == len(lex) == 19 and sorted(sites) == lex, "shell vertices")
    adjacency = {
        (i, j) for i, x in enumerate(sites) for j, y in enumerate(sites)
        if 0 < sum((a-b)**2 for a, b in zip(x, y, strict=True)) <= CUTOFF
    }
    require(len(adjacency) == 270 and adjacency == set(edges), "shell chords")
    pole, = (i for i, x in enumerate(sites) if len(set(x)) == 1)
    interior = [i for i in range(len(sites)) if i != pole]
    n = len(interior)
    require(sites[pole] == (17, 17, 17) and all((pole, i) in adjacency for i in interior),
            "pole must neighbor every interior site")
    missing = {i: {j for j in interior if i != j and (i, j) not in adjacency}
               for i in interior}
    components, unseen = [], set(interior)
    while unseen:
        component = {min(unseen)}
        frontier = component.copy()
        while frontier:
            frontier = set().union(*(missing[i] for i in frontier)) - component
            component.update(frontier)
        unseen.difference_update(component)
        components.append(component)
    rays = [next(iter(group)) for group in components if len(group) == 1]
    require(sorted(map(len, components)) == [1, 1, 1, 15] and rays == [6, 7, 8],
            "complement component sizes and ray sites")
    require(rays[0] in RAW_SITES and lex[6] == (11, 11, 25), "numbering conventions")

    degrees = {i: sum((i, j) in adjacency for j in range(len(sites))) for i in interior}
    grounded = fmpz_mat([[degrees[i] if i == j else -int((i, j) in adjacency)
                          for j in interior] for i in interior])
    complement = fmpz_mat([[len(missing[i]) if i == j else -int(j in missing[i])
                            for j in interior] for i in interior])
    eye = fmpz_mat([[int(i == j) for j in interior] for i in interior])
    ones = fmpz_mat([[1] * n for _ in interior])
    # Store the three orthogonal projectors with common denominator 90.
    averaging = fmpz_mat([[sum(90 // len(group) for group in components
                               if i in group and j in group)
                           for j in interior] for i in interior])
    bottom = 5 * ones
    top = averaging - bottom
    other = 90 * eye - averaging
    require(grounded == 19 * eye - ones - complement, "grounded complement identity")
    require(grounded * bottom == bottom and grounded * top == 19 * top, "eigenprojectors")
    for projector, rank in ((bottom, 1), (top, 3), (other, 14)):
        require(projector == projector.transpose() and projector * projector == 90 * projector
                and sum(projector[k, k] for k in range(n)) == 90 * rank, "projector identities")

    weights = []
    for k, site in enumerate(interior):
        diagonal = tuple(int(p[k, k]) for p in (bottom, top, other))
        expected = (5, 85, 0) if site in rays else (5, 1, 84)
        require(diagonal == expected, f"spectral weights at site {site}")
        weights.append({"native_site": site, "lexicographic_site": lex.index(sites[site]),
                        "coordinates": sites[site], "weights_over_90": diagonal})
    return {
        "full_sites": len(sites), "full_edges": len(adjacency) // 2,
        "pole_native_site": pole, "pole_lexicographic_site": lex.index(sites[pole]),
        "pole_coordinates": sites[pole],
        "complement_edges": sum(map(len, missing.values())) // 2,
        "complement_components_native_sites": [sorted(group) for group in components],
        "site_weights": weights,
    }


def raw_cubic(sites, edges, gamma):
    # The raw convention twists ascending edges at chords 724 and 804 by their
    # arc relative to chord 244. The opposite edge is its Hermitian conjugate.
    theta = {d: (1 - arb(d) / (2 * RADIUS_SQUARED)).acos() for d in (244, 724, 804)}
    clocks = [acb(0, gamma * (theta[d] - theta[244])).exp() for d in (724, 804)]
    matrix = acb_mat(len(sites), len(sites))
    root3 = arb(3).sqrt()
    for i, j in combinations(range(len(sites)), 2):
        if (i, j) in edges:
            a, b, (u, v) = edges[i, j]
            berry = acb(u, v * root3) / arb(u*u + 3*v*v).sqrt()
            matrix[i, j] = berry * clocks[0]**a * clocks[1]**b
            matrix[j, i] = matrix[i, j].conjugate()
    cube = matrix * matrix * matrix
    require(all(cube[i, i].imag.contains(0) for i in RAW_SITES), "raw cubic must be real")
    return [cube[i, i].real for i in RAW_SITES]


def zero_witness(record, sites, edges):
    ordinal = record["ordinal"]
    lo, hi, exponent = record["dyadic_height"]
    require(hi == lo + 1 and exponent == -52, f"nonadjacent zero bracket for {ordinal}")
    endpoints = [arb(tick) / 2**52 for tick in (lo, hi)]
    counts = [integer(value.zeta_nzeros()) for value in endpoints]
    require(counts == record["height_endpoint_counts"] == [ordinal - 1, ordinal],
            f"actual zero ordinal {ordinal}")
    gamma = endpoints[0].union(endpoints[1])
    raw = raw_cubic(sites, edges, gamma)
    require(all(value.overlaps(arb(published))
                for value, published in zip(raw, record["direct_19x19"]["readings"], strict=True)),
            f"raw readings differ for {ordinal}")
    phase = gamma * arb(19).log()
    probability = (145 + 17 * phase.cos()) / 162
    w_bottom, w_top = arb(1)/18, arb(17)/18
    amplitude = w_bottom + w_top * acb(0, phase).exp()
    require(probability.overlaps(abs(amplitude)**2), f"local amplitude for {ordinal}")
    return raw, probability, {
        "ordinal": ordinal, "height_dyadics": [lo, hi, exponent], "counts": counts,
        "raw_readings": [interval(value) for value in raw], "site_return": interval(probability),
    }


def certificate(inputs):
    ctx.prec, ctx.threads = 192, 1
    census = json.loads(pinned(inputs, CENSUS))
    pinned(inputs, GRAPH)
    sites, edges, _ = run_path(str(inputs / GRAPH))["build"]()
    graph = graph_certificate(sites, edges)
    ref = census["reference_self_match"]
    alias, = census["independently_replayed_hit_witnesses"]
    require([ref["ordinal"], alias["ordinal"]] == [2_852_211_511, 766_838_725_799],
            "published pair of compatible ordinals")
    ref_raw, low, ref_result = zero_witness(ref, sites, edges)
    alias_raw, high, alias_result = zero_witness(alias, sites, edges)
    differences = [second - first for first, second in zip(ref_raw, alias_raw, strict=True)]
    raw_distances = [abs(difference) for difference in differences]
    raw_distance = max(raw_distances, key=lambda ball: ball.upper())
    require(all(raw_distance.lower() > value.upper() for value in raw_distances
                if value is not raw_distance), "unresolved maximizing raw coordinate")
    require(raw_distance < arb(1) / 50_000, "closed raw boxes must intersect")
    require(raw_distance.overlaps(arb(alias["direct_19x19"]["sup_distance"])),
            "raw distance differs from the published direct matrix")
    gap = high - low
    tolerance = "0.08965818802599"
    threshold = "0.89211681059267"
    require(low + arb(tolerance) < arb(threshold) < high - arb(tolerance),
            "closed sixth-coordinate boxes must be disjoint at certified tolerance")
    weights = [Fraction(1, 18), Fraction(17, 18)]
    constant = sum(w*w for w in weights)
    coefficient = 2 * weights[0] * weights[1]
    require((constant, coefficient) == (Fraction(145, 162), Fraction(17, 162)),
            "exact cosine coefficients")
    return {
        "schema": "ch39-grounded-site-return/v1", "inputs": PINS, "graph": graph,
        "site_return_constant": str(constant), "site_return_cos_coefficient": str(coefficient),
        "interval_unit": f"1e-{DIGITS}", "witnesses": [ref_result, alias_result],
        "raw_native_sites": RAW_SITES, "raw_coordinate_tolerance": "0.00001",
        "raw_sup_distance": interval(raw_distance),
        "site_gap": interval(gap), "site_sharp_common_radius": interval(gap/2),
        "certified_site_tolerance": tolerance, "decision_threshold": threshold,
        "census_upper_height": census["endpoints"][-1]["height"],
        "census_upper_count_with_multiplicity":
            census["endpoints"][-1]["counts_with_multiplicity_by_precision_bits"]["192"][1],
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path.cwd(),
                        help="directory containing the two pinned input files")
    args = parser.parse_args()
    print(json.dumps(certificate(args.inputs), indent=2))
