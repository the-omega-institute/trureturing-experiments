"""Exact coordinate characters and oriented edge checks on the grounded shell."""

from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GRAPH = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {GRAPH: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}

IDENTITY = (0, 1, 2)
SWAP = (1, 0, 2)
CYCLE = (1, 2, 0)
INVERSE = (2, 0, 1)
EVEN = (IDENTITY, CYCLE, INVERSE)
TRIPLETS = (11, 17, 19)


def multiply(left, right):
    columns = tuple(zip(*right))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in left]


def evaluate_polynomial(coefficients, matrix):
    size = len(matrix)
    value = [[0] * size for _ in range(size)]
    for coefficient in reversed(coefficients):
        value = multiply(value, matrix)
        for i in range(size):
            value[i][i] += coefficient
    return value


def certificate():
    graph = Path(__file__).with_name(GRAPH)
    digest = sha256(graph.read_bytes()).hexdigest()
    if digest != MODEL_INPUTS[GRAPH]:
        raise ValueError("Pinned shell source SHA-256 mismatch")
    model = run_path(str(graph))
    sites, edges, _ = model["build"]()
    assert len(sites) == 19 and len(edges) == 270
    index = {site: i for i, site in enumerate(sites)}
    pole = index[model["POLE"]]
    live = [i for i in range(len(sites)) if i != pole]
    ground_index = {i: k for k, i in enumerate(live)}
    grounded = [
        [sum((i, k) in edges for k in index.values()) if i == j else -int((i, j) in edges)
         for j in live]
        for i in live
    ]

    reports = {}
    actions = {}
    for p in permutations(range(3)):
        image = [index[tuple(site[k] for k in p)] for site in sites]
        assert sorted(image) == list(range(len(sites))) and image[pole] == pole
        assert {(image[i], image[j]) for i, j in edges} == edges.keys()
        ground_image = [ground_index[image[i]] for i in live]
        assert all(
            grounded[ground_image[i]][ground_image[j]] == grounded[i][j]
            for i in range(len(live)) for j in range(len(live))
        )
        actions[p] = ground_image
        flips = Counter()
        differences = [0, 0, 0]
        for (i, j), data in edges.items():
            target = edges[image[i], image[j]]
            for k, (before, after) in enumerate(zip(data, target)):
                differences[k] += before != after
            if i < j and image[i] > image[j]:
                chord = 2 * (model["R"] - model["dot"](sites[i], sites[j]))
                flips[chord] += 1
        assert differences == ([0, 0, 0] if p in EVEN else [0, 0, 228])
        reports["".join(str(k + 1) for k in p)] = {
            "site_image": image,
            "ascending_reversals_by_squared_chord": dict(sorted(flips.items())),
            "directed_mismatches_clock_U_clock_V_Berry": differences,
        }

    # f(t) is the product of the distinct spectral factors of the neutral B.
    # For a triplet eigenvalue p, N_p = (f(t)/(t-p))(B) = f_p(p) P_p.
    factors = [(-1, 1), (191, -28, 1), (-2201, 537, -41, 1)]
    factors.extend((-p, 1) for p in TRIPLETS)
    polynomial = [1]
    for factor in factors:
        product = [0] * (len(polynomial) + len(factor) - 1)
        for i, a in enumerate(polynomial):
            for j, b in enumerate(factor):
                product[i + j] += a * b
        polynomial = product
    assert not any(map(any, evaluate_polynomial(polynomial, grounded)))

    characters = {}
    for p in TRIPLETS:
        quotient = [polynomial[-1]]
        for coefficient in reversed(polynomial[1:-1]):
            quotient.append(coefficient + p * quotient[-1])
        assert polynomial[0] + p * quotient[-1] == 0
        quotient.reverse()
        denominator = sum(c * p**k for k, c in enumerate(quotient))
        assert denominator != 0
        numerator = evaluate_polynomial(quotient, grounded)
        traces = {}
        for action, image in actions.items():
            trace, remainder = divmod(sum(numerator[i][image[i]] for i in range(len(live))),
                                      denominator)
            assert remainder == 0
            traces[action] = trace

        s3 = [traces[IDENTITY], traces[SWAP], traces[CYCLE]]
        c3 = [traces[action] for action in EVEN]
        assert c3 == [3, 0, 0]
        assert s3 == [3, 1 if p == 19 else -1, 0]
        # S3 character inner products, using class sizes 1, 3, 2.
        d, s, r = s3
        multiplicities_s3 = [(d + 3*s + 2*r)//6, (d - 3*s + 2*r)//6, (d - r)//3]
        # Real character with equal values on g and g^-1.
        multiplicities_c3 = [(d + 2*r)//3, (d - r)//3, (d - r)//3]
        characters[p] = {
            "projector_denominator": denominator,
            "S3_character_id_swap_cycle": s3,
            "S3_multiplicities_trivial_sign_standard": multiplicities_s3,
            "C3_character_id_cycle_inverse": c3,
            "C3_multiplicities_1_omega_omega2": multiplicities_c3,
        }

    return {
        "source_commit": MODEL_PIN,
        "source_sha256": digest,
        "cycle_coordinate_map": "(x,y,z) -> (y,z,x)",
        "sites": sites,
        "pole_index": pole,
        "directed_edges": len(edges),
        "directed_clock_edges": [sum(bool(data[k]) for data in edges.values()) for k in range(2)],
        "coordinate_pullbacks_1_based": reports,
        "neutral_annihilator_low_to_high": polynomial,
        "triplet_characters": characters,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(certificate(), indent=2))
