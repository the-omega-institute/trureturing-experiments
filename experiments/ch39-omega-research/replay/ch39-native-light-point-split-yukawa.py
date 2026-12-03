"""Certify minimal supports of a unit point-split Yukawa probe at zero 2852211511."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
MODEL = "ch39-native-local-top-overlap.py"
MODEL_DIGEST = "4df735861e49197403db04f0f6a52c785a52c5b61bbdafbfffd8541b00e57a07"
ROW_SCALE = 10**9
BOUND_SCALE = 10**8
CAP_SCALE = 10**11
WITNESSES = {
    "one_step_disconnected": (0, 1, 2, 3),
    "one_step_connected": (0, 1, 2, 3, 6),
    "two_step_connected": (11, 12),
}


def adjoint(matrix):
    return matrix.conjugate().transpose()


def principal(matrix, support):
    return acb_mat([[matrix[i, j] for j in support] for i in support])


def candidate_row(vectors, column):
    values = [vectors[i, column] for i in range(vectors.nrows())]
    pivot = max(values, key=lambda z: float(abs(z)))
    phase = pivot.conjugate() / abs(pivot)
    return [
        [round(float((z * phase).real) * ROW_SCALE),
         round(float((z * phase).imag) * ROW_SCALE)]
        for z in values
    ]


def rayleigh(block, row):
    # The row data are Gaussian integers representing the Riesz COLUMN.
    vector = acb_mat([[acb(*pair)] for pair in row])
    norm_sq = sum(real**2 + imag**2 for real, imag in row)
    assert norm_sq > 0
    value = (adjoint(vector) * block * vector)[0, 0]
    assert value.imag.contains(0)
    return value.real / norm_sq


def band_maximum(block):
    # Approximate eigenpairs only propose an exact rational ceiling and trial column.
    eigenvalues, eigenvectors = block.eig(right=True, algorithm="approx")
    j = max(range(len(eigenvalues)), key=lambda k: float(eigenvalues[k].real))
    upper = arb(round(float(eigenvalues[j].real) * CAP_SCALE) + 2) / CAP_SCALE
    size = block.nrows()
    gap = acb_mat([
        [int(i == j) * upper - block[i, j] for j in range(size)]
        for i in range(size)
    ])
    for length in range(1, size + 1):
        det = principal(gap, range(length)).det()
        assert det.imag.contains(0) and det.real > 0, (upper, length, det)
    row = candidate_row(eigenvectors, j)
    lower = rayleigh(block, row)
    assert lower < upper and upper - lower < arb("3e-11"), (lower, upper)
    return max(arb(0), lower.lower()), upper.upper(), row


def overlap(left, right, support):
    p_lower, p_upper, a = band_maximum(principal(left, support))
    q_lower, q_upper, b = band_maximum(principal(right, support))
    return (p_lower * q_lower).sqrt().lower(), (p_upper * q_upper).sqrt().upper(), (a, b)


def tick(value, ceil=False):
    scaled = value.upper() * BOUND_SCALE if ceil else value.lower() * BOUND_SCALE
    endpoint = scaled.upper().ceil() if ceil else scaled.lower().floor()
    return int(endpoint.unique_fmpz())


def reaches(support, neighbors):
    remaining = set(support[1:])
    stack = [support[0]]
    while stack:
        adjacent = remaining & neighbors[stack.pop()]
        stack.extend(adjacent)
        remaining -= adjacent
    return not remaining


def bounded_star(support, sites, dot):
    return min(
        (max(chord_squared(center, sites[j], dot) for j in support), i)
        for i, center in enumerate(sites)
    )


def chord_squared(a, b, dot):
    return 2 * (867 - dot(a, b))


def summarize(left, right, sizes, neighbors, sites, dot, target):
    table = {}
    for size in sizes:
        maxima = {"all": [arb(0), arb(0)], "connected": [arb(0), arb(0)]}
        counts = dict.fromkeys(maxima, 0)
        hits = {}
        for support in combinations(range(19), size):
            lower, upper, _ = overlap(left, right, support)
            connected = reaches(support, neighbors)
            for label in ("all", "connected") if connected else ("all",):
                counts[label] += 1
                maxima[label][0] = max(maxima[label][0], lower)
                maxima[label][1] = max(maxima[label][1], upper)
            if lower > target[1]:
                cap, hub = bounded_star(support, sites, dot)
                hits[support] = {
                    "sites": support,
                    "connected": connected,
                    "minimum_star_chord_squared": cap,
                    "star_hub": hub,
                    "minimum_internal_hub_chord_squared": min(
                        max(chord_squared(sites[i], sites[j], dot) for j in support)
                        for i in support
                    ),
                    "overlap_ticks": [tick(lower), tick(upper, ceil=True)],
                }
            else:
                assert upper < target[0], (support, lower, upper)
        table[str(size)] = {
            label: {
                "supports": counts[label],
                "maximum_ticks": [tick(bounds[0]), tick(bounds[1], ceil=True)],
            }
            for label, bounds in maxima.items()
        }
        table[str(size)]["above_reference"] = list(hits.values())
    return table


def uniform_pole_squared(left, right, support):
    # In the archived gauge each direct spoke phase is exactly one.
    rows = [[1, 0] for _ in support]
    p = rayleigh(principal(left, support), rows)
    q = rayleigh(principal(right, support), rows)
    return p * q


def main():
    assert __debug__, "Enable assertions to run the certificate."
    assert sha256((ROOT / MODEL).read_bytes()).hexdigest() == MODEL_DIGEST
    model = run_path(str(ROOT / MODEL))
    ctx.prec = 512
    height, _, _, arithmetic = model["arithmetic"]()
    target = model["target_band"]()
    sites, edges = model["graph"](height)
    delta = (arb(23) / 25) * arb(2)**-20 / (height**2 + arb(1)/4 + 30 + arb(2)/15)
    center = 15 - delta/3
    bands = [model["subspaces"](model["laplacian"](edges, charge, delta), center)
             for charge in (1, -4)]
    assert [[len(modes) for modes in leg] for leg in bands] == [[3, 5], [3, 2]]
    projectors = {}
    for name, (left, right) in zip(("one_step", "two_step"), zip(*bands)):
        u, v = model["basis"](left), model["basis"](right)
        projectors[name] = (u * adjoint(u), v * adjoint(v))
    pole = sites.index((17, 17, 17))
    neighbors = [set() for _ in sites]
    for i, j, phase, _ in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)
        if pole in (i, j):
            assert phase == 1
    assert neighbors[pole] == set(range(19)) - {pole}

    ctx.prec = 128
    tables = {
        name: summarize(*projectors[name], sizes, neighbors, sites, model["dot"], target)
        for name, sizes in (("one_step", range(1, 5)), ("two_step", range(1, 3)))
    }
    assert [len(v["above_reference"]) for v in tables["one_step"].values()] == [0, 0, 0, 3]
    assert [len(v["above_reference"]) for v in tables["two_step"].values()] == [0, 3]
    assert not any(r["connected"] for r in tables["one_step"]["4"]["above_reference"])
    assert all(r["connected"] for r in tables["two_step"]["2"]["above_reference"])

    # Independent certified eigensolver check for every threshold-crossing minimal set.
    for band, size in (("one_step", "4"), ("two_step", "2")):
        for hit in tables[band][size]["above_reference"]:
            bounds = []
            for matrix in projectors[band]:
                levels = principal(matrix, hit["sites"]).eig(multiple=True)
                assert all(level.imag.contains(0) for level in levels)
                greatest = max(level.real for level in levels)
                bounds.append(greatest)
            direct = (bounds[0] * bounds[1]).sqrt()
            assert direct > target[1]
            assert [tick(direct), tick(direct, ceil=True)] == hit["overlap_ticks"]

    witnesses = {}
    for name, support in WITNESSES.items():
        band = "two_step" if name.startswith("two") else "one_step"
        left, right = projectors[band]
        lower, upper, (a, b) = overlap(left, right, support)
        assert lower > target[1] and all(any(pair) for pair in (*a, *b))
        if name.endswith("_connected"):
            assert reaches(support, neighbors)
        cap, hub = bounded_star(support, sites, model["dot"])
        witnesses[name] = {
            "sites": support,
            "left_riesz_column_gaussian_integers": a,
            "right_riesz_column_gaussian_integers": b,
            "witness_overlap_ticks": [tick(lower), tick(upper, ceil=True)],
            "minimum_star_chord_squared": cap,
            "star_hub": hub,
            "hubs_inside_support": [i for i in support if set(support) - {i} <= neighbors[i]],
        }

    # Cross-check the geometry-only pole stars directly with the native bases.
    uniform = {}
    for name, mode_id in (("one_step", 0), ("two_step", 1)):
        uniform[name] = {}
        for label, support in (("pole_and_all_spokes", tuple(range(19))),
                               ("spoke_tips_only", tuple(sorted(neighbors[pole])))):
            squared = uniform_pole_squared(*projectors[name], support)
            # Sum each normalized native column before taking modulus.
            squared_rows = [
                sum(abs(sum((mode[i] for i in support), acb(0)))**2
                    for mode in leg[mode_id]) / len(support)
                for leg in bands
            ]
            independent_squared = squared_rows[0] * squared_rows[1]
            assert squared.overlaps(independent_squared), (name, label, squared, independent_squared)
            if name == "one_step":
                independent = independent_squared.sqrt()
                assert independent > target[1]
                uniform[name][label] = [tick(independent), tick(independent, ceil=True)]
            else:
                assert independent_squared < arb("1e-48")
                uniform[name][label] = [0, 1]
    return {
        "ordinal": model["ORDINAL"],
        "height_dyadics": arithmetic["height_dyadics"],
        "reference_interval": ["0.862106278470", "0.862106278474"],
        "zero_based_sites": sites,
        "pole": pole,
        "edge_count": len(edges),
        "matrix_model_sha256": MODEL_DIGEST,
        "overlap_tick_denominator": BOUND_SCALE,
        "ranks": {"one_step": [3, 3], "two_step": [5, 2]},
        "minima": {"one_step": {"all": 4, "connected": 5},
                   "two_step": {"all": 2, "connected": 2}},
        "enumeration": tables,
        "witnesses": witnesses,
        "fixed_uniform_pole_star": uniform,
        "two_step_fixed_uniform_strict_upper": "1e-24",
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
