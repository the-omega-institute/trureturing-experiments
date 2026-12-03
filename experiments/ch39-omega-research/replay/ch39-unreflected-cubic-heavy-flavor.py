"""Uniform Q3 heavy-column bound by Laurent coefficients and Arb balls."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


SOURCE_COMMIT = "7badc8183762647835a77b384e02cd71df8c2822"
GRAPH_FILE = "ch39-shell-clock-holonomy.py"
GRAPH_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
CHARGES = (-4, 2)
ORIGIN = (0, 0)
HEAVY = 2
SIZE = 3


def require(condition, name):
    if not condition:
        raise ArithmeticError(f"Unverified: {name}")


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for key, value in polynomial.items():
            result[key] = result.get(key, 0) + value
    return result


def multiply(left, right):
    result = {}
    for (a, b), x in left.items():
        for (c, d), y in right.items():
            key = (a+c, b+d)
            result[key] = result.get(key, 0) + x*y
    return result


def scale(factor, polynomial):
    return {key: factor*value for key, value in polynomial.items()}


def magnitude(polynomial):
    return sum((abs(value) for value in polynomial.values()), arb(0))


def length(bounds):
    return sum((bound**2 for bound in bounds), arb(0)).sqrt()


def graph_and_frame():
    graph_path = Path(__file__).with_name(GRAPH_FILE)
    require(sha256(graph_path.read_bytes()).hexdigest() == GRAPH_SHA256, "graph source hash")
    graph = run_path(str(graph_path))
    sites, edges, _ = graph["build"]()
    require(len(sites) == 19 and len(edges) == 270, "source graph size")
    live = [i for i, site in enumerate(sites) if site != graph["POLE"]]
    where = {site_index: j for j, site_index in enumerate(live)}
    rotation = [where[sites.index(sites[i][1:] + sites[i][:1])] for i in live]
    image = [sites.index(site[1:] + site[:1]) for site in sites]
    require(all(edges.get((image[i], image[j])) == value
                for (i, j), value in edges.items()), "oriented rotation")
    degree = Counter(i for i, _ in edges)

    # Exact coefficients a + b*omega for three projected vectors, before
    # dividing by 3 for the projector or by the norm for the frame.
    powers = ((1, 0), (-1, -1), (0, 1))
    profiles = []
    for positive, negative, eigenvalue in ((0, 2, 11), (9, 10, 17), (6, None, 19)):
        column = [(0, 0)] * len(live)
        for a, b in powers:
            column[positive] = (a, b)
            positive = rotation[positive]
            if negative is not None:
                column[negative] = (-a, -b)
                negative = rotation[negative]
        for row, i in enumerate(live):
            for part in range(2):
                value = degree[i]*column[row][part] - sum(
                    column[j][part] for j, source in enumerate(live) if (source, i) in edges
                )
                require(value == eigenvalue*column[row][part], "neutral spectral band")
        profiles.append(column)

    norms_squared = [sum(a*a-a*b+b*b for a, b in col) for col in profiles]
    require(norms_squared == [6, 6, 3], "projected seed norms")
    require(all(sum(col[i] != (0, 0) for col in profiles) <= 1
                for i in range(len(live))), "disjoint frame supports")
    sqrt3 = arb(3).sqrt()
    omega = acb(-arb(1)/2, sqrt3/2)
    frame = [[(a + b*omega)/arb(norm).sqrt() for a, b in col]
             for col, norm in zip(profiles, norms_squared)]
    vertex = [-5*(a + b*omega) for a, b in profiles[HEAVY]]
    on_site = [i for i, coeffs in enumerate(profiles[HEAVY]) if coeffs != (0, 0)]

    # Initialize with the full graph degrees and then restrict non-diagonal terms.
    hops = [[(j, 0, 0, acb(degree[i]))] for j, i in enumerate(live)]
    for (source, target), (a, b, (u, v)) in edges.items():
        if source in where and target in where:
            unit = acb(u, sqrt3*v)/arb(u*u + 3*v*v).sqrt()
            hops[where[target]].append((where[source], a, b, unit))
    return frame, vertex, on_site, hops


def propagate(hopping, inputs):
    result = []
    for column in inputs:
        result.append([
            add(*(multiply({exponent: weight}, column[source])
                  for source, exponent, weight in row))
            for row in hopping
        ])
    return result


def dressed_frame(frame, hops, charge):
    hopping = [[(source, (charge*a, charge*b), weight if j == 0 else -(weight**charge))
                for j, (source, a, b, weight) in enumerate(row)]
               for row in hops]
    original = [[{ORIGIN: value} for value in col] for col in frame]
    first = propagate(hopping, original)
    second = propagate(hopping, first)
    return original, first, second


def masses():
    frame, vertex, on_site, hops = graph_and_frame()
    left = dressed_frame(frame, hops, 1)
    matrices = {}
    for charge in CHARGES:
        right = dressed_frame(frame, hops, charge)
        matrices[charge] = [
            [add(*(scale(vertex[site], multiply(left[k][i][site], right[2-k][j][site]))
                   for site in on_site for k in range(3)))
             for j in range(SIZE)]
            for i in range(SIZE)
        ]
    return matrices


def subtract(left, right):
    return add(left, scale(-1, right))


def tail_magnitude(polynomial):
    return magnitude({key: value for key, value in polynomial.items() if key != ORIGIN})


def product_difference_bound(a, b, c, d, averaged):
    bound = magnitude(subtract(multiply(a, b), multiply(c, d)))
    if averaged:
        # Cauchy–Schwarz bounds every covariance by the two tail norms.
        bound += tail_magnitude(a)*tail_magnitude(b) + tail_magnitude(c)*tail_magnitude(d)
    return bound


def bounds(matrices, averaged):
    diagonal = {q: m[HEAVY][HEAVY] for q, m in matrices.items()}
    pivot_lower = {}
    light_norm = {}
    defect_norm = {}
    line_error = {}
    for charge, matrix in matrices.items():
        pivot = diagonal[charge]
        lower = abs(pivot[ORIGIN]) - tail_magnitude(pivot)
        require(lower > 0, f"nonzero heavy pivot for q={charge}")
        pivot_lower[charge] = lower
        light_norm[charge] = length(
            magnitude(matrix[i][j]) for i, j in product(range(SIZE), range(HEAVY))
        ) / lower
        defect = length(
            product_difference_bound(matrix[i][j], pivot, matrix[i][HEAVY], matrix[HEAVY][j],
                                     averaged)
            for i, j in product(range(HEAVY), repeat=2)
        ) / lower**2
        require(defect < 1, f"heavy squared-singular-value gap for q={charge}")
        defect_norm[charge] = defect
        line_error[charge] = defect * light_norm[charge] / (1-defect**2)

    up, down = CHARGES
    column_distance = length(
        product_difference_bound(
            subtract(matrices[down][i][HEAVY], matrices[up][i][HEAVY]), diagonal[up],
            matrices[up][i][HEAVY], subtract(diagonal[down], diagonal[up]), averaged
        )
        for i in range(HEAVY)
    ) / (pivot_lower[up]*pivot_lower[down])
    return pivot_lower, light_norm, defect_norm, line_error, column_distance


def check_limit(ball, decimal, kind, label):
    limit = arb(decimal)
    if kind == "lower":
        require(ball > limit, label)
    else:
        require(ball < limit, label)
    return decimal


def certify(matrices, averaged):
    pivot, light, defect, error, distance = bounds(matrices, averaged)
    if averaged:
        defect_limits = ("0.024", "0.021")
        error_limits = ("0.003142", "0.002196")
        distance_limit = "0.003490"
        mixing_limit = "0.00884"
    else:
        defect_limits = ("0.008511", "0.007077")
        error_limits = ("0.001132", "0.000788")
        distance_limit = "0.002113"
        mixing_limit = "0.00404"

    sector_results = {}
    for q, p, c, d, e in zip(CHARGES, ("4825", "4874"), ("0.133", "0.112"),
                             defect_limits, error_limits):
        sector_results[str(q)] = {
            "heavy_entry_strict_lower": check_limit(pivot[q], p, "lower", f"heavy entry {q}"),
            "normalized_light_columns_frobenius_upper": check_limit(
                light[q], c, "upper", f"light columns {q}"),
            "normalized_rank_one_defect_frobenius_upper": check_limit(
                defect[q], d, "upper", f"rank one defect {q}"),
            "left_line_error_upper": check_limit(error[q], e, "upper", f"left line {q}"),
        }
    return {
        "sectors": sector_results,
        "pivot_normalized_column_difference_upper": check_limit(
            distance, distance_limit, "upper", "column difference"),
        "heavy_mixing_strict_upper": check_limit(
            distance + sum(error.values()), mixing_limit, "upper", "heavy mixing"),
    }


def main():
    ctx.prec = 128
    matrices = masses()
    result = {
        "arithmetic": "Arb outward-rounded balls",
        "working_precision_bits": ctx.prec,
        "source_commit": SOURCE_COMMIT,
        "graph_sha256": GRAPH_SHA256,
        "left_charge": 1,
        "right_charges": list(CHARGES),
        "torus_pointwise": certify(matrices, averaged=False),
        "common_probability_average_of_mass_matrices": certify(matrices, averaged=True),
        "quark_reference_strict_lower": "0.035",
    }
    reference = arb(result["quark_reference_strict_lower"])
    for key in ("torus_pointwise", "common_probability_average_of_mass_matrices"):
        require(arb(result[key]["heavy_mixing_strict_upper"]) < reference,
                f"separation from the reference for {key}")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
