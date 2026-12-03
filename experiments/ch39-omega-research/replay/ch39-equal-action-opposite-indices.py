"""Replay the rank-five fixed-path Wilson example with exact arithmetic."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import lcm


BASE = "d94ab855c99fab8971faa754b5e2d63636e21bea"
L = 13
PAIRS = tuple(combinations(range(4), 2))
DIRECTIONS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
STEPS = (*DIRECTIONS, (-1, -1, -1, -1))
FACES = tuple(combinations(range(5), 2))
METRIC = tuple(tuple(int(i == j) - Q(1, 5) for j in range(4)) for i in range(4))
INVERSE = tuple(tuple(int(i == j) + 1 for j in range(4)) for i in range(4))
SHORT = (1, 0, 0, 0, 0, 0)
LONG = (0, 1, -1, 1, -1, 3)
FLUXES = (SHORT, LONG, tuple(-a-b for a, b in zip(SHORT, LONG)),
          SHORT, tuple(-a for a in SHORT))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matrix_product(a, b):
    return tuple(tuple(dot(row, column) for column in zip(*b)) for row in a)


GRAM = tuple(tuple(INVERSE[i][k]*INVERSE[j][l] - INVERSE[i][l]*INVERSE[j][k]
                   for k, l in PAIRS) for i, j in PAIRS)


def scalar(a, b):
    return sum(x*dot(row, b) for x, row in zip(a, GRAM))


def pfaffian(form):
    a, b, c, d, e, f = form
    return a*f - b*e + c*d


def stress(form):
    rows = [[0]*4 for _ in range(4)]
    for (i, j), value in zip(PAIRS, form):
        rows[i][j], rows[j][i] = value, -value
    contraction = matrix_product(matrix_product(rows, INVERSE), tuple(zip(*rows)))
    half_norm = Q(scalar(form, form), 2)
    return tuple(component - half_norm*metric
                 for row, metric_row in zip(contraction, METRIC)
                 for component, metric in zip(row, metric_row))


def flux_pairing(form, d, e):
    return sum(f*(d[i]*e[j] - d[j]*e[i]) for (i, j), f in zip(PAIRS, form))


def orientation_data(sign, weights):
    # The coordinate volume is 1/sqrt(5), so sqrt(5) times Hodge uses
    # the signed complementary rows of the exterior metric without a radical.
    star = tuple(tuple(sign*row_sign*entry for entry in GRAM[index])
                 for index, row_sign in zip(range(5, -1, -1), (1, -1, 1, 1, -1, 1)))
    require(matrix_product(star, star) == tuple(tuple(5*int(i == j) for j in range(6))
                                               for i in range(6)), "S squared")
    duals = tuple(tuple(dot(row, f) for row in star) for f in FLUXES)
    require(duals[0] == tuple(sign*z for z in LONG), "S(u)")
    pfaffians = tuple(sign*pfaffian(f) for f in FLUXES)
    norms = tuple(scalar(f, f) for f in FLUXES)
    mixed = tuple(scalar(f, sf) for f, sf in zip(FLUXES, duals))
    wedge_cross = tuple(sign*(pfaffian(tuple(x+y for x, y in zip(f, sf)))
                              - pfaffian(f) - pfaffian(sf))
                        for f, sf in zip(FLUXES, duals))
    require(pfaffians == (0, 0, 3*sign, 0, 0), "oriented Pfaffians")
    require(norms == wedge_cross == (3, 15, 18, 3, 3), "wedge and norm normalization")
    require(mixed == (0, 0, 30*sign, 0, 0), "Hodge cross terms")
    require(tuple(sign*pfaffian(sf) for sf in duals) == tuple(5*q for q in pfaffians),
            "dual Pfaffians")
    require(tuple(scalar(sf, sf) for sf in duals) == tuple(5*n for n in norms), "dual norms")
    stresses = tuple(stress(f) for f in FLUXES)
    require(tuple(sum(weight*t for weight, t in zip(weights, row)) for row in zip(*stresses))
            == (0,)*16 and any(stresses[0]), "nontrivial stress cancellation")
    for f, sf, tensor in zip(FLUXES, duals, stresses):
        require(stress(sf) == tuple(-5*t for t in tensor), "dual stress coefficient")
        require(stress(tuple(x+y for x, y in zip(f, sf))) == tuple(-4*t for t in tensor),
                "mixed stress coefficient")
    return star, duals, pfaffians, norms, mixed


def filter_value_and_slope(exponent):
    # Numerators of p and (1/i) dp/dtheta in Z[z]/(z^169-1).
    order = L**2
    values, slopes = [0]*order, [0]*order
    for k in range(1-order, order):
        residue = exponent*k % order
        values[residue] += order-abs(k)
        slopes[residue] += k*(order-abs(k))

    def vanishes_at_zeta(coefficients):
        # Phi_169(z) = sum z^(13j). The input degree is at most 168.
        return all(len(set(coefficients[r::L])) == 1 for r in range(L))

    peak = int(exponent % order == 0)
    values[0] -= peak*order**2
    require(vanishes_at_zeta(values) and vanishes_at_zeta(slopes), "native filter jet")
    return peak


def edge_coefficients(site, step, size):
    translation, end = zip(*(divmod(x + d, size) for x, d in zip(site, step)))
    # Twice size squared times the phase coefficient of each F_ij. The
    # flat term eta(step)/size cancels exactly between the connections.
    coefficients = tuple((2*site[i]+step[i])*step[j] - 2*size*translation[i]*end[j]
                         for i, j in PAIRS)
    return end, coefficients


def check_links(size, pair):
    modulus = 2*size**2
    differences = tuple(tuple(tuple(x-y for x, y in zip(f, g))
                              for f, g in zip(witness, FLUXES)) for witness in pair)
    require(all(d % modulus == 0 for witness in differences for f in witness for d in f),
            "flux congruence")
    for site in product(range(size), repeat=4):
        for step in STEPS:
            _, coefficients = edge_coefficients(site, step, size)
            require(all(dot(f, coefficients) % modulus == 0
                        for witness in differences for f in witness), "marked link congruence")

    # Compare coefficient sums for wrapped cycles, including the fifth
    # marked direction. At the origin the retained phase is eta(step).
    toron_turn_coefficients = []
    for step in STEPS:
        site, total = (0,)*4, (0,)*6
        for _ in range(size):
            site, coefficients = edge_coefficients(site, step, size)
            total = tuple(x+y for x, y in zip(total, coefficients))
        require(site == (0,)*4, "toron closure")
        require(all(dot(f, total) % modulus == 0 for witness in differences for f in witness),
                "toron holonomy congruence")
        require(total == tuple(size**2*step[i]*step[j] for i, j in PAIRS),
                "canonical magnetic phase on toron")
        toron_turn_coefficients.append([str(Q(value, modulus)) for value in total])
    return {"links_checked": 5*size**4, "toron_magnetic_coefficients": toron_turn_coefficients}


def witness_case(n, duals, weights):
    m = 2*lcm(n, L)**2
    c, t = 1 + 2*m, m
    parameters = ((c+17*t, -43*t), (c-17*t, 43*t))
    pair, cases = [], []
    for a, b in parameters:
        require((a-1) % m == b % m == 0, "parameter congruence")
        fluxes = tuple(tuple(a*x+b*y for x, y in zip(f, sf)) for f, sf in zip(FLUXES, duals))
        require(tuple(map(sum, zip(*fluxes))) == (0,)*6, "traceless curvature")
        require(all(flux_pairing(f, STEPS[i], STEPS[j]) % L**2
                    == flux_pairing(g, STEPS[i], STEPS[j]) % L**2
                    for f, g in zip(fluxes, FLUXES) for i, j in FACES), "native plaquette roots")
        indices = tuple(pfaffian(f) for f in fluxes)
        norms = tuple(scalar(f, f) for f in fluxes)
        energy = dot(weights, norms)
        require(sum(indices) == 3*(a*a+5*b*b)+42*a*b, "index polynomial")
        require(energy == 1290*(a*a+5*b*b)+1020*a*b, "energy polynomial")
        require(tuple(sum(weight*s for weight, s in zip(weights, row))
                      for row in zip(*(stress(f) for f in fluxes))) == (0,)*16, "witness stress")
        pair.append(fluxes)
        cases.append({"a": a, "b": b, "fluxes": fluxes, "line_indices": indices,
                      "index": sum(indices), "opposite_orientation_index": -sum(indices),
                      "weighted_haar_energy": energy, "unweighted_haar_energy": sum(norms)})
    first, second = cases
    require(first["index"] == 3-1692*m-5496*m*m < 0, "first index sign")
    require(second["index"] == 3+1716*m+1320*m*m > 0, "second index sign")
    require(first["weighted_haar_energy"] == second["weighted_haar_energy"]
            == 1290*c*c+11553240*t*t, "equal weighted densities")
    require(first["unweighted_haar_energy"] - second["unweighted_haar_energy"] == -2304*c*t,
            "distinct unweighted densities")
    grids = {size: check_links(size, pair) for size in sorted({n, L})}
    return {"requested_grid": n, "M": m, "witnesses": cases, "grid_checks": grids}


def main():
    require(matrix_product(METRIC, INVERSE) == DIRECTIONS, "native inverse metric")
    require(tuple(map(sum, zip(*FLUXES))) == (0,)*6, "source determinant")
    face_fluxes = tuple(tuple(flux_pairing(f, STEPS[i], STEPS[j]) for f in FLUXES)
                       for i, j in FACES)
    peaks = tuple(filter_value_and_slope(k) for k in sorted({0, 1, 3, -1, -3}))
    require(peaks == (0, 0, 1, 0, 0), "native peaks")
    counts = tuple(sum(k % L**2 == 0 for k in column) for column in zip(*face_fluxes))
    weights = tuple(17+count**2 for count in counts)
    require(counts == (7, 3, 0, 7, 7) and weights == (66, 26, 17, 66, 66), "filter weights")
    orientations = {}
    for sign in (1, -1):
        star, duals, indices, norms, mixed = orientation_data(sign, weights)
        require(sum(indices) == 3*sign and sum(norms) == 42, "index coefficients")
        require(dot(weights, norms) == 1290 and 2*dot(weights, mixed) == 1020*sign,
                "energy coefficients")
        orientations[sign] = {"S": star, "line_indices": indices, "norms": norms,
                              "mixed_inner_products": mixed,
                              "index_coefficients_a2_ab_b2": (3*sign, 42, 15*sign),
                              "energy_coefficients_a2_ab_b2": (1290, 1020*sign, 6450)}
    _, duals, _, _, _ = orientation_data(1, weights)
    result = {"base_commit": BASE, "path_resolution": L, "fluxes": FLUXES,
              "faces": [(i+1, j+1) for i, j in FACES], "face_fluxes": face_fluxes,
              "filter_counts": counts, "weights": weights, "orientations": orientations,
              "examples": [witness_case(13, duals, weights), witness_case(2, duals, weights)]}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
