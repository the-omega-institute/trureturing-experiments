"""Replay the minimum address-exchange asymmetry at zeta zero 660 with python-flint.

Each symmetric pair contributes to two cells of the joint law and has zero charge.
Each directed cell has unit charge. The stored support and dual potentials certify
the optimum without a numerical optimizer. Address bits are ordered from -1 to +1.
"""
import json
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path

from flint import acb, arb, arb_poly, ctx, fmpq_mat

PRIMES = (2, 3, 5, 7, 11, 13)
ADDRESSES = list(product((-1, 1), repeat=6))
SPIN_A = (745, 144, 0, 0)
SPIN_B = (756, 65, 0, 0)
COST_DEN = 16 * 575761

SYMMETRIC = (
    (0, 35), (0, 48), (0, 58), (1, 20), (2, 16), (2, 37), (3, 20),
    (4, 48), (5, 52), (6, 16), (7, 52), (8, 48), (9, 48), (10, 16),
    (11, 20), (12, 16), (13, 52), (14, 16), (15, 20), (16, 26), (16, 30),
    (16, 31), (16, 40), (16, 42), (16, 44), (16, 52), (16, 60), (17, 52),
    (18, 24), (18, 43), (18, 48), (18, 49), (18, 53), (18, 56), (18, 57),
    (19, 52), (20, 32), (20, 34), (20, 36), (20, 46), (20, 47), (20, 48),
    (20, 50), (20, 62), (21, 52), (22, 48), (25, 48), (27, 33), (28, 37),
    (32, 59), (33, 54), (36, 48), (38, 52), (39, 41), (39, 52), (45, 48),
    (48, 54), (48, 55), (48, 61), (48, 63), (51, 52),
)
DIRECTED = (
    (16, 23), (16, 29), (16, 36), (20, 32), (20, 48), (23, 33), (29, 48),
    (32, 16), (33, 36), (36, 20), (48, 36),
)
DUAL_DEN = 60439
LEFT = (
    415707, -536529, -2726136, -2605258, -1778179, -1536423, -3016686, -3669870, -1060277,
    303387, -2193830, -536529, -3137564, -1713461, -4206399, -2669976, 1842897, -1657301,
    411428, -2189607, 185596, -1947851, -1657301, -2903174, -467588, -1060277, 1185490,
    415707, -2484380, -2959334, -2072952, -2249990, -1245873, -56160, -2782296, -2193886,
    411428, 1842897, -2310485, -1657301, -2903174, 476146, -2129112, -224640, -2726136,
    415707, -2726136, -536529, 0, -2306206, -1124995, -2245767, 1185490, -467588, 476146,
    -1181155, -2245767, -1120772, -56160, 657407, -2193830, -1181155, -415651, 303387,
)
RIGHT = (
    0, -1314870, -3383599, -3625355, -2073008, -2435642, -4036783, -4569089, -1959496, 0,
    -2972171, -1314870, -3915905, -2370924, -5226496, -3448317, 943678, -2314764, 116599,
    -2726192, -713623, -2967948, -2193886, -3681515, -1004173, -1959496, 407149, 0,
    -3625355, -3681515, -3093049, -3028331, -1661580, -471867, -3560637, -2488715, 116599,
    943678, -2605314, -2314764, -3318881, 60439, -3149209, -415707, -3383599, 0, -3504477,
    -1314870, -415707, -2488715, -1782458, -2782352, 407149, -1004173, -60439, -1838618,
    -2549154, -1294723, -471867, 362578, -2972171, -1838618, -1435748, 0,
)
MULTIPLIER = -3454566


def multiply(a, b):
    w, x, y, z = a
    t, u, v, s = b
    return (w*t - x*u - y*v - z*s, w*u + x*t + y*s - z*v,
            w*v - x*s + y*t + z*u, w*s + x*v - y*u + z*t)


def outputs(spin):
    return [multiply(multiply((1, *word[:3]), spin), (1, *(-b for b in word[3:])))
            for word in ADDRESSES]


def prime_means(index):
    height = acb.zeta_zero(index).imag
    return [(height * arb(p).log()).cos() for p in PRIMES]


def address_weights_660():
    means = prime_means(660)
    return [prod(1 + bit*c for bit, c in zip(word, means)) / 64 for word in ADDRESSES]


def certificate():
    if not __debug__:
        raise RuntimeError("Use standard Python execution so every certificate assertion is checked.")
    ctx.prec = 192
    weights = address_weights_660()
    outputs_b = outputs(SPIN_B)
    costs = [[sum(x*y for x, y in zip(a, b)) for b in outputs_b] for a in outputs(SPIN_A)]

    # Integer dual inequalities. Forward accounts for one assigned cell.
    def forward(i, j):
        return (LEFT[i] + RIGHT[j]) * COST_DEN + MULTIPLIER * costs[i][j]

    for i, j in product(range(64), repeat=2):
        assert forward(i, j) <= DUAL_DEN * COST_DEN
    for i in range(64):
        assert forward(i, i) <= 0
    for i, j in combinations(range(64), 2):
        assert forward(i, j) + forward(j, i) <= 0

    # The final columns encode the 64 common marginals and the desired contrast.
    support = [((i, j), (j, i)) for i, j in SYMMETRIC] + [((i, j),) for i, j in DIRECTED]
    count = len(support)
    equations = fmpq_mat(129, count + 65)
    for k, cells in enumerate(support):
        for i, j in cells:
            equations[i, k] += 1
            equations[64 + j, k] += 1
            equations[128, k] += costs[i][j]
        charge = int(k >= len(SYMMETRIC))
        assert sum(forward(i, j) for i, j in cells) == charge * DUAL_DEN * COST_DEN
    for i in range(64):
        equations[i, count + i] = equations[64 + i, count + i] = 1

    equations[128, count + 64] = COST_DEN
    basis, rank = equations.rref()
    assert rank == count and all(basis[k, k] == 1 for k in range(count))
    masses = [sum(arb(basis[k, count + i]) * weights[i] for i in range(64)) for k in range(count)]
    slopes = [basis[k, count + 64] for k in range(count)]
    # Nonnegative masses at both endpoints give a feasible family on the whole interval.
    for target in (arb('-0.000020'), arb('0.000089')):
        assert all(mass + arb(slope) * target > 0 for mass, slope in zip(masses, slopes))
    assert sum(slopes[len(SYMMETRIC):]) * DUAL_DEN == MULTIPLIER
    assert all((j, i) not in DIRECTED for i, j in DIRECTED)
    lower = sum(w * (a + b) for w, a, b in zip(weights, LEFT, RIGHT)) / DUAL_DEN
    upper = sum(masses[len(SYMMETRIC):])
    assert lower.overlaps(upper)
    assert arb('0.0101918362100977429819183931788') < lower
    assert upper < arb('0.0101918362100977429819183931790')
    return lower, upper


PLANE_COORDINATES = tuple(combinations(range(4), 2))
INVISIBLE_SUPPORT = (
    (0, 4), (0, 5), (12, 0), (20, 0), (0, 22), (0, 29), (32, 0),
    (45, 0), (0, 60), (62, 0), (1, 52), (54, 1), (22, 2), (32, 2),
    (2, 52), (3, 33), (50, 3), (4, 52), (5, 54), (5, 55), (16, 6),
    (6, 38), (6, 54), (16, 7), (7, 18), (37, 8), (8, 48), (16, 9),
    (9, 48), (21, 10), (10, 22), (11, 52), (54, 11), (17, 12), (14, 13),
    (13, 52), (14, 18), (21, 14), (15, 52), (54, 15), (16, 20), (21, 16),
    (16, 25), (16, 30), (16, 32), (16, 38), (16, 40), (16, 47), (48, 16),
    (16, 50), (16, 51), (16, 53), (17, 36), (54, 17), (18, 20), (18, 22),
    (24, 18), (50, 18), (54, 18), (19, 48), (52, 19), (20, 48), (20, 52),
    (21, 24), (21, 33), (21, 42), (21, 50), (54, 21), (21, 56), (30, 22),
    (22, 41), (48, 22), (22, 49), (52, 22), (22, 54), (23, 50), (54, 23),
    (23, 63), (24, 27), (25, 52), (38, 26), (26, 48), (47, 27), (27, 48),
    (32, 28), (28, 33), (29, 48), (31, 48), (54, 31), (36, 32), (39, 32),
    (32, 48), (50, 32), (32, 57), (59, 32), (37, 33), (33, 52), (34, 39),
    (34, 48), (54, 34), (61, 34), (35, 50), (52, 35), (35, 59), (36, 50),
    (52, 36), (37, 52), (54, 37), (38, 44), (38, 49), (40, 48), (41, 48),
    (42, 50), (43, 50), (52, 43), (44, 52), (52, 45), (48, 46), (46, 50),
    (52, 48), (53, 48), (48, 58), (60, 48), (49, 52), (54, 50), (57, 50),
    (51, 52), (55, 52), (56, 52), (58, 52), (52, 62), (63, 52), (54, 61),
)


def exterior_coordinates(u, v):
    return [u[i]*v[j] - u[j]*v[i] for i, j in PLANE_COORDINATES]


def apply_columns(columns, vector):
    return [sum(vector[j]*columns[j][i] for j in range(4)) for i in range(4)]


def native_probe_ranks(gates):
    # The common preparation carries the original probe plane span(1,i) to these planes.
    once = [exterior_coordinates(gate[0], gate[1]) for gate in gates]
    assert fmpq_mat(once).rank() == 4
    assert all(row[0] == row[5] == 0 for row in once)
    assert fmpq_mat([once[k] for k in (0, 1, 2, 8)]).rank() == 4
    assert fmpq_mat(once + [[1, 0, 0, 0, 0, 0]]).rank() == 5
    twice = []
    for first, second in ((0, 9), (0, 0), (9, 9), (9, 12), (0, 5), (0, 10)):
        a, b = gates[first][:2]
        twice.append(exterior_coordinates(apply_columns(gates[second], a),
                                          apply_columns(gates[second], b)))
    signs = (-1, 1, -1, -1, -1, -1)
    assert twice == [[256 * sign * int(i == j) for j in range(6)] for i, sign in enumerate(signs)]
    assert 181 * (SPIN_A[0]*SPIN_B[1] - SPIN_A[1]*SPIN_B[0]) == -19 * 575761


def invisible_pairing_masses():
    """Verify the balanced, zero-skew table and return its positive cell masses."""
    if not __debug__:
        raise RuntimeError("Certificate checks require standard Python execution.")
    ctx.prec = 192
    unit_axes = [[int(i == j) for i in range(4)] for j in range(4)]
    gates = list(zip(*(outputs(e) for e in unit_axes)))
    native_probe_ranks(gates)

    def skew(left, right):
        return [sum(a*b - c*d for a, b, c, d in zip(gates[left][i], gates[right][j],
                                                      gates[left][j], gates[right][i]))
                for i, j in PLANE_COORDINATES]

    triangles = []
    for k in (2, 4, 8, 9, 16, 32):
        triangles.append([a+b+c for a, b, c in zip(skew(0, 1), skew(1, k), skew(k, 0))])
    assert fmpq_mat(triangles).det() == -268435456

    support = set(INVISIBLE_SUPPORT)
    count = len(INVISIBLE_SUPPORT)
    assert len(support) == count == 133
    assert all((j, i) not in support for i, j in support)
    # Row/column marginals followed by the six entries of the skew matrix.
    equations = fmpq_mat(134, count + 64)
    for k, (i, j) in enumerate(INVISIBLE_SUPPORT):
        equations[i, k] = equations[64+j, k] = 1
        for component, coefficient in enumerate(skew(i, j)):
            equations[128+component, k] = coefficient
    for i in range(64):
        equations[i, count+i] = equations[64+i, count+i] = 1
    reduced, rank = equations.rref()
    assert rank == count and all(reduced[k, k] == 1 for k in range(count))
    weights = address_weights_660()
    masses = [sum(arb(reduced[k, count+i]) * weights[i] for i in range(64)) for k in range(count)]
    assert min(masses) > arb('0.0000000384')
    return masses


def invisible_pairing():
    """Original calibrated contrast of the all-spin invisible reversal witness."""
    masses = invisible_pairing_masses()
    left, right = outputs(SPIN_A), outputs(SPIN_B)
    contrast = sum(mass * sum(a*b for a, b in zip(left[i], right[j]))
                   for mass, (i, j) in zip(masses, INVISIBLE_SUPPORT)) / COST_DEN
    assert arb('0.38325310') < contrast < arb('0.38325311')
    return contrast


def verify_population_faces():
    """Each row of the JSON gives four corner bits and its directed rational flow."""
    if not __debug__:
        raise RuntimeError("Run with assertions enabled to check the certificate.")
    records = json.loads(Path(__file__).with_name("waist-invisible-face.json").read_text())
    corners = list(product((0, 1), repeat=4))
    assert sorted(tuple(bits) for bits, _ in records) == corners
    unit_axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    gates = list(zip(*(outputs(axis) for axis in unit_axes)))
    directions = set()
    for corner, cells in records:
        outgoing = [Fraction(0) for _ in ADDRESSES]
        incoming = outgoing.copy()
        skew = [Fraction(0) for _ in PLANE_COORDINATES]
        occupied = set()
        for i, j, value in cells:
            assert 0 <= i < 64 and 0 <= j < 64 and i != j
            assert (i, j) not in occupied and (j, i) not in directions
            mass = Fraction(value)
            assert mass > 0
            occupied.add((i, j))
            directions.add((i, j))
            outgoing[i] += mass
            incoming[j] += mass
            for index, (a, b) in enumerate(PLANE_COORDINATES):
                forward = sum(x*y for x, y in zip(gates[i][a], gates[j][b]))
                backward = sum(x*y for x, y in zip(gates[i][b], gates[j][a]))
                skew[index] += mass * (forward - backward)
        expected = []
        for word in ADDRESSES:
            if word[2] == word[5] == 1:
                signs = (word[0], word[1], word[3], word[4])
                expected.append(Fraction(prod(2 + s*k for s, k in zip(signs, corner)), 256))
            else:
                expected.append(Fraction(0))
        assert outgoing == incoming == expected and sum(expected) == 1
        assert not any(skew)
    return len(records), len(directions)


def largest_address_obstruction():
    """Enclose the Haar mass on which an address has probability above one third."""
    ctx.prec = 128
    bins = 32768
    log_two = arb(2).log()
    threshold = (bins * (6 - arb(3).log()/log_two)).floor().unique_fmpz()
    assert threshold is not None
    cdf = [arb(0)]
    for k in range(1, bins):
        cdf.append(2*((k*log_two/bins).exp()-1).asin()/arb.pi())
    cdf.append(arb(1))
    probabilities = arb_poly([hi-lo for lo, hi in zip(cdf, cdf[1:])])
    totals = (probabilities**6).coeffs()
    assert sum(totals).contains(1)
    first = int(threshold) + 1
    lower = sum(totals[first:])
    upper = lower + sum(totals[first-6:first])
    assert lower > arb("0.34751774") and upper < arb("0.34761340")
    return lower, upper


def finite_population_window():
    ctx.prec = 128
    half, third = arb(1)/2, arb(1)/3
    sufficient, excluded = [], []
    for index in range(593, 707):
        means = [abs(c) for c in prime_means(index)]
        assert all(c < half or c > half for c in means)
        hit = all(sum(c < half for c in group) >= 2 for group in (means[:3], means[3:]))
        largest = prod(1+c for c in means)/64
        assert largest < third or largest > third
        if hit:
            sufficient.append(index)
        if largest > third:
            excluded.append(index)
    assert sufficient == [598, 605, 619, 631, 633, 646, 655, 675, 689, 695]
    assert len(excluded) == 29 and not set(sufficient).intersection(excluded)
    assert 660 not in sufficient and 660 not in excluded
    return len(sufficient), len(excluded), 114-len(sufficient)-len(excluded)


if __name__ == '__main__':
    lower, upper = certificate()
    print("Minimum TV(P, transpose(P)), dual and primal enclosures:")
    print(lower.str(36))
    print(upper.str(36))
    print("All-spin reversal witness, original calibrated contrast:", invisible_pairing().str(24))
    print("Population face corners and distinct directed cells:", verify_population_faces())
    print("Largest-address obstruction, lower and upper enclosures:", largest_address_obstruction())
    print("593–706, sufficient / excluded / unresolved by these two tests:", finite_population_window())
