"""Certify the 34th-zero Wilson inertias and enumerate bounded SU(3) color powers."""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "GOTO_NUM_THREADS"):
    os.environ[variable] = "1"

from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx


SIDE = 13
SHAPE = (4, 4, 3, 3)
STEPS = tuple(tuple(int(j == i) for j in range(4)) for i in range(4)) + ((-1,) * 4,)
BOUND = 16
HEIGHT_HASH = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
FREE_HALF = 2 * SIDE**4
SCALE = 10**12

# Name, 6Y, weak weights, and the exponent multiplier for the color weight.
REPRESENTATIONS = (
    ("Q", 1, (1, -1), 1),
    ("L", -3, (1, -1), 0),
    ("u^c", -4, (0,), -1),
    ("d^c", 2, (0,), -1),
    ("e^c", 6, (0,), 0),
)


def read_clock():
    raw = Path(__file__).with_name("ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(raw).hexdigest() == HEIGHT_HASH
    code = int.from_bytes(raw[12 * 33:12 * 34], "big")
    height = arb(2 * code, 1) / 2**81
    zero = acb.zeta_zero(34)
    assert zero.real == arb(1) / 2 and height.contains(zero.imag)
    angles = [(1 - arb(chord) / 1734).acos() for chord in (244, 724, 804)]
    return code, [(angle - angles[0]) * height for angle in angles[1:]]


def shift(site, direction):
    return tuple((x + dx) % SIDE for x, dx in zip(site, STEPS[direction]))


def addresses(angles):
    box = set(product(*(range(dimension) for dimension in SHAPE)))
    edges = {}
    for site in sorted(box):
        x, y, z, w = site
        for direction, pair in enumerate(((-y, 0), (x, 0), (0, w), (0, -z))):
            if pair != (0, 0) and shift(site, direction) in box:
                edges[site, direction] = pair
    assert len(edges) == 290
    for start in product(range(SIDE), repeat=4):
        site = start
        sum_p = sum_q = 0
        for direction in range(4):
            p, q = edges.get((site, direction), (0, 0))
            sum_p, sum_q = sum_p + p, sum_q + q
            site = shift(site, direction)
        assert shift(site, 4) == start
        if sum_p or sum_q:
            edges[site, 4] = -sum_p, -sum_q
    sites = sorted({endpoint for site, d in edges for endpoint in (site, shift(site, d))})
    assert (len(edges), len(sites)) == (425, 259)

    start = (0, 0, 0, 0)
    boundary = ((start, 0, 1), (shift(start, 0), 1, 1),
                (shift(start, 1), 0, -1), (start, 1, -1))
    p, q = (sum(sign * edges.get((site, d), (0, 0))[i] for site, d, sign in boundary)
            for i in range(2))
    assert (p, q) == (2, 0)
    curvature_margin = min(
        abs(acb(0, power * (p * angles[0] + q * angles[1])).exp() - 1).lower()
        for power in range(1, 2 * BOUND + 1)
    )
    assert curvature_margin > arb(2) / 25
    return edges, sites


def spin():
    pauli = [acb_mat([[0, 1], [1, 0]]), acb_mat([[0, -1j], [1j, 0]]),
             acb_mat([[1, 0], [0, -1]])]
    eye2 = acb_mat([[1, 0], [0, 1]])
    eye4 = acb_mat(np.eye(4, dtype=int).tolist())
    gamma5 = acb_mat(np.diag([1, 1, -1, -1]).tolist())
    hops = []
    for direction, row in enumerate(((1, 1, 1), (1, -1, -1), (-1, 1, -1),
                                     (-1, -1, 1), (0, 0, 0))):
        time_component = (-1 if direction < 4 else 4) / (2 * arb(5).sqrt())
        upper = eye2 * time_component + acb(0, 1) * sum(
            (p * k for p, k in zip(pauli, row)), acb_mat(2, 2)) / 2
        gamma = acb_mat(4, 4)
        for s, t in product(range(2), repeat=2):
            gamma[s, 2 + t] = upper[s, t]
            gamma[2 + t, s] = upper[s, t].conjugate()
        hops.append(gamma5 * (gamma - eye4) / 2)
    return gamma5, hops


def free_green(sites, gamma5, hops):
    roots = [acb(0, 2 * arb.pi() * j / SIDE).exp() for j in range(SIDE)]
    coefficients = [gamma5] + [acb(0, 1) * (hop - hop.conjugate().transpose())
                                for hop in hops]
    entries = []
    for k in product(range(SIDE), repeat=4):
        phases = [roots[j % SIDE] for j in (*k, -sum(k))]
        scalar = arb(61) / 40 - sum(z.real for z in phases)
        sines = [z.imag for z in phases]
        total = sum(sines)
        square = scalar * scalar + sum(v * v for v in sines) - total * total / 5
        assert square > arb(1) / 100
        entries.extend(value / square for value in (scalar, *sines))
    # Four separable, normalized inverse transforms. A cyclic axis rotation
    # after each transform puts the next momentum axis first.
    transform = acb_mat([[roots[i * j % SIDE] / SIDE for j in range(SIDE)]
                         for i in range(SIDE)])
    for _ in range(4):
        data = transform * acb_mat(SIDE, SIDE**3 * 6, entries)
        entries = [data[a, 6 * ((b * SIDE + c) * SIDE + d) + f]
                   for b, c, d, a in product(range(SIDE), repeat=4) for f in range(6)]

    size = 4 * len(sites)
    green = acb_mat(size, size)
    blocks = {}
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple((a - b) % SIDE for a, b in zip(x, y))
            if delta not in blocks:
                a, b, c, d = delta
                start = 6 * (((a * SIDE + b) * SIDE + c) * SIDE + d)
                blocks[delta] = sum((coeff * entries[start + k]
                                     for k, coeff in enumerate(coefficients)), acb_mat(4, 4))
            for s, t in product(range(4), repeat=2):
                green[4 * i + s, 4 * j + t] = blocks[delta][s, t]
    return green


def inf_norm(matrix):
    return max(sum(abs(value) for value in row).upper() for row in matrix.tolist())


def inverse_certificate(green):
    candidate = np.linalg.inv(np.array(green.tolist(), dtype=complex))
    inverse = acb_mat(((candidate + candidate.conj().T) / 2).tolist())
    residual = -(green * inverse)
    for i in range(green.nrows()):
        residual[i, i] += 1
    norm = inf_norm(residual)
    assert norm < arb(1) / 10**8
    error = inf_norm(inverse) * norm / (1 - norm)
    assert error < arb(1) / 10**6
    return inverse, error


def shifted_congruence(matrix, error, values, vectors):
    # Eigensolver output only nominates subspaces. Both shifted forms must
    # pass interval diagonal dominance before the inertia is accepted.
    size = matrix.nrows()
    counts = [int(np.count_nonzero(sign * values > 0)) for sign in (-1, 1)]
    if sum(counts) != size:
        return None
    minimum = float(np.min(np.abs(values)))
    for decade in range(9):
        proposed = 10.0**(-decade)
        if proposed >= minimum / 2:
            continue
        gap = arb(10)**(-decade)
        if not gap > error:
            return None
        for sign in (-1, 1):
            if not any(sign * values > 0):
                continue
            basis = acb_mat(vectors[:, sign * values > 0].tolist())
            shifted = matrix * sign
            for j in range(size):
                shifted[j, j] -= gap
            form = basis.conjugate().transpose() * (shifted * basis)
            rows = form.tolist()
            if not all(row[i].real > sum(abs(v) for j, v in enumerate(row) if j != i)
                       for i, row in enumerate(rows)):
                break
        else:
            return counts, gap - error
    return None


def defect(base, hops, links, angles, power):
    matrix = base * 1
    changes = {}
    for i, j, direction, p, q in links:
        key = direction, p, q
        if key not in changes:
            phase = acb(0, power * (p * angles[0] + q * angles[1])).exp()
            changes[key] = hops[direction] * (phase - 1)
        change = changes[key]
        for s, t in product(range(4), repeat=2):
            matrix[i + s, j + t] += change[s, t]
            matrix[j + t, i + s] += change[s, t].conjugate()
    return matrix


def full_inertia(counts, free_counts):
    return [FREE_HALF + n - n0 for n, n0 in zip(counts, free_counts)] + [0]


def index_requirements(r):
    items = {}
    for name, charge, weak, color in REPRESENTATIONS:
        assert all((charge + weight) % 2 == 0 for weight in weak)
        items[name] = tuple(abs(color * r + (charge + weight) // 2) for weight in weak)
    assert items == {"Q": (abs(r + 1), abs(r)), "L": (1, 2),
                     "u^c": (abs(r + 2),), "d^c": (abs(1 - r),), "e^c": (3,)}
    return items


def enumerate_colors(indices):
    charges = range(-BOUND, BOUND + 1)
    triples = sorted((t for t in combinations_with_replacement(charges, 3) if sum(t) == 0),
                     key=lambda t: (max(map(abs, t)), t))
    ordered = {(a, b, -a - b) for a, b in product(charges, repeat=2) if -a - b in charges}
    assert {tuple(sorted(t)) for t in ordered} == set(triples)
    assert set(indices) == {k for r in charges for terms in index_requirements(r).values()
                            for k in terms}
    values = {}
    for r in charges:
        values[r] = {name: sum(indices[k] for k in terms) if all(
            indices[k] is not None for k in terms) else None
            for name, terms in index_requirements(r).items()}
    counts = {"excluded": 0, "certified": 0, "undecided": 0}
    histogram = {}
    solutions, undecided = [], []
    for triple in triples:
        reads = [index for r in triple for index in values[r].values()]
        if any(index is not None and index != 3 for index in reads):
            status = "excluded"
        elif None in reads:
            status = "undecided"
            undecided.append(triple)
        else:
            status = "certified"
            solutions.append(triple)
        counts[status] += 1
        maximum = max(map(abs, triple))
        histogram[maximum] = histogram.get(maximum, 0) + 1
    passing_r = [r for r in charges if all(value == 3 for value in values[r].values())]
    print(json.dumps(dict(bound=BOUND, ordered=len(ordered), weyl=len(triples),
                          by_max=histogram, counts=counts, single_color=passing_r,
                          solutions=solutions, undecided=undecided,
                          minimum_certified=max(map(abs, solutions[0])) if solutions else None)),
          flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires interval assertions")
    ctx.threads = 1
    ctx.prec = 160
    code, angles = read_clock()
    ctx.prec = 128
    edges, sites = addresses(angles)
    gamma5, hops = spin()
    base, error = inverse_certificate(free_green(sites, gamma5, hops))
    offsets = {site: 4 * i for i, site in enumerate(sites)}
    links = [(offsets[x], offsets[shift(x, d)], d, p, q) for (x, d), (p, q) in edges.items()]
    print(json.dumps(dict(zero=34, height_code=code, height_sha256=HEIGHT_HASH, edges=len(edges),
                          sites=len(sites), first_plaquette=[2, 0],
                          holonomy_separation_lower="2/25", scale=SCALE)), flush=True)

    values, vectors = np.linalg.eigh(np.array(base.tolist(), dtype=complex))
    free = shifted_congruence(base, error, values, vectors)
    assert free is not None and free[0] == [518, 518]
    free_counts = free[0]
    print(json.dumps(dict(power=0, schur=free_counts, inertia=[FREE_HALF, FREE_HALF, 0],
                          index=0, full_gap_ticks=SCALE // 10)), flush=True)
    indices = {0: 0}
    for power in range(1, BOUND + 3):
        matrix = defect(base, hops, links, angles, power)
        values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
        certificate = shifted_congruence(matrix, error, values, vectors)
        if certificate is None:
            indices[power] = None
            row = dict(power=power, index=None, inertia=None,
                       trial_schur=[int(np.count_nonzero(sign * values > 0))
                                    for sign in (-1, 1)])
        else:
            counts, gap = certificate
            inertia = full_inertia(counts, free_counts)
            indices[power] = inertia[0] - FREE_HALF
            # Support resolvent with ||H0^-1|| < 10 and ||defect|| <= 20.
            full_gap = 1 / (10 + 100 * (20 + 400 / gap))
            ticks = int((full_gap * SCALE).lower().fmpq().floor())
            assert ticks > 0 and arb(ticks) / SCALE < full_gap
            row = dict(power=power, schur=counts, inertia=inertia,
                       index=indices[power], full_gap_ticks=ticks)
        print(json.dumps(row), flush=True)
    assert [indices[k] for k in range(4)] == [0, 3, 0, 3]
    enumerate_colors(indices)


if __name__ == "__main__":
    main()
