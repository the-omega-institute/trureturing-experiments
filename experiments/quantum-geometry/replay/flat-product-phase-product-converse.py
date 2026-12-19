"""Exact full-record converse for the balanced local product law."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, gcd, lcm, prod
import sys

PORTS = range(5)
FIXTURES = tuple(product((-1, 1), repeat=4))
EDGE_SETTINGS = {
    ((1, 2), (2, 3)): (4, 0),
    ((0, 3), (1, 4)): (4, 0),
    ((1, 3), (2, 4)): (2, 3),
    ((0, 2), (1, 3)): (1, 2),
    ((2, 3), (3, 4)): (0, 1),
    ((0, 1), (1, 2)): (3, 4),
}
REGISTRY = tuple(EDGE_SETTINGS)
RAW_PORTS = tuple(product(PORTS, repeat=2))

A, D = F(14, 125), F(6, 125)
N1, N2 = F(21, 25), F(17, 25)
ERASURE_SHIFT = F(346853, 10**12)
DEFECT = ERASURE_SHIFT / 4800
REF_RADIUS = F(56, 10**6)
REF_RISK = F(12503851340667061, 250000000000000000)
TARGET = F(1, 20)
HORIZON = 279
OLD_RADII = (5440777602, 5440777600)
TRIALS = (*OLD_RADII, 5440770389, 5440770388)
EXPECTED_MARGIN_FLOORS = {
    5440777602: 697966071,
    5440777600: 697772555,
    5440770389: 41466,
    5440770388: -55294,
}
OPTIMAL_CUTOFF_COUNTS = (36, 34, 172, 13, 24)
# Raw TV is units/10**16. The other columns are the strict lower
# endpoints for 10**21 times the reference gap and transferred margin.
OPTIMAL_TRIALS = (
    (544077037889, -332227, -332146),
    (544077037890, 635388, 635233),
)
ALLOCATIONS = (F(0), F(1, 3), F(1, 2), F(1))
U5 = (F(1, 5),) * 5


def basis(mid):
    # Entries are (coordinate, real, imaginary) before normalization.
    output = [(((mid, 1, 0),), (mid,), 0)]
    for step in (1, 2):
        lo, hi = sorted(((mid - step) % 5, (mid + step) % 5))
        output.extend((((lo, 1, 0), (hi, 0, sign)), (lo, hi), sign)
                      for sign in (-1, 1))
    return output

def density(fixture):
    x, y, c, z = fixture
    matrix = {(u, u): F(1, 25) for u in RAW_PORTS}
    for ((a, b), (p, q)), mark in zip(REGISTRY, (x, y, x*c, y*c, c, z)):
        for left, right, factor in (((a, p), (b, q), 1), ((a, q), (b, p), -1)):
            matrix[left, right] = matrix[right, left] = F(2 * factor * mark, 125)
    return matrix

def born(matrix, alice, bob):
    vector = {(a, b): (ar*br - ai*bi, ar*bi + ai*br)
              for (a, ar, ai), (b, br, bi) in product(alice, bob)}
    return sum(matrix.get((u, v), 0) * (ur*vr + ui*vi)
               for (u, (ur, ui)), (v, (vr, vi)) in product(vector.items(), repeat=2)
               ) / len(vector)

def total_variation(a, b):
    return sum(abs(x-y) for x, y in zip(a, b)) / 2

def marginals(row):
    return (tuple(sum(row[5*a+b] for b in PORTS) for a in PORTS),
            tuple(sum(row[5*a+b] for a in PORTS) for b in PORTS))

def reset(radius, i):
    width = 2 if i == 4 else 1
    r = 125*radius / (4*width)
    assert 0 < r < 1
    return tuple(tuple((1-r)*(u == a) + r/5 for u in PORTS) for a in PORTS)

def sign_swap(radius, i, allocation):
    # The singleton settings each use the sole supported rectangle.
    # At Alice setting 4, apply allocation[0] to edge 12 and allocation[1] to edge 03.
    swap = {}
    settings = basis(i)
    for edges, (a_setting, _) in EDGE_SETTINGS.items():
        if a_setting == i:
            a, b = [port for port, (_, support, _) in enumerate(settings)
                    if support == edges[0]]
            share = allocation[REGISTRY.index(edges)] if i == 4 else 1
            weight = 125 * radius * share / 8
            swap[a], swap[b] = (b, weight), (a, weight)
    matrix = []
    for a in PORTS:
        other, weight = swap.get(a, (a, F(0)))
        matrix.append(tuple((1-weight)*(u == a) + weight*(u == other) for u in PORTS))
    return tuple(matrix)

def transition(local, *, bistochastic=True):
    joint = tuple(tuple(local[a][u]*(b == v) for u, v in RAW_PORTS)
                  for a, b in RAW_PORTS)
    for a, b in RAW_PORTS:
        row = joint[5*a+b]
        assert min(row) >= 0 and sum(row) == 1
        assert marginals(row) == (local[a], tuple(int(b == v) for v in PORTS))
    if bistochastic:
        assert all(sum(r[n] for r in joint) == 1 for n in range(25))
    return joint

def apply(row, joint):
    return tuple(sum(p*t for p, t in zip(row, col) if t) for col in zip(*joint))

def call(q, p, threshold):
    return sum(max(0, pi - threshold * qi) for qi, pi in zip(q, p))


def reference(k):
    erased = ERASURE_SHIFT * (1 if k == 1 else F(17, 21))
    active_survival = 1 - erased / (k * (A + D))
    return (active_survival * (k * A - REF_RADIUS),
            active_survival * (k * D + REF_RADIUS), 1 - k * (A + D) + erased)


def fine_pair(radius, k, alpha=F(1, 2)):
    if k == 0:
        return (F(1),), (F(1),)
    p = reference(k)
    if k == 1:
        return (A - radius, D + radius, N1), p
    return ((A - alpha * radius, D + alpha * radius,
             A - (1 - alpha) * radius, D + (1 - alpha) * radius, N2),
            (p[0] / 2, p[1] / 2, p[0] / 2, p[1] / 2, p[2]))


def calls_dominate(winner, *others):
    knots = {pi / qi for q, p in (winner, *others) for qi, pi in zip(q, p)}
    assert all(call(*winner, t) >= call(*other, t) for t in knots for other in others)


def compare(radius):
    singleton = fine_pair(radius, 1)
    double = fine_pair(radius, 2)
    extreme = fine_pair(radius, 2, F(1))
    idle = fine_pair(radius, 0)
    q1, p1 = singleton
    q2, p2 = double
    n = p1[2] / q1[2]
    assert n == p2[4] / q2[4]
    assert call(*double, n) - call(*singleton, n) == DEFECT
    lo, hi = n - DEFECT / A, n + DEFECT / D
    a1, d1 = p1[0] / q1[0], p1[1] / q1[1]
    a2, d2 = p2[0] / q2[0], p2[1] / q2[1]
    assert a1 < a2 < lo < n < hi < d2 < d1
    q = (q1[0], A, N2, D, q1[1])
    ratios = (a1, lo, n, hi, d1)
    p = tuple(u * v for u, v in zip(q, ratios))
    symmetric_join = (q, p)
    old_p = (p1[0] - DEFECT, p1[1] + DEFECT, p1[2])
    old = q1, old_p
    pairs = (singleton, double, extreme, idle, symmetric_join, old)
    assert all(sum(q) == sum(p) == 1 and min(q + p) > 0 for q, p in pairs)
    knots = {pi / qi for qa, pa in pairs for qi, pi in zip(qa, pa)}
    assert all(call(*symmetric_join, t) == max(call(*pair, t) for pair in
                                              (singleton, double, idle)) for t in knots)
    # A candidate attaining the join at an interval midpoint must agree
    # with it throughout that interval, since the affine difference is
    # nonnegative at both endpoints and vanishes at the midpoint.
    ordered_knots = sorted(knots)
    assert all(call(*symmetric_join, t) == max(call(*pair, t) for pair in
                                              (singleton, double, idle))
               for left, right in zip(ordered_knots, ordered_knots[1:])
               for t in ((left + right) / 2,))
    calls_dominate(old, symmetric_join)
    calls_dominate(extreme, singleton, double, idle)
    assert all(call(*fine_pair(radius, 2, F(0)), t) == call(*extreme, t) for t in knots)
    old_gap = call(*extreme, n) - call(*old, n)
    assert old_gap > 0 and call(*symmetric_join, n) == call(*old, n)
    return symmetric_join, extreme, old, old_gap


def replay(radius):
    tables = {alpha: tuple(transition(sign_swap(radius, i, (alpha, 1 - alpha)))
                           for i in PORTS) for alpha in ALLOCATIONS}
    resets = tuple(transition(reset(radius, i)) for i in PORTS)
    ref = tuple(transition(reset(REF_RADIUS, i)) for i in PORTS)
    counts, marks = Counter(), Counter()
    digest = sha256()
    for fixture in FIXTURES:
        matrix = density(fixture)
        x, y, c, z = fixture
        signs = dict(zip(REGISTRY, (x, y, x*c, y*c, c, z)))
        for i, j in product(PORTS, repeat=2):
            labels = tuple(product(basis(i), basis(j)))
            live = tuple(edge for edge in REGISTRY if EDGE_SETTINGS[edge] == (i, j))
            k = len(live)
            nominal = tuple(born(matrix, a, b) for (a, _, _), (b, _, _) in labels)
            edges = tuple((a, b) for (_, a, _), (_, b, _) in labels)
            scores = tuple(-s*t*signs.get((a, b), 0) for (_, a, s), (_, b, t) in labels)
            assert nominal == tuple(F(5 + 2*s, 125) for s in scores)
            assert marginals(nominal) == (U5, U5) and sum(nominal) == 1
            assert all(edge in live for edge, score in zip(edges, scores) if score)
            neutral_group = 2 * k
            groups = tuple(2 * live.index(edge) + (score < 0) if score else neutral_group
                           for edge, score in zip(edges, scores))
            widths = (2,) * neutral_group + (25 - 4 * k,)
            assert Counter(groups) == dict(enumerate(widths))
            raw_ref = apply(nominal, ref[i])
            assert total_variation(nominal, raw_ref) == (REF_RADIUS if k else 0)
            assert marginals(raw_ref) == (U5, U5) and sum(raw_ref) == 1
            _, p = fine_pair(radius, k)
            # The erasure uses only setting and port membership, which is
            # equivalent to a nonzero score for all allowed sign fixtures.
            active = tuple(edge in live for edge in edges)
            assert active == tuple(bool(score) for score in scores)
            lost = p[-1] - F(25 - 4*k, 25)
            survival = 1 - lost / (k * (A + D)) if k else F(1)
            assert 0 < survival <= 1
            removed = sum((1 - survival) * mass
                          for mass, is_live in zip(raw_ref, active) if is_live)
            assert lost == removed
            erased = tuple(mass * survival if is_live else mass + lost / widths[-1]
                           for mass, is_live in zip(raw_ref, active))
            assert tuple(erased) == tuple(p[g] / widths[g] for g in groups)
            observed = []
            for alpha in ALLOCATIONS:
                row = apply(nominal, tables[alpha][i])
                assert sum(row) == 1 and min(row) > 0
                assert marginals(row) == (U5, U5)
                assert total_variation(nominal, row) == (radius if k else 0)
                q, _ = fine_pair(radius, k, alpha)
                assert row == tuple(q[g] / widths[g] for g in groups)
                shares = (alpha, 1 - alpha) if k == 2 else (1,)
                assert all(new == old - score * radius * shares[live.index(edge)] / 2
                           if score else new == old
                           for old, new, score, edge in zip(nominal, row, scores, edges))
                assert all(fine_p * q[g] == fine_q * p[g]
                           for fine_p, fine_q, g in zip(erased, row, groups))
                digest.update((",".join(str(v) for v in row) + "\n").encode("ascii"))
                observed.append(row)
            assert observed[1] == tuple(F(2, 3)*a + F(1, 3)*b
                                         for a, b in zip(observed[0], observed[3]))
            assert observed[2] == tuple((a + b) / 2 for a, b in zip(observed[0], observed[3]))
            assert (observed[0] != observed[3]) == (k == 2)
            assert observed[2] == apply(nominal, resets[i])
            for row in (nominal, raw_ref, erased):
                digest.update((",".join(str(v) for v in row) + "\n").encode("ascii"))
            marks[i, j] += 1
            counts[k] += 1
    assert marks == dict.fromkeys(product(PORTS, repeat=2), 16)
    assert counts == {0: 320, 1: 64, 2: 16}
    print(f"raw radius={radius} settings=25 fixtures=16 idle/single/double=320/64/16 "
          f"maps=6*3125 rows=400*25 probabilities/map sha256={digest.hexdigest()}", flush=True)


# The direct full-record relaxation, using the same nominal fixtures and
# local instrument helpers as the historical likelihood transfer.
DIRECT_RADIUS = F(529, 10**7)
DIRECT_BIAS = F(1, 10**9)
DIRECT_GRID = 2**32


def directional_swap(i, bias):
    """Stationary Alice port transition and its signed bias/contrast."""
    settings = basis(i)
    live = tuple(edge for edge in REGISTRY if EDGE_SETTINGS[edge][0] == i)
    base_g = DIRECT_RADIUS / (2 * len(live))
    parameters, swaps = [], []
    for a, (_, pair, u) in enumerate(settings):
        edge = next((edge for edge in live if edge[0] == pair), None)
        h = (-1)**REGISTRY.index(edge) * bias if edge is not None else F(0)
        g = base_g + (F(2, 125) - base_g) * 25 * bias if edge is not None else F(0)
        r = (125*g/2 - 25*u*h)/2
        assert 0 <= r <= 1
        partner = next(b for b, (_, support, v) in enumerate(settings)
                       if support == pair and v == -u)
        parameters.append((h, g))
        swaps.append(tuple((1-r)*(a == b) + r*(partner == b) for b in PORTS))
    return tuple(swaps), tuple(parameters)


def replay_direct(bias):
    """Verify a fixture-blind garbling from the balanced full labels."""
    balanced = tuple(transition(sign_swap(DIRECT_RADIUS, i, (F(1, 2),)*2))
                     for i in PORTS)
    directional = tuple(directional_swap(i, bias) for i in PORTS)
    channels = tuple(transition(local, bistochastic=False) for local, _ in directional)
    rows = Counter()
    max_tv = F(0)
    digest = sha256()
    for i, j in product(PORTS, repeat=2):
        labels = tuple(product(basis(i), basis(j)))
        live = tuple(edge for edge in REGISTRY if EDGE_SETTINGS[edge] == (i, j))
        k = len(live)
        edges = tuple((a, b) for (_, a, _), (_, b, _) in labels)
        neutral = tuple(edge not in live for edge in edges)
        neutral_mass = 1 - F(4*k, 25)
        params = directional[i][1]
        theta = 25*bias
        # The map is constructed before enumerating fixtures. Given a
        # live input cell it either keeps the cell or resamples Alice's
        # sign and Bob's fair sign in the same rectangle.
        kernel = []
        for n, edge in enumerate(edges):
            if neutral[n]:
                kernel.append(tuple((F(1, 25) + labels[m][0][2]*params[a][0])
                                    / neutral_mass if neutral[m] else F(0)
                                    for m, (a, _) in enumerate(RAW_PORTS)))
            else:
                kernel.append(tuple((1-theta)*(m == n)
                                    + theta*F(1, 2)*(edges[m] == edge)
                                    * (labels[m][0][2]*params[a][0] > 0)
                                    for m, (a, _) in enumerate(RAW_PORTS)))
        assert all(min(row) >= 0 and sum(row) == 1 for row in kernel)
        for fixture in FIXTURES:
            x, y, c, z = fixture
            signs = dict(zip(REGISTRY, (x, y, x*c, y*c, c, z)))
            matrix = density(fixture)
            nominal = tuple(born(matrix, a, b) for (a, _, _), (b, _, _) in labels)
            marks = tuple(-u*v*signs[edge] if edge in live else 0
                           for ((_, _, u), (_, _, v)), edge in zip(labels, edges))
            assert nominal == tuple(F(5+2*w, 125) for w in marks)
            base = apply(nominal, balanced[i])
            width = 2 if i == 4 else 1
            base_g = DIRECT_RADIUS/(2*width)
            assert base == tuple(F(1, 25)+(F(2, 125)-base_g)*w for w in marks)
            high = F(2239471 if width == 2 else 2238942, 40000000)
            assert high == F(7, 125)-base_g
            assert F(3200000, 40000000)-high == F(3, 125)+base_g
            assert total_variation(nominal, base) == (DIRECT_RADIUS if k else 0)
            actual = apply(nominal, channels[i])
            assert actual == apply(base, kernel)
            assert actual == tuple(F(1, 25) + labels[m][0][2]*params[a][0]
                                   + (F(2, 125)-params[a][1])*w
                                   for m, ((a, _), w) in enumerate(zip(RAW_PORTS, marks)))
            assert min(actual) > 0 and sum(actual) == 1
            assert marginals(actual) == (
                tuple(F(1, 5)+5*u*h for (_, _, u), (h, _) in zip(basis(i), params)), U5)
            tv = total_variation(nominal, actual)
            cost = sum(2*max(abs(h), g)+3*abs(h) if any(edge[0] == pair for edge in live)
                       else 5*abs(h)
                       for (_, pair, _), (h, g) in zip(basis(i)[1::2], params[1::2]))
            assert tv == cost
            max_tv = max(max_tv, tv)
            rows[k] += 1
            digest.update((",".join(map(str, actual)) + "\n").encode("ascii"))
    assert rows == {0: 320, 1: 64, 2: 16}
    assert max_tv == DIRECT_RADIUS + 2*bias*(F(19, 5)-25*DIRECT_RADIUS/2)
    if bias:
        assert max_tv == F(21163039471, 400000000000000)
        for i, (local, params) in enumerate(directional):
            for a, (_, pair, u) in enumerate(basis(i)):
                if params[a][0]:
                    b = next(b for b, (_, support, v) in enumerate(basis(i))
                             if support == pair and v == -u)
                    assert local[a][b] != local[b][a]
    print(f"direct bias={bias} fixtures=16 settings=25 raw_rows=400*25 "
          f"idle/single/double=320/64/16 max_raw_tv={max_tv} "
          f"ppm={10**6*max_tv} full_label_garbling=PASS sha256={digest.hexdigest()}")


def check_direct_capture(path):
    # The executable checks the integer roots independently. Require a
    # matching complete capture before combining them with the physical law.
    with open(path) as capture:
        lines = capture.read().splitlines()
    q = DIRECT_GRID
    assert lines == [
        "high=2239471,2239471,2238942 denominator=40000000 grid=4294967296 "
        "caps=15,15,15,15,15,15 states=41810769 impossible_geometry_states=577",
        "h=278 root=3861294372 risk_grid_numerator=433672924",
        "h=279 root=3865464663 risk_grid_numerator=429502633",
    ]
    root = 3865464663
    # p >= 17Q/(17Q+100) times the floored-grid row.
    # Bernoulli's inequality bounds the 279-fold factor from below.
    floor = (1-F(100*HORIZON, 17*q))*F(q-root-HORIZON-1, 2*q)
    assert floor == F(7839965882903789649, 156797324626531188736)
    excess = floor - TARGET
    assert excess == F(498257886151061, 783986623132655943680) > 0
    replay_direct(F(0))
    replay_direct(DIRECT_BIAS)
    print(f"direct root={root} grid={q} prior_risk_floor={floor} excess={excess}")
    print("strict_279_exclusion=PASS")



def product_tails(q, p, cutoff, horizon=HORIZON):
    """Sum strict and tie probabilities by grouping counts of atoms 0 and 4."""
    ratios = tuple(pi / qi for qi, pi in zip(q, p))
    assert all(a < b for a, b in zip(ratios, ratios[1:]))
    q_den, p_den = (lcm(*(mass.denominator for mass in law)) for law in (q, p))
    q_integer, p_integer = (tuple(int(den * mass) for mass in law)
                            for den, law in ((q_den, q), (p_den, p)))
    q_scale, p_scale = q_den**horizon, p_den**horizon
    p_factor = cutoff.denominator * q_scale
    q_factor = cutoff.numerator * p_scale
    common = gcd(p_factor, q_factor)
    p_factor, q_factor = p_factor // common, q_factor // common

    def powers(base):
        row = [1]
        for _ in range(horizon):
            row.append(row[-1] * base)
        return row

    q_power, p_power = (tuple(powers(v) for v in law) for law in (q_integer, p_integer))
    q_pool, p_pool = (powers(sum(law[1:4])) for law in (q_integer, p_integer))
    choose = tuple(tuple(comb(n, j) for j in range(n + 1)) for n in range(horizon + 1))

    q_strict = q_tie = p_strict = positive_blocks = mixed_blocks = tie_types = 0
    for first in range(horizon + 1):
        for last in range(horizon - first + 1):
            middle = horizon - first - last
            p_base = p_power[0][first] * p_power[4][last]
            q_base = q_power[0][first] * q_power[4][last]
            left, right = p_factor * p_base, q_factor * q_base
            if left * p_power[3][middle] < right * q_power[3][middle]:
                continue
            outer = choose[horizon][first] * choose[horizon - first][last]
            if left * p_power[1][middle] > right * q_power[1][middle]:
                positive_blocks += 1
                q_strict += outer * q_base * q_pool[middle]
                p_strict += outer * p_base * p_pool[middle]
                continue
            mixed_blocks += 1
            for low in range(middle + 1):
                for center in range(middle - low + 1):
                    high = middle - low - center
                    p_middle = p_power[1][low] * p_power[2][center] * p_power[3][high]
                    q_middle = q_power[1][low] * q_power[2][center] * q_power[3][high]
                    diff = left * p_middle - right * q_middle
                    if diff >= 0:
                        weight = outer * choose[middle][low] * choose[middle - low][center]
                        if diff > 0:
                            q_strict += weight * q_base * q_middle
                            p_strict += weight * p_base * p_middle
                        else:
                            q_tie += weight * q_base * q_middle
                            tie_types += 1
    return (F(q_strict, q_scale), F(q_tie, q_scale), F(p_strict, p_scale),
            (positive_blocks, mixed_blocks, tie_types))


def product_call(q, p, cutoff):
    q_strict, _, p_strict, (positive, mixed, _) = product_tails(q, p, cutoff)
    return p_strict - cutoff * q_strict, positive, mixed


def extreme_test(extreme):
    # Neyman–Pearson randomization on just the D03 count. This feasible
    # simple-hypothesis test is a lower bound on the ROC of any common comparator.
    q, p = extreme
    q0, p0 = q[3], p[3]
    assert p0 > q0
    tail_q = tail_p = F(0)
    for count in reversed(range(HORIZON + 1)):
        choose = comb(HORIZON, count)
        q_at = choose * q0**count * (1 - q0)**(HORIZON - count)
        p_at = choose * p0**count * (1 - p0)**(HORIZON - count)
        if tail_q + q_at >= TARGET:
            tie_probability = (TARGET - tail_q) / q_at
            power = tail_p + tie_probability * p_at
            assert 0 <= tie_probability <= 1 and power > REF_RISK
            return count, power - REF_RISK
        tail_q += q_at
        tail_p += p_at
    raise AssertionError("binomial probabilities did not account for the target")


def inner_product(left, right):
    terms = ((ar * br + ai * bi, ar * bi - ai * br)
             for (a, ar, ai), (b, br, bi) in product(left, right) if a == b)
    return tuple(map(sum, zip(*terms))) or (0, 0)


def first_nonpositive_pivot(rows):
    # Exact symmetric elimination computes the successive LDL pivots.
    for pivot in range(len(rows)):
        diagonal = rows[pivot][pivot]
        if diagonal <= 0:
            return diagonal
        for i in range(pivot + 1, len(rows)):
            if rows[i][pivot]:
                for j in range(pivot + 1, len(rows)):
                    rows[i][j] -= rows[i][pivot] * rows[pivot][j] / diagonal
    return None


def check_fixtures_and_bases():
    for setting in PORTS:
        vectors = tuple(vector for vector, _, _ in basis(setting))
        assert len(vectors) == 5
        for i, j in product(PORTS, repeat=2):
            expected = (len(vectors[i]), 0) if i == j else (0, 0)
            assert inner_product(vectors[i], vectors[j]) == expected
    classes = Counter()
    for fixture in FIXTURES:
        matrix = density(fixture)
        assert sum(matrix[u, u] for u in RAW_PORTS) == 1
        rho = [[matrix.get((u, v), F(0)) for v in RAW_PORTS] for u in RAW_PORTS]
        pt = [[matrix.get(((a, d), (c, b)), F(0)) for c, d in RAW_PORTS]
              for a, b in RAW_PORTS]
        assert first_nonpositive_pivot(rho) is None
        # A strictly negative pivot after positive pivots gives a negative
        # direction of the original form by congruence.
        pivot = first_nonpositive_pivot(pt)
        assert pivot is None or pivot < 0
        npt = pivot is not None
        assert npt == (prod(fixture) > 0)
        classes[npt] += 1
    assert classes == {False: 8, True: 8}
    print("16 positive-definite trace-one fixtures, 8 PPT and 8 NPT; all five local PVMs exact")


def fraction_digest(value):
    numerator, denominator = value.as_integer_ratio()
    ascii_ratio = f"{numerator}/{denominator}".encode("ascii")
    return sha256(ascii_ratio).hexdigest()


def print_asymmetric_test(extreme):
    count, excess = extreme_test(extreme)
    roc_floor = 225825490659503
    assert count == 19 and F(roc_floor, 10**18) < excess < F(roc_floor + 1, 10**18)
    print(f"asymmetric test size=1/20 cutoff_count={count} "
          f"power_minus_reference_floor_1e18=({roc_floor},{roc_floor+1}) "
          f"reduced_sha256={fraction_digest(excess)}", flush=True)


def check_optimal_cutoff(units, gap_floor, margin_floor):
    radius = F(units, 10**16)
    replay(radius)
    (q, p), extreme, _, call_gap = compare(radius)
    assert sum(OPTIMAL_CUTOFF_COUNTS) == HORIZON
    cutoff = prod((pi / qi)**count for qi, pi, count in zip(q, p, OPTIMAL_CUTOFF_COUNTS))
    q_strict, q_tie, p_strict, blocks = product_tails(q, p, cutoff)
    assert q_strict < TARGET < q_strict + q_tie
    tie_probability = (TARGET - q_strict) / q_tie
    power = p_strict + tie_probability * cutoff * q_tie
    assert power == cutoff * TARGET + (p_strict - cutoff * q_strict)
    gap = REF_RISK - power
    margin = gap / cutoff
    assert F(gap_floor, 10**21) < gap < F(gap_floor + 1, 10**21)
    assert F(margin_floor, 10**21) < margin < F(margin_floor + 1, 10**21)
    assert blocks == (24582, 9, 1)
    print(f"ppm={units // 10**10}.{units % 10**10:010d} "
          f"balanced_join_atoms=5 asymmetric_call_gap_at_n={call_gap}")
    print(f"optimal cutoff_counts={OPTIMAL_CUTOFF_COUNTS} cutoff_sha256={fraction_digest(cutoff)} "
          f"strict/mixed/tie_types={blocks}")
    print(f"reference_minus_ROC_1e21=({gap_floor},{gap_floor+1}) "
          f"reduced_sha256={fraction_digest(gap)} "
          f"margin_1e21=({margin_floor},{margin_floor+1}) "
          f"reduced_sha256={fraction_digest(margin)}")
    print_asymmetric_test(extreme)


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    print(f"horizon={HORIZON} reference_prior_floor={REF_RISK}")
    check_fixtures_and_bases()
    if len(sys.argv) == 3 and sys.argv[1] == "--direct":
        check_direct_capture(sys.argv[2])
        return
    if len(sys.argv) != 1:
        raise SystemExit("Usage: flat-product-phase-product-converse.py [--direct CAPTURE]")
    for units in TRIALS:
        radius = F(units, 10**14)
        replay(radius)
        join, extreme, old, old_gap = compare(radius)
        q, p = old
        cutoff = prod((pi / qi)**count for qi, pi, count in zip(q, p, (36, 24, 219)))
        tail, positive, mixed = product_call(*join, cutoff)
        margin = (REF_RISK - tail) / cutoff - TARGET
        floor = EXPECTED_MARGIN_FLOORS[units]
        assert F(floor, 10**18) < margin < F(floor + 1, 10**18)
        assert (positive, mixed) == (24582, 8)
        print(f"units={units} balanced_join_atoms=5 old_call_gap={old_gap}")
        print(f"exact hinge blocks positive={positive} mixed={mixed} "
              f"margin_1e18=({floor},{floor+1}) reduced_sha256={fraction_digest(margin)}")
        print_asymmetric_test(extreme)
    for units, gap_floor, margin_floor in OPTIMAL_TRIALS:
        check_optimal_cutoff(units, gap_floor, margin_floor)


if __name__ == "__main__":
    main()
