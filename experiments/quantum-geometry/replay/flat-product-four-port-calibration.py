"""Exact checks of real projective outcome and purity certificates."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, pairwise, product
from json import dumps, loads
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv

D = 5
N = D * D
CELLS = tuple(product(range(D), repeat=2))
PAIRS = tuple(combinations(range(D), 2))
SIGNS = (-1, 1)
TRADED_SCHMIDT_CAP = Q(3576398809, 12720000000)


def axis(i):
    return ((i,), 0)


def pair(indices, sign):
    return (tuple(indices), sign)


def projector(label):
    indices, sign = label
    entries = {indices[0]: 1}
    if sign:
        entries[indices[1]] = sign
    return {(i, k): Q(a * b, len(indices))
            for i, a in entries.items() for k, b in entries.items()}


def raw_outcome(c, first, second):
    return sum(a * b * c[D*i+j][D*k+l]
               for (i, k), a in projector(first).items()
               for (j, l), b in projector(second).items())


def local_bases():
    for r in range(D):
        pairs = [tuple(sorted(((r-h) % D, (r+h) % D))) for h in (1, 2)]
        yield [axis(r)] + [pair(p, s) for p in pairs for s in SIGNS]


def check_schedule():
    bases = list(local_bases())
    for basis in bases:
        projs = [projector(label) for label in basis]
        for a, b in product(range(D), repeat=2):
            assert sum(x * projs[b].get(ij, 0) for ij, x in projs[a].items()) == (a == b)
        for i, j in product(range(D), repeat=2):
            assert sum(p.get((i, j), 0) for p in projs) == (i == j)
    settings = [tuple(product(a, b)) for a, b in product(bases, repeat=2)]
    counts = Counter(port for setting in settings for port in setting)
    all_local = [axis(i) for i in range(D)] + [pair(p, s) for p in PAIRS for s in SIGNS]
    assert counts == Counter({port: 1 for port in product(all_local, repeat=2)})
    classes = Counter((bool(a[1]), bool(b[1])) for a, b in counts)
    assert classes == {(False, False): 25, (True, False): 100,
                       (False, True): 100, (True, True): 400}
    plus = [port for port in counts if all(label[1] >= 0 for label in port)]
    assert len(plus) == 225
    print('25 orthonormal product bases: all 625 signed/axis projectors once, 225 plus-only projectors.')
    return settings


def even_fixture(eps, single, double, diagonal=None):
    diagonal = diagonal or [0] * N
    return [[(1 + diagonal[a]) if a == b else
             eps * (single if i == k or j == l else double)
             for b, (k, l) in enumerate(CELLS)]
            for a, (i, j) in enumerate(CELLS)]


def partial_transpose(c):
    return [[c[D*i+l][D*k+j] for k, l in CELLS] for i, j in CELLS]


def frobenius_even_squared(c):
    return sum((c[a][b] - (a == b))**2 for a, b in product(range(N), repeat=2))


def check_physical_even(c, settings):
    assert c == partial_transpose(c)
    assert sum(c[a][a] for a in range(N)) == N
    assert all(c[a][a] > sum(abs(c[a][b]) for b in range(N) if b != a)
               for a in range(N))
    for setting in settings:
        probabilities = [raw_outcome(c, *port) / N for port in setting]
        assert sum(probabilities) == 1 and min(probabilities) > 0


def check_sharp_energy_fixture(settings):
    epsilon = Q(1, 100)
    gram = even_fixture(epsilon, 0, 1)
    check_physical_even(gram, settings)
    assert frobenius_even_squared(gram) == 400 * epsilon**2
    for first_pair, second_pair in product(PAIRS, repeat=2):
        for first_sign, second_sign in product(SIGNS, repeat=2):
            outcome = raw_outcome(gram, pair(first_pair, first_sign), pair(second_pair, second_sign))
            assert outcome == 1 + first_sign * second_sign * epsilon
    print("The positive PPT fixture attains the even energy 400 epsilon^2.")


def check_four_port_frame():
    c = [[Q(0) for _ in CELLS] for _ in CELLS]
    for a, (i, j) in enumerate(CELLS):
        for b, (k, l) in enumerate(CELLS):
            key = (min(i,k), max(i,k), min(j,l), max(j,l))
            c[a][b] = Q((sum((n+1)*v for n,v in enumerate(key)) % 9)-4, 100)
    # c is even; a nonzero diagonal is allowed in this identity.
    assert partial_transpose(c) == c
    left = {(p, j): c[5*p[0]+j][5*p[1]+j] for p in PAIRS for j in range(D)}
    right = {(i, q): c[5*i+q[0]][5*i+q[1]] for i in range(D) for q in PAIRS}
    double = {(p, q): c[5*p[0]+q[0]][5*p[1]+q[1]] for p,q in product(PAIRS, repeat=2)}
    observed = Q(0)
    diagonal_contribution = Q(0)
    for p, q in product(PAIRS, repeat=2):
        u = (left[p,q[0]]+left[p,q[1]])/2
        v = (right[p[0],q]+right[p[1],q])/2
        w = double[p,q]
        m = sum(c[5*i+j][5*i+j] for i,j in product(p,q))/4
        diagonal_contribution += 4*m*m
        for s,t in product(SIGNS, repeat=2):
            outcome = raw_outcome(c, pair(p,s), pair(q,t))
            assert outcome == m+s*u+t*v+s*t*w
            observed += outcome**2
    singles = sum(x*x for x in left.values()) + sum(x*x for x in right.values())
    sums = sum(sum(left[p,j] for j in range(D))**2 for p in PAIRS)
    sums += sum(sum(right[i,q] for i in range(D))**2 for q in PAIRS)
    double_energy = 4*sum(x*x for x in double.values())
    energy = sum(c[a][b]**2 for a,b in product(range(N), repeat=2) if a != b)
    assert energy == 2*singles + double_energy
    assert observed == diagonal_contribution + 3*singles + sums + double_energy
    diagonal = [[c[5*i+j][5*i+j] for j in range(D)] for i in range(D)]
    diagonal_energy = sum(value**2 for row in diagonal for value in row)
    row_sum_energy = sum(sum(row)**2 for row in diagonal)
    column_sum_energy = sum(sum(column)**2 for column in zip(*diagonal))
    diagonal_sum = sum(map(sum, diagonal))
    assert diagonal_contribution == (
        9 * diagonal_energy + 3 * row_sum_energy + 3 * column_sum_energy + diagonal_sum**2
    ) / 4
    assert energy + Q(9, 4) * diagonal_energy <= observed
    # Even projection norm identity for a real unit rank-two maximally entangled tensor.
    z = [Q(0)] * N
    # Use the unnormalized vector (1,1); squared norm 2, projection norm squares scale by 4.
    z[0] = z[6] = Q(1)
    projector_z = [[z[a]*z[b] for b in range(N)] for a in range(N)]
    pt = partial_transpose(projector_z)
    projected = [[(projector_z[a][b]+pt[a][b])/2 for b in range(N)] for a in range(N)]
    assert sum(x*x for row in projected for x in row) / 4 == Q(3,4)
    assert sum(projected[a][b]**2 for a,b in product(range(N), repeat=2) if a!=b)/4 == Q(1,4)
    centered_test_energy = sum((projected[a][a] / 2 - Q(1, N))**2 for a in range(N))
    assert centered_test_energy == Q(1, 2) - Q(1, N)
    assert Q(1, 4) + Q(4, 9) * centered_test_energy <= Q(71, 100)
    print('Four-port Parseval identity and even-sector projection norm checked exactly.')


def check_weighted_dual():
    # Four orthogonal columns of squared norm 1/4. The first two rows overlap.
    z = {(i, j): Q(0) for i, j in CELLS}
    z[0, 0], z[1, 0] = Q(3, 10), Q(2, 5)
    for i in range(2, D):
        z[i, i - 1] = Q(1, 2)
    row_populations = [sum(z[i, j]**2 for j in range(D)) for i in range(D)]
    column_populations = [sum(z[i, j]**2 for i in range(D)) for j in range(D)]
    h = sum(value**2 for value in row_populations + column_populations)
    u = sum(sum(z[i, j] * z[k, j] for j in range(D))**2
            for i, k in product(range(D), repeat=2))
    q = sum(value**4 for value in z.values())
    assert u == Q(1, 4) and h >= Q(2, 5) and 2*u - h <= 5*(h - 2*q)

    double_axis = sum(((z[i, j]*z[k, ell] + z[i, ell]*z[k, j])/2)**2
                      for (i, j), (k, ell) in product(CELLS, repeat=2) if i != k and j != ell)
    axes = ([z[i, j]*z[k, j] for j in range(D)] for i, k in PAIRS)
    transposed_axes = ([z[i, j]*z[i, ell] for i in range(D)] for j, ell in PAIRS)
    sequences = [*axes, *transposed_axes]
    one_axis = 2*sum(sum(value**2 for value in seq) for seq in sequences)
    constant = 2*sum(sum(seq)**2 / D for seq in sequences)
    doubly_centered = sum((z[i, j]**2 - row_populations[i]/D - column_populations[j]/D + Q(1, N))**2
                          for i, j in CELLS)
    marginal = sum((row_populations[i]/D + column_populations[j]/D - Q(2, N))**2 for i, j in CELLS)
    assert double_axis == (1 + u)/2 - h + q
    assert one_axis == h - 2*q and constant == (2*u - h)/5 > 0
    assert doubly_centered == q - h/5 + Q(1, N)
    assert marginal == h/5 - Q(2, N)
    weighted = double_axis + Q(2, 3)*(one_axis - constant) + constant/4 + Q(4, 9)*doubly_centered + marginal/6
    assert weighted == Q(1, 2) + Q(1, 225) + u/3 - Q(11, 36)*h + q/9
    assert Q(1, 2) + Q(1, 225) + Q(14, 45)/2 - Q(43, 180)*Q(2, 5) == Q(127, 225)
    assert 400 * Q(127, 225) == Q(2032, 9)

    ports = [pair(pair_indices, sign) for pair_indices in PAIRS for sign in SIGNS]
    projectors = [projector(port) for port in ports]
    duals = []
    for indices, sign in ports:
        i, k = indices
        entries = {(a, a): Q(1, 4) if a in indices else Q(-1, 12) for a in range(D)}
        entries[i, k] = entries[k, i] = Q(sign, 2)
        duals.append(entries)
        assert sum(entries[a, a] for a in range(D)) == Q(1, 4)

    def expectation(left, right):
        return sum(a*b*z[i, j]*z[k, ell] for (i, k), a in left.items()
                   for (j, ell), b in right.items())

    port_pairs = list(product(projectors, repeat=2))
    overlaps = [expectation(left, right) for left, right in port_pairs]
    weights = [expectation(left, right) - Q(1, 400)
               for left, right in product(duals, repeat=2)]
    assert len(overlaps) == len(weights) == 400 and min(overlaps) >= 0
    assert sum(overlaps) == 16 and sum(weights) == 0
    for (i, j), (k, ell) in product(CELLS, repeat=2):
        target = (z[i, j]*z[k, ell] + z[i, ell]*z[k, j])/2
        if (i, j) == (k, ell):
            target -= Q(1, N)
        reconstructed = sum(weight * left.get((i, k), 0) * right.get((j, ell), 0)
                            for weight, (left, right) in zip(weights, port_pairs, strict=True))
        assert reconstructed == target
    assert sum(weight**2 for weight in weights) == weighted
    assert sum(overlap**2 for overlap in overlaps) == Q(3, 4) + 3*u/2 + 3*h/4 + q/4
    assert sum(weight*overlap for weight, overlap in zip(weights, overlaps, strict=True)) == Q(23, 50) + u/2


def check_schmidt_certificate():
    # The far region uses Cauchy directly.
    old_bound = Q(127, 225)
    base = Q(247, 450)
    bound = Q(2791, 5000)
    g_max, d_max = Q(1, 24), Q(2, 75)
    assert Q(1, 2) + Q(1, 225) + Q(1, 6) - Q(11, 90) == base
    assert old_bound - Q(7, 45)*g_max == Q(3013, 5400) < bound
    assert old_bound - Q(43, 180)*d_max == Q(3767, 6750) < bound

    # In the near region, bound the residual and the row and column populations.
    tail_max = g_max / (2*(1 - 4*g_max))
    residual = Q(5, 9)
    population_max = Q(7, 20)
    a0 = Q(2, 25)
    assert tail_max == Q(1, 40)
    assert (1 + 2*tail_max) / (2*(1 - 2*tail_max)) == Q(21, 38) < residual
    assert Q(4, 5)*d_max < (population_max - Q(1, 5))**2
    assert Q(2, 5) + population_max == Q(3, 4)
    assert Q(5, 4)*a0 == Q(1, 10)

    # For A=A0+3d/4 and v=g(a+bd+cg), show D>0 and D^2-4Av>0.
    a, b, c = residual/10, 10*residual, 10*residual**2
    e = 9*(bound - base) - a0
    s = Q(3, 2) - a
    assert (a, b, c, e) == (Q(1, 18), Q(50, 9), Q(250, 81), Q(19, 5000))
    g_slope, d_slope = s - c*g_max, 2 - b*g_max
    assert e > 0 and g_slope > 0 and d_slope > 0
    linear = 2*g_slope*d_slope - 4*a0*b - 3*(a + c*g_max)
    quadratic = d_slope**2 - 3*b*g_max
    assert linear == Q(121979, 52488) > 0
    assert quadratic == Q(28381, 11664) > 0

    # The constant in d is e^2-Lg+(H-2scg)g^2+c^2g^4.
    linear_g = 4*a0*a - 2*e*s
    quad_g = s*s - 2*e*c - 4*a0*c
    split = Q(1, 100)
    assert (linear_g, quad_g) == (Q(17, 2500), Q(871, 810))
    assert quad_g - 2*s*c*split > Q(49, 50)
    assert quad_g - 2*s*c*g_max > Q(7, 10)
    assert 4*e*e*Q(49, 50) - linear_g**2 == Q(3239, 312500000) > 0
    assert Q(7, 10)*split - linear_g == Q(1, 5000) > 0

    # Each pair is the numerator of (cos(2theta)/sqrt(15), sin(2theta)).
    angles = ((1, -1), (1, -1), (-1, -1), (-1, -1), (0, 4))
    assert all(15*x*x + y*y == 16 for x, y in angles)
    assert tuple(map(sum, zip(*angles))) == (0, 0)
    masses = {(i, j): (1 + Q(15*x*w + y*t, 16))/25
              for (i, (x, y)), (j, (w, t)) in product(enumerate(angles), repeat=2)}
    assert Counter(masses.values()) == {Q(2, 25): 9, Q(1, 200): 8, Q(3, 100): 8}
    assert all(sum(masses[i, j] for j in range(D)) == Q(1, 5) for i in range(D))
    assert all(sum(masses[i, j] for i in range(D)) == Q(1, 5) for j in range(D))
    q = sum(mass**2 for mass in masses.values())
    assert q == Q(13, 200)
    witness = base + q/9
    assert witness == Q(1001, 1800) < bound
    assert 400 * bound == Q(5582, 25)
    print(f"Schmidt-capped dual coefficient is below {bound}, witness {witness}.")
    return bound


def check_direct_box(capped_bound):
    shift = Q(1, 11)
    g_ratio = (shift/2 - Q(29, 40)*shift**2) / Q(7, 45)
    d_ratio = (Q(9, 10)*shift**2) / Q(43, 180)
    assert 0 < d_ratio < g_ratio == Q(1719, 6776) < 1
    residual = ((1 - g_ratio)*capped_bound + g_ratio*Q(127, 225)
                - 2*shift*Q(71, 100) + shift**2*Q(367, 200))
    assert residual == Q(15105687, 33880000)
    coefficient = Q(1481, 100)
    assert coefficient > 16*shift
    assert ((coefficient - 16*shift)/20)**2 - residual == Q(209667, 3388000000) > 0
    assert coefficient**2 < 400*capped_bound
    print(f"Direct port-box coefficient is at most {coefficient}.")
    return coefficient


def check_threshold(coefficient):
    centered_cutoff = Q(5951613, 250000)

    def margin(epsilon):
        return 24 - centered_cutoff*(1 + coefficient*epsilon)**2 - 400*epsilon**2

    assert margin(Q(25, 91281)) > 0 > margin(Q(25, 91280))
    print("The four-port purity certificate holds at probability error 1/91281.")



def check_masked_threshold():
    shift = Q(23, 100)
    coefficient = Q(829, 100)
    residual_bound = Q(1479, 5000)
    g_cut, d_cut = Q(7, 100), Q(3, 100)
    k = Q(247, 450) - Q(71, 50)*shift + Q(29, 25)*shift**2
    a = Q(1, 6) - shift/2 + Q(3, 4)*shift**2
    b = Q(11, 36) - Q(3, 4)*shift**2
    c = Q(1, 9) + shift**2/4
    outer = k + Q(7, 50)*c
    outer_g, outer_d = a - c/10, b - Q(3, 5)*c
    assert min(outer_g, outer_d) > 0
    g_region = outer - outer_g*g_cut
    d_region = outer - outer_d*d_cut

    tail = g_cut/(2 - 8*g_cut)
    assert tail == Q(7, 144)
    tail_norm = (1 + (Q(2, 3) + Q(4, 3)*tail)*tail)/(2 - 4*tail)
    norm_coefficient = Q(23, 40)
    assert tail_norm <= norm_coefficient
    assert (Q(9, 25) - Q(1, 5))**2 >= Q(4, 5)*d_cut
    theta = Q(11, 50)
    q_base = (1 + theta)*Q(2, 25)
    q_d = (1 + theta)*Q(19, 25) + (1 + 1/theta)*norm_coefficient*4*g_cut
    q_g = (1 + 1/theta)*norm_coefficient*Q(9, 40)
    assert (q_base, q_d, q_g) == (Q(61, 625), Q(100101, 55000), Q(12627, 17600))
    assert a > c*q_g and b > c*q_d
    assert (g_region, d_region, k + c*q_base) == (
        Q(106393097, 360000000), Q(13289471, 45000000), Q(22184107, 75000000))
    assert max(g_region, d_region, k + c*q_base) < residual_bound

    m = Q(1, 51096)
    raw_width = N*m
    centered_cutoff = Q(5951613, 250000)
    for count, cap, squared_margin in (
        (40, Q(54, 25), Q(9129, 1562500)),
        (41, Q(2), Q(251, 20000)),
    ):
        energy = 100 + Q(3, 4)*count
        residual_allowance = coefficient - shift*(8 + cap/2)
        assert residual_allowance > 0
        assert residual_allowance**2 - energy*residual_bound == squared_margin > 0
    purity_margin = 24 - energy*raw_width**2 - centered_cutoff*(1 + coefficient*raw_width)**2
    assert purity_margin == Q(29153979803, 10443204864000000) > 0
    return m


def check_masked_fixture(m, settings):
    cycle_a = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}
    cycle_b = {(0, 2), (1, 2), (1, 3), (3, 4), (0, 4)}
    rectangles = (
        {(a, (0, 1)) for a in cycle_a}
        | {(a, (2, 3)) for a in cycle_a & cycle_b}
        | {(a, (2, 4)) for a in cycle_a - cycle_b}
        | {(a, (3, 4)) for a in cycle_b - cycle_a}
    )
    all_ports = {(pair(a, s), pair(b, t))
                 for a, b, s, t in product(PAIRS, PAIRS, SIGNS, SIGNS)}
    supply = {(pair(a, s), pair(b, t))
              for (a, b), s, t in product(rectangles, SIGNS, SIGNS)}
    keep = {((0, 1), (0, 1)): {(1, 1)}, ((1, 2), (0, 1)): {(1, 1)},
            ((2, 3), (0, 1)): {(1, 1), (-1, -1)}}
    mask = {(a, b) for a, b in supply
            if (a[0], b[0]) not in keep or (a[1], b[1]) in keep[a[0], b[0]]}
    extra = (pair((0, 1), -1), pair((0, 1), -1))
    star = (pair((0, 1), 1), pair((0, 1), 1))
    assert (len(all_ports), len(supply), len(mask)) == (400, 48, 40)
    assert star in mask and extra in supply - mask

    def effect(ports):
        entries = [[Q(0) for _ in CELLS] for _ in CELLS]
        for a, b in ports:
            for ((i, k), s), ((j, ell), t) in product(projector(a).items(), projector(b).items()):
                entries[D*i+j][D*k+ell] += s*t
        return entries

    assert effect(all_ports) == [[16*(i == j) for j in range(N)] for i in range(N)]
    # Deleting positive projectors preserves this upper bound.
    assert effect(supply) == [[2*(i == j and i != N - 1)
                               for j in range(N)] for i in range(N)]
    assert effect(mask)[0][6] / 16 == Q(1, 64)

    alpha = Q(25, 24)*m
    assert 0 < alpha < 1
    pure = effect((star,))
    # The positive identity and the positive rank-one product projector
    # give a strictly positive raw Gram that is invariant under transpose on Bob.
    gram = [[(1-alpha)*(i == j) + N*alpha*pure[i][j] for j in range(N)]
            for i in range(N)]
    check_physical_even(gram, settings)
    purity = sum(value**2 for row in gram for value in row) / N**2
    assert purity == Q(1, 25) + Q(25, 24)*m*m < Q(49, N**2)

    probabilities = {port: raw_outcome(gram, *port)/N for port in all_ports}
    normalized = {port: raw_outcome(gram, *port)/(16*N) for port in all_ports}
    assert sum(probabilities.values()) == 16 and sum(normalized.values()) == 1
    for flags, count in ((mask, 40), (mask | {extra}, 41)):
        assert len(flags) == count and flags <= supply
        assert effect(flags)[23][23] == 2
        for port, probability in probabilities.items():
            width = m if port in flags else m/2
            assert 0 < probability < 1
            assert abs(probability - Q(1, N)) <= width
            assert abs(normalized[port] - Q(1, 16*N)) <= width/16
        assert max(abs(probabilities[port] - Q(1, N)) for port in all_ports - flags) == 7*m/32
    assert probabilities[star] - Q(1, N) == m
    print("The 40- and 41-port masks pass all 400 exact readouts at probability error 1/51096.")


def check_traded_masked_threshold(*, mask_only=False):
    def ports(rectangles, alice_signs=SIGNS):
        return {(pair(a, s), pair(b, t)) for a, b in rectangles
                for s, t in product(alice_signs, SIGNS)}

    def edge(label):
        return tuple(int(i) for i in label)

    def effect(terms):
        entries = Counter()
        for (a, b), weight in terms:
            for (ik, r), (jl, s) in product(projector(a).items(), projector(b).items()):
                entries[ik, jl] += 4 * weight * r * s
        return entries

    cycle_a = set(map(edge, '01 12 23 34 04'.split()))
    cycle_b = set(map(edge, '02 12 13 34 04'.split()))
    rectangles = (
        {(a, (0, 1)) for a in cycle_a}
        | {(a, (2, 3)) for a in cycle_a & cycle_b}
        | {(a, (2, 4)) for a in cycle_a - cycle_b}
        | {(a, (3, 4)) for a in cycle_b - cycle_a}
    )
    supply = ports(rectangles)
    mask = supply.copy()
    trades = ('01 01 24 02 14', '12 01 23 02 13',
              '23 01 24 04 12', '34 01 23 03 12')
    for row in trades:
        a, b, c, d, e = map(edge, row.split())
        remove = ports(((a, b), (a, c)), (-1,))
        add = ports(((a, d), (a, e)), (-1,))
        assert remove <= mask and not (add & mask)
        assert effect((p, 1) for p in remove) == effect((p, 1) for p in add)
        mask.difference_update(remove)
        mask.update(add)
    expected = Counter({((i, i), (j, j)): 8 for i, j in CELLS if (i, j) != (4, 4)})
    assert len(supply) == len(mask) == 48
    assert effect((p, 1) for p in supply) == effect((p, 1) for p in mask) == expected
    assert Counter(Counter((a[0], b[0]) for a, b in mask).values()) == {4: 4, 2: 16}
    if mask_only:
        return mask

    cycles = {
        '01': ('02 14 04 12', '03 24 04 23'),
        '02': ('01 23 02 13',), '03': ('01 34 03 14',),
        '04': ('01 23 02 13',), '12': ('01 23 02 13',),
        '13': ('01 23 03 12',), '14': ('01 23 02 13',),
        '23': ('01 24 04 12', '02 34 04 23'),
        '24': ('01 24 02 14',),
    }
    uses = Counter()
    light_counts = Counter()
    for b, rows in cycles.items():
        for t, row in product(SIGNS, rows):
            terms = [((pair(edge(a), s), pair(edge(b), t)), weight)
                     for a, weight in zip(row.split(), (1, 1, -1, -1))
                     for s in SIGNS]
            support = {p for p, _ in terms}
            assert len(support) == 8 and sum(weight for _, weight in terms) == 0
            assert effect(terms) == Counter()
            light_count = len(support - mask)
            assert light_count % 2 == 1
            light_counts[light_count] += 1
            uses.update(support)
    assert light_counts == {5: 8, 7: 14}
    assert all(count <= 1 + (p in mask) for p, count in uses.items())
    energy = 100 + Q(3, 4)*len(mask) - Q(light_counts.total(), 4)
    assert energy == Q(261, 2)

    def residual_terms(shift):
        shift = Q(shift)
        return (Q(247, 450) - Q(71, 50)*shift + Q(29, 25)*shift**2,
                Q(1, 6) - shift/2 + Q(3, 4)*shift**2,
                Q(11, 36) - Q(3, 4)*shift**2,
                Q(1, 9) + shift**2/4)

    g_cut, d_cut = Q(7, 100), Q(3, 100)
    tail = g_cut/(2 - 8*g_cut)
    norm_bound = Q(23, 40)
    assert tail == Q(7, 144)
    assert (1 + (Q(2, 3) + Q(4, 3)*tail)*tail)/(2 - 4*tail) == Q(3221, 5616)
    assert Q(3221, 5616) < norm_bound
    assert (Q(9, 25) - Q(1, 5))**2 >= Q(4, 5)*d_cut
    theta = Q(11, 50)
    q_base = (1 + theta)*Q(2, 25)
    q_g = (1 + 1/theta)*norm_bound*Q(11, 50)
    q_d = (1 + theta)*Q(19, 25) + (1 + 1/theta)*norm_bound*5*g_cut
    assert (q_base, q_g, q_d) == (Q(61, 625), Q(1403, 2000), Q(449509, 220000))

    shift = Q(49, 200)
    k, a, b, c = residual_terms(shift)
    assert min(a-c/10, b-3*c/5, a-c*q_g, b-c*q_d) > 0
    outer = k + Q(7, 50)*c
    residual = max(outer - (a-c/10)*g_cut, outer - (b-3*c/5)*d_cut, k+c*q_base)
    assert residual == k+c*q_base == Q(84878083, 300000000)
    coefficient = Q(165627, 20000)
    allowance = coefficient - 9*shift
    assert allowance > 0
    assert allowance**2 - energy*residual == Q(25287, 400000000) > 0

    def margin(denominator, slope):
        width = Q(25, denominator)
        return 24 - energy*width**2 - Q(5951613, 250000)*(1+slope*width)**2

    assert margin(51042, coefficient) == Q(8460595181747, 46316191360000000000) > 0
    low = Q(828133, 100000)

    def gap(shift):
        k, _, _, c = residual_terms(shift)
        return energy*(k+c*q_base) - (low-9*shift)**2

    constant = gap(0)
    linear = (gap(1)-gap(-1))/2
    quadratic = gap(1)-constant-linear
    assert quadratic == Q(367821, 5000) > 0
    assert 4*quadratic*constant-linear**2 == Q(163462961331, 12500000000000) > 0
    assert margin(51041, low) == -Q(32818160367618357, 10420734724000000000000)
    raw_width = Q(25, 51042)
    traded_rectangles = Counter((a[0], b[0]) for a, b in mask)
    full_rectangles = {rectangle for rectangle, count in traded_rectangles.items() if count == 4}
    half_rectangles = {(a[0], b[0]): a[1] for a, b in mask
                       if (a[0], b[0]) not in full_rectangles}

    def physical_fixture(traded):
        def skew(i, k):
            return {(0, 1): 1, (1, 0): -1}.get((i, k), 0)

        gram = []
        for i, j in CELLS:
            row = []
            for k, ell in CELLS:
                even = Q(1, 16) if traded and i == k and j != ell else Q(0)
                if i != k and j != ell:
                    rectangle = (tuple(sorted((i, k))), tuple(sorted((j, ell))))
                    if traded:
                        even = (Q(15, 16) if rectangle in full_rectangles
                                else Q(half_rectangles.get(rectangle, 0), 2))
                    else:
                        even = Q(1) if rectangle in rectangles else Q(1, 2)
                odd = Q(skew(i, k)*skew(j, ell), 4)
                row.append(Q(i == k and j == ell) + raw_width*even + odd)
            gram.append(row)
        return gram

    expected = (
        (mask, True, Q(50967, 68056), Q(253, 8), Q(4210143012749, 104211430560000),
         {Q(1): 8, Q(7, 8): 8, Q(9, 16): 32}, {Q(7, 16): 32, Q(1, 16): 320}),
        (supply, False, Q(25371, 34028), Q(136), Q(65783550541, 1628303602500),
         {Q(1): 48}, {Q(1, 2): 352}),
    )
    all_ports = ports(product(PAIRS, PAIRS))
    for flags, traded, psd_gap, score_energy, purity, heavy, light in expected:
        gram = physical_fixture(traded)
        transposed = partial_transpose(gram)
        for physical in (gram, transposed):
            assert physical == [list(col) for col in zip(*physical, strict=True)]
            assert sum(physical[i][i] for i in range(N)) == N
            gap = min(physical[i][i] - sum(abs(physical[i][j]) for j in range(N) if i != j)
                      for i in range(N))
            assert gap == psd_gap > 0
        readings = {p: raw_outcome(gram, *p) for p in all_ports}
        assert len(readings) == 400 and sum(readings.values()) == 16*N
        assert all(raw > 0 for raw in readings.values())
        assert all(raw_outcome(transposed, *port) == raw for port, raw in readings.items())
        assert Counter(abs(readings[p] - 1)/raw_width for p in flags) == heavy
        assert Counter(abs(readings[p] - 1)/raw_width for p in all_ports - flags) == light
        assert max(heavy) <= 1 and max(light) <= Q(1, 2)
        even = [[(left + right)/2 for left, right in zip(a, b, strict=True)]
                for a, b in zip(gram, transposed, strict=True)]
        assert sum((raw - 1)**2 for raw in readings.values()) == score_energy*raw_width**2
        even_energy = Q(1949, 64) if traded else score_energy
        assert frobenius_even_squared(even) == even_energy*raw_width**2
        assert sum(value**2 for row in gram for value in row)/N**2 == purity < Q(49, 625)
    print("48 traded ports pass 22 matching relations and both full endpoint fixtures.")
    return mask



def check_sharp_traded_energies(mask, settings):
    bases = []
    for basis in combinations(PAIRS, 5):
        matrix = [[Q(i in edge) for i in range(D)] + [Q(row == i) for i in range(D)]
                  for row, edge in enumerate(basis)]
        for i in range(D):
            pivot = next((r for r in range(i, D) if matrix[r][i]), None)
            if pivot is None:
                break
            matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
            scale = matrix[i][i]
            matrix[i] = [value/scale for value in matrix[i]]
            for r in range(D):
                if r != i:
                    scale = matrix[r][i]
                    matrix[r] = [a - scale*b
                                 for a, b in zip(matrix[r], matrix[i], strict=True)]
        else:
            doubled = tuple(tuple(2*value for value in row[D:]) for row in matrix)
            assert all(value.denominator == 1 for row in doubled for value in row)
            bases.append((basis, tuple(tuple(map(int, row)) for row in doubled)))
    assert len(bases) == 162

    @lru_cache
    def optimum(widths):
        # The readouts p,q and the row values r are scaled by eight.
        levels = {edge: {s*h + t*k for s, t in product(SIGNS, repeat=2)}
                  for edge, (h, k) in zip(PAIRS, widths, strict=True)}
        maxima = [-1, -1]
        witnesses = [None, None]
        for basis, inverse in bases:
            for right in product(*(levels[edge] for edge in basis)):
                if next((value for value in right if value), 0) < 0:
                    continue
                twice_r = [sum(x*y for x, y in zip(row, right, strict=True))
                           for row in inverse]
                assert all(value % 2 == 0 for value in twice_r)
                r = tuple(value//2 for value in twice_r)
                sums = [r[i] + r[k] for i, k in PAIRS]
                bounds = [(max(-h, total-k), min(h, total+k))
                          for total, (h, k) in zip(sums, widths, strict=True)]
                if any(lo > hi for lo, hi in bounds):
                    continue
                p = [max((lo, hi), key=lambda x: abs(2*x-total))
                     for (lo, hi), total in zip(bounds, sums, strict=True)]
                q = [total-value for total, value in zip(sums, p, strict=True)]
                differences = tuple(a-b for a, b in zip(p, q, strict=True))
                objectives = (
                    2*sum(a*a + b*b for a, b in zip(p, q, strict=True)),
                    2*sum(x*x for x in r) + sum(delta*delta for delta in differences),
                )
                for i, value in enumerate(objectives):
                    if value > maxima[i]:
                        maxima[i] = value
                        witnesses[i] = (r, differences)
        return tuple(Q(value, 64) for value in maxima), tuple(witnesses)

    maxima = []
    witnesses = []
    for b in PAIRS:
        widths = tuple(tuple(4*(1 + ((pair(a, s), pair(b, 1)) in mask))
                             for s in (1, -1)) for a in PAIRS)
        assert all(((pair(a, s), pair(b, 1)) in mask) == ((pair(a, s), pair(b, -1)) in mask)
                   for a, s in product(PAIRS, SIGNS))
        scores, candidates = optimum(widths)
        maxima.append(scores)
        witnesses.append(candidates)
    assert maxima == [
        (18, Q(35, 2)), (12, Q(93, 8)), (11, 10), (11, 10), (12, Q(93, 8)),
        (11, 10), (11, 10), (15, Q(117, 8)), (12, Q(93, 8)), (16, 16),
    ]
    assert tuple(map(sum, zip(*maxima, strict=True))) == (129, 123)

    m = Q(1, 50826)
    M = N*m
    for objective, maximum in enumerate((129, 123)):
        gram = [[Q(i == j) for j in range(N)] for i in range(N)]
        for (j, ell), candidates in zip(PAIRS, witnesses, strict=True):
            r, differences = candidates[objective]
            for i, value in enumerate(r):
                gram[D*i+j][D*i+ell] = gram[D*i+ell][D*i+j] = M*Q(value, 8)
            for (i, k), delta in zip(PAIRS, differences, strict=True):
                gram[D*i+j][D*k+ell] = gram[D*k+ell][D*i+j] = M*Q(delta, 16)
                gram[D*i+ell][D*k+j] = gram[D*k+j][D*i+ell] = M*Q(delta, 16)
        check_physical_even(gram, settings)
        ports = [(pair(a, s), pair(b, t)) for a, b, s, t in product(PAIRS, PAIRS, SIGNS, SIGNS)]
        deviations = {port: raw_outcome(gram, *port) - 1 for port in ports}
        assert all(abs(value) <= (M if port in mask else M/2) for port, value in deviations.items())
        energies = (sum(value**2 for value in deviations.values()), frobenius_even_squared(gram))
        assert energies[objective] == maximum*M*M

    slope = Q(824633, 100000)
    allowance = slope - 9*Q(49, 200)
    assert allowance > 0
    assert allowance**2 - 129*Q(84878083, 300000000) == Q(924789, 10000000000) > 0
    margin = 24 - 123*M*M - Q(5951613, 250000)*(1+slope*M)**2
    assert margin == Q(1309472116301627, 1148125456000000000000) > 0
    print("Sharp traded-mask readout and Frobenius energies give the endpoint 1/50826.")


def check_joint_purity_bound(width_denominator, gap, leftover_cap):
    grid = 10**6

    def ceil_on_grid(value):
        return Q(-((-value.numerator * grid) // value.denominator), grid)

    def lower_root(value):
        assert value >= 0
        lower = Q(isqrt(value.numerator * grid**2 // value.denominator), grid)
        assert lower**2 <= value < (lower + Q(1, grid))**2
        return lower

    width = Q(25, width_denominator)
    even_cap = Q(111, 10) * width
    odd_cap = 1 + Q(824633, 100000) * width
    epsilon = 24 - (24 - even_cap**2 - gap) / odd_cap**2
    initial_leftover_cap = 2 * epsilon * odd_cap
    slack_weight = Q(8, 5)
    centered_norm_cap = Q(81, 10)
    assert Q(111, 10)**2 > 123 and Q(9, 4)**2 > Q(126, 25)
    assert 0 < epsilon < Q(2, 5) and even_cap < 1
    assert 0 < leftover_cap < initial_leftover_cap
    assert odd_cap**2 * (1 - epsilon) - initial_leftover_cap**2 >= (
        slack_weight - 1 + even_cap
    )**2
    assert centered_norm_cap**2 >= 24 * slack_weight**2 + Q(96, 25)

    def leftover_quadratic(t):
        return t**2 - slack_weight*t + gap + 2*even_cap**2 + even_cap*centered_norm_cap

    assert leftover_quadratic(leftover_cap) < 0
    assert leftover_quadratic(initial_leftover_cap) < 0
    delta_cap = ceil_on_grid(
        1 - (6 - Q(9, 2)*even_cap - 2*even_cap**2 - leftover_cap**2 - gap)
        / (6 * odd_cap**2)
    )
    deficit_cap = ceil_on_grid(epsilon + (leftover_cap / odd_cap)**2)
    assert 0 < delta_cap <= Q(1, 40) and 6*delta_cap <= deficit_cap <= Q(3, 10)

    # Bound the derivative on the full interval before checking its right endpoint.
    assert Q(39, 40)*Q(7, 10) > Q(4, 5)**2
    assert Q(43, 10) / (2*Q(4, 5)) < 3
    assert 2*Q(1, 40) < Q(1, 4)**2
    assert 5*Q(1, 4) < 2*Q(4, 5)
    derivative_cap = Q(25, 16) - 4
    assert derivative_cap < 0
    assert 3 - 1 + 4*(Q(4, 5) - Q(1, 4))*derivative_cap < 0

    product_lower = lower_root((1 - delta_cap) * (1 - deficit_cap + 5*delta_cap))
    skew_lower = (
        (lower_root(1 - delta_cap) + lower_root(1 - deficit_cap + 5*delta_cap)) / 2
        - lower_root(2*delta_cap) - Q(1, grid)
    )
    assert skew_lower > 0
    return product_lower - delta_cap - 2 + 2*skew_lower**2


def upper_root(value):
    grid = 10**12
    assert value >= 0
    upper = Q(isqrt(value.numerator * grid**2 // value.denominator) + 1, grid)
    assert (upper - Q(1, grid))**2 <= value < upper**2
    return upper


def common_state_deficit_cap(even_energy, s, tail_passes, *, condition_on_tail=False):
    z = s**2
    assert 0 < even_energy < 1

    def centered_cap(rank):
        return upper_root(Q(rank*(N-rank), N)*even_energy)

    def mass_cap(rank):
        return rank + centered_cap(rank)

    # Raw common-state PSD caps for the sign-count proof.
    target = 24 - even_energy
    negative_energy = 12 + 2*centered_cap(12) + even_energy
    assert 2*s*mass_cap(11) < target
    assert target/(2*s) - mass_cap(11) > s/2
    assert negative_energy + s/2*(mass_cap(12)+mass_cap(11)) < target
    assert negative_energy + 3*s/2*mass_cap(12) - 13*z/2 < target

    # Bound the smaller eigenvalue using parity orthogonality.
    epsilon = 24 - target/z
    U = s/2
    beta = centered_cap(1)
    for b, L, T in tail_passes:
        assert 0 < b < 1
        assert z*b*b <= 1 - 2*centered_cap(23) - 2*even_energy - U*U
        assert L <= 1 - beta + s*b
        assert 0 < T < U < L/2 and L*U/s < 4
        linear_deficit = (epsilon + (U/s)**2)/(1+b)
        slack = L*T - T*T - 2*even_energy
        norm_squared = Q(96, 25) + L**2*linear_deficit**2
        if condition_on_tail:
            # To exclude t >= T, bound (L*t/s - 2)^2 at T on [T, U].
            assert L*U/s < 2
            x = L*T/s
            norm_squared += x*x - 4*x
        assert slack > 0
        assert 0 < norm_squared and slack**2 > even_energy*norm_squared
        U = T

    # The same 18-state cap controls the largest one or two deficits.
    selected_cap = centered_cap(18)
    assert selected_cap < 7
    return 1 - (6 - 2*selected_cap - Q(32, 25)*even_energy - T*T)/(6*z)


def dual_purity_margin(width_denominator):
    M = Q(N, width_denominator)
    even_energy = 123*M**2
    s = 1 + Q(824633, 100000)*M
    z = s**2
    d = common_state_deficit_cap(even_energy, s, (
        (Q(81, 100), Q(9, 5), Q(1, 40)),
        (Q(19, 20), Q(97, 50), Q(11, 500)),
    ))
    D = 6*d
    assert 0 < d <= Q(9, 200) and D <= Q(27, 100)

    # Rectangle projection in the local inverse measurement frame.
    trace_cap = upper_root(Q(48, 25)*129*M*M)
    shift = 1 - (1 + (trace_cap + z*upper_root(Q(84, 25)*even_energy))/4)/z
    ell = Q(7, 4)
    assert 0 < ell <= 1 + z*(1-d)
    for _ in range(8):
        assert 0 < shift < d
        remainder = max(
            Q(84, 25)*(1+z*(1-shift)-ell)**2,
            Q(84, 25)*(1+z*(1-d)-ell)**2 + z*(1+d)*4*z*(d-shift),
        )
        total_cap = ell*trace_cap + upper_root(even_energy*remainder)
        updated = 1 - (1 + total_cap/4)/z
        assert 0 < updated < d
        shift = max(shift, updated)

    assert 0 < shift < d
    # Low-k contradiction and derivative bounds on the full interval.
    assert 50*d < Q(8, 5)**2 and 2*d <= Q(3, 10)**2
    assert (1-d)*(1-D) > Q(4, 5)**2
    assert 1-D > Q(4, 5)**2 and 1-d > Q(4, 5)**2
    assert (4+D)/(2*Q(4, 5)) < 3
    assert 5/(4*Q(4, 5)) - Q(10, 3) < -1
    # At the endpoint both radicals have the same argument 1-d.
    w = 1 - 4*shift
    assert w > 0
    return w*w - 32*(d-shift)*(1-d)


def refined_traded_width_endpoint(width_denominator):
    M = Q(N, width_denominator)
    F, E = 123*M**2, 129*M**2
    s = 1 + Q(824633, 100000)*M
    z = s**2
    d = common_state_deficit_cap(F, s, (
        (Q(81, 100), Q(9, 5), Q(29, 1000)),
        (Q(19, 20), Q(97, 50), Q(1, 40)),
    ))
    D = 6*d
    assert 0 < d <= Q(1, 20) and D <= Q(3, 10)
    trace_cap = upper_root(Q(48, 25)*E)
    h = 1 - (1 + (trace_cap + z*upper_root(Q(84, 25)*F))/4)/z
    ell = Q(173, 100)
    assert ell <= 1 + z*(1-d)

    # The centered even remainder is convex after bounding the coefficient
    # of u by its value at d and substituting u <= 4*z*(delta-h).
    cross_coefficient = z - Q(8, 25)*(1 + z*(1-d) - ell)
    assert cross_coefficient > 0

    def remainder_bound(delta, shift):
        alpha = 1 + z*(1-delta) - ell
        return Q(84, 25)*alpha**2 + 4*z*cross_coefficient*(delta-shift)

    for _ in range(8):
        assert 0 < h < d
        bound = max(remainder_bound(h, h), remainder_bound(d, h))
        update = 1 - (1 + (ell*trace_cap + upper_root(F*bound))/4)/z
        assert 0 < update < d
        h = max(h, update)

    return traded_leakage_endpoint(d, h)


def traded_leakage_endpoint(d, h, *, leakage_scale=Q(1)):
    D = 6*d
    # The low-k triangle and derivative bounds hold on the entire interval.
    assert 0 < h < d
    assert 2*d <= Q(8, 25)**2
    assert 1-d > Q(4, 5)**2 and 1-D > Q(4, 5)**2
    assert (1-d)*(1-D) > Q(4, 5)**2
    assert (4+D)/(2*Q(4, 5)) < 3
    assert leakage_scale >= 1
    w_bar = upper_root(2*(d-h)/leakage_scale)
    assert leakage_scale*w_bar <= Q(8, 25)
    k0 = upper_root(1-d) - Q(1, 10**12) - w_bar
    assert k0 > w_bar > 0
    eta = 1/Q(8, 25) - 5/(4*Q(4, 5))
    assert eta == Q(25, 16) and 4*k0*eta > 3

    seed = 2*k0*k0 - 1 - d
    coefficient = (k0-w_bar)/(4*w_bar*(k0+w_bar))
    assert coefficient > 0
    feedback = 4*k0*coefficient
    assert 1-4*h > 0
    old_margin = (1-4*h)**2 - 32*(d-h)*(1-d)
    return d, h, w_bar, k0, seed, feedback, old_margin


def check_refined_traded_width():
    d, h, w_bar, k0, seed, feedback, old_margin = refined_traded_width_endpoint(12797)
    assert d == Q(2001889727312969516, 42270531118635765625)
    assert h == Q(1049274864700014458927, 67632849789817225000000)
    assert w_bar == Q(25236764103, 10**11)
    assert k0 == Q(144733132379, 2*10**11)
    assert Q(2498, 10**8) < seed < Q(2499, 10**8)
    assert Q(13846, 10**4) < feedback < Q(13847, 10**4)
    assert -Q(911, 10**4) < old_margin < -Q(910, 10**4)

    _, _, _, _, wider_seed, wider_feedback, _ = refined_traded_width_endpoint(12796)
    assert -Q(1202, 10**8) < wider_seed < -Q(1201, 10**8)
    assert wider_feedback > 1
    print("PASS exact sufficient width 1/12797 for strict raw PPT purity below 49.")


def quadratic_traded_width_endpoint(width_denominator, *, condition_on_tail=False):
    M = Q(N, width_denominator)
    F, E = 123*M**2, 129*M**2
    s = 1 + Q(824633, 100000)*M
    z = s**2
    if condition_on_tail:
        first_tail, second_tail = Q(27, 1000), Q(119, 5000)
    else:
        first_tail, second_tail = Q(29, 1000), Q(1, 40)
    d = common_state_deficit_cap(F, s, (
        (Q(81, 100), Q(9, 5), first_tail),
        (Q(19, 20), Q(97, 50), second_tail),
    ), condition_on_tail=condition_on_tail)
    assert 0 < d <= Q(1, 20)
    trace_cap = upper_root(Q(48, 25)*E)
    h = 1 - (1 + (trace_cap + z*upper_root(Q(84, 25)*F))/4)/z
    ell = Q(173, 100)
    assert 1 < ell <= 1 + z*(1-d)
    a = 4 + trace_cap

    # This lower bound on the u derivative is uniform on the rectangle
    # 0 <= delta <= d, 0 <= u <= 4*z*d.
    assert z - Q(8, 25)*(1+z-ell) - Q(8, 25)*z*d > 0

    def remainder_bound(delta, shift):
        alpha = 1 + z*(1-delta) - ell
        u = 4*z*(delta-shift)
        return Q(84, 25)*alpha**2 + (z-Q(8, 25)*alpha)*u - u**2/25

    for _ in range(8):
        assert 0 < h < d
        # Substitution gives a convex quadratic with leading term 4*z**2.
        remainder = max(remainder_bound(h, h), remainder_bound(d, h))
        total_cap = ell*trace_cap + upper_root(F*remainder)
        excess = total_cap - trace_cap
        assert excess > 0
        # For a rectangle trace L >= a, L + (L-a)**2/a <= 4+total_cap.
        rectangle_cap = (a + upper_root(a*a + 4*a*excess))/2
        assert rectangle_cap > a
        assert rectangle_cap*(rectangle_cap-a) > a*excess
        update = 1 - rectangle_cap/(4*z)
        assert 0 < update < d
        h = max(h, update)

    return traded_leakage_endpoint(d, h)


def check_quadratic_traded_width():
    d, h, w_bar, k0, seed, feedback, _ = quadratic_traded_width_endpoint(12773)
    assert d == Q(23977859249200439737, 505375646635629187500)
    assert h == Q(21049943732185330673, 1347668391028344500000)
    assert w_bar == Q(63073458247, 250000000000)
    assert k0 == Q(72369509279, 100000000000)
    assert Q(2355, 10**8) < seed < Q(2356, 10**8)
    assert Q(13854, 10**4) < feedback < Q(13855, 10**4)

    _, _, _, _, wider_seed, wider_feedback, _ = quadratic_traded_width_endpoint(12772)
    assert -Q(1345, 10**8) < wider_seed < -Q(1344, 10**8)
    assert wider_feedback > 1
    print("PASS exact sufficient width 1/12773 for strict raw PPT purity below 49.")


def check_conditioned_traded_width():
    d, h, _, _, seed, feedback, old_margin = quadratic_traded_width_endpoint(
        12769, condition_on_tail=True
    )
    assert d == Q(23965615677741438739, 505064194837629187500)
    assert h == Q(2104342189761016093, 134683785290034450000)
    assert Q(850, 10**8) < seed < Q(851, 10**8)
    assert Q(13854, 10**4) < feedback < Q(13855, 10**4)
    assert old_margin < 0
    assert quadratic_traded_width_endpoint(12769)[4] < 0

    _, _, _, _, wider_seed, wider_feedback, _ = quadratic_traded_width_endpoint(
        12768, condition_on_tail=True
    )
    assert -Q(2852, 10**8) < wider_seed < -Q(2851, 10**8)
    assert wider_feedback > 1
    print("PASS exact sufficient width 1/12769 for strict raw PPT purity below 49.")


def joint_traded_deficit_cap(F, s):
    z = s*s
    target = 24-F
    assert 0 < F < 1 and 1 < z < Q(8, 5)

    grid_unit = Q(1, 10**12)

    def centered_cap(rank):
        return upper_root(Q(rank*(25-rank), 25)*F)

    cap1, cap11, cap12, cap18, cap23 = map(centered_cap, (1, 11, 12, 18, 23))
    mass11, mass12 = 11+cap11, 12+cap12
    negative_energy = 12+2*cap12+F
    assert 2*s*mass11 < target
    assert target/(2*s)-mass11 > s/2
    assert negative_energy+s/2*(mass12+mass11) < target
    assert negative_energy+3*s/2*mass12-13*z/2 < target
    assert cap18 < 7

    # The grid splits at zero and its clipped intervals cover [-cap1, cap1].
    step = Q(1, 10000)
    count = cap1 // step + 1
    critical = upper_root(Q(18, 175)*F)
    U = s/2
    for _ in range(4):
        # b lower-bounds a_i/s on all 24 large eigendirections.
        b = upper_root((1-2*cap23-2*F-U*U)/z)-grid_unit
        L = 1-cap1+s*b
        assert 0 < b < 1 and z*b*b <= 1-2*cap23-2*F-U*U
        assert L > 0
        R = (1-b)*(24+(U*U-target)/z)/(1+b)
        c = 25*L/(24*s)
        assert R >= 0 and c*U < 2
        max_tail = Q(0)
        max_joint = None
        for i in range(-count, count):
            a = max(-cap1, i*step)
            end = min(cap1, (i+1)*step)
            assert a <= end and (end <= 0 or a >= 0)
            residual = F-Q(25, 24)*min(a*a, end*end)
            if residual < 0:
                continue
            slope = L-c*a
            assert slope > 2*U
            numerator = 2*F-2*a+L*upper_root(residual*R)
            if numerator < 0:
                continue
            discriminant = slope*slope-4*numerator
            assert discriminant > 0
            lower_radical = upper_root(discriminant)-grid_unit
            assert lower_radical >= 0
            tail = min(U, 2*numerator/(slope+lower_radical))
            max_tail = max(max_tail, tail)

            # v is the sum of the 18 selected diagonals of V. Its conditional
            # upper bound peaks at -sqrt(18F/175) as a function of v_0.
            if end <= -critical:
                endpoint = end
            elif a >= -critical+grid_unit:
                endpoint = a
            else:
                endpoint = None
            if endpoint is None:
                selected = cap18
            else:
                sq = F-Q(25, 24)*endpoint*endpoint
                assert sq >= 0
                selected = min(cap18, -Q(3, 4)*endpoint+upper_root(Q(9, 2)*sq))

            assert selected+end < 6
            # Minimize v_0^2+(selected+v_0)^2/6 on this same bin.
            diag = min(max(-selected/7, a), end)
            joint = 18+2*selected+F-diag*diag-(selected+diag)**2/6+tail*tail
            if max_joint is None or joint > max_joint:
                max_joint = joint
        assert max_joint is not None
        U = min(U, Q((max_tail*10**8)//1+1, 10**8))

    return 1 - (target - max_joint) / (6*z)


def traded_rectangle_trace_cap(E, z, *, sharpen_tangent):
    trace_cap = upper_root(Q(48, 25)*E)
    a = 4 + trace_cap
    assert z < Q(8, 5)
    if sharpen_tangent:
        # On the tangent branch L_R >= a, so H = 1 + L_R/4 >= 1 + a/4.
        discount = E*(Q(4, 5)-z/(1+a/4))/(2*trace_cap)
    else:
        discount = E*(Q(8, 5)-z)/(2*trace_cap*(1+z))
    theta = a*discount/(4*z)
    assert 0 < theta and a + 4*z*theta <= a*a/4
    return a, theta


def discounted_traded_width_endpoint(
    width_denominator, *, sharpen_tangent=False, odd_slope=Q(824633, 100000)
):
    M = Q(N, width_denominator)
    F, E = 123*M*M, 129*M*M
    s = 1 + odd_slope*M
    z = s*s
    d = joint_traded_deficit_cap(F, s)
    a, theta = traded_rectangle_trace_cap(E, z, sharpen_tangent=sharpen_tangent)
    h = 1 - a*a/(16*z)
    return traded_leakage_endpoint(d, h, leakage_scale=1+theta)


def check_discounted_traded_width():
    _, _, _, _, seed, feedback, _ = discounted_traded_width_endpoint(12433)
    assert Q(3012, 10**8) < seed < Q(3013, 10**8)
    assert Q(13969, 10**4) < feedback < Q(13970, 10**4)

    _, _, _, _, wider_seed, wider_feedback, _ = discounted_traded_width_endpoint(12432)
    assert -Q(778, 10**8) < wider_seed < -Q(777, 10**8)
    assert wider_feedback > 1
    assert Q(1, 12769) < Q(1, 12454) < Q(1, 12433)
    print("PASS exact sufficient width 1/12433 for strict raw PPT purity below 49.")


def check_sharpened_traded_width():
    _, _, _, _, seed, feedback, _ = discounted_traded_width_endpoint(
        12432, sharpen_tangent=True
    )
    assert Q(1176, 10**8) < seed < Q(1177, 10**8)
    assert Q(139687133, 10**8) < feedback < Q(139687134, 10**8)

    _, _, _, _, wider_seed, wider_feedback, _ = discounted_traded_width_endpoint(
        12431, sharpen_tangent=True
    )
    assert -Q(2615, 10**8) < wider_seed < -Q(2614, 10**8)
    assert wider_feedback > 1
    assert Q(1, 12433) < Q(1, 12432)
    print("PASS exact sufficient width 1/12432 for strict raw PPT purity below 49.")


def traded_dual_cover(k, a, b, c, cap):
    g_decay, d_decay = a - c/10, b - Q(3, 5)*c
    assert min(g_decay, d_decay, c) > 0

    def affine_bound(g, d):
        return k + Q(7, 50)*c - g_decay*g - d_decay*d

    def box_bound(g_lo, g_hi, d_lo, d_hi):
        # Bound the Schmidt tail t and the squared norm of Z - 2ZZ^T Z.
        tail = g_hi/(2 - 8*g_hi)
        for _ in range(2):
            assert 0 <= tail < Q(1, 2)
            tail = g_hi/(2 - 4*tail)
        assert 0 <= tail < Q(1, 2)
        residual = g_hi*(1 + (Q(2, 3) + Q(4, 3)*tail)*tail)/(2 - 4*tail)
        leading = Q(2, 25) + (Q(3, 5) + upper_root(Q(4, 5)*d_hi))*d_hi
        entry = min(
            Q(1, 5) + upper_root(Q(2, 5)*d_hi),
            (upper_root(Q(2, 25)) + upper_root(d_hi) + upper_root(residual))**2,
        )
        fourth_moment = (upper_root(leading) + upper_root(residual*entry))**2
        return min(affine_bound(g_lo, d_lo), k - a*g_lo - b*d_lo + c*fourth_moment)

    g_cut, d_cut = Q(2, 25), Q(1, 25)
    assert 0 < g_cut < Q(1, 4) and d_cut > 0
    max_bound = max(affine_bound(g_cut, 0), affine_bound(0, d_cut))
    assert max_bound < cap
    boxes = [(Q(0), g_cut, Q(0), d_cut, 0)]
    leaves = max_depth = 0
    while boxes:
        g_lo, g_hi, d_lo, d_hi, depth = boxes.pop()
        bound = box_bound(g_lo, g_hi, d_lo, d_hi)
        if bound < cap:
            leaves += 1
            max_depth = max(max_depth, depth)
            max_bound = max(max_bound, bound)
        else:
            assert depth < 30
            if a*(g_hi - g_lo) >= b*(d_hi - d_lo):
                mid = (g_lo + g_hi)/2
                boxes.extend(((g_lo, mid, d_lo, d_hi, depth + 1),
                              (mid, g_hi, d_lo, d_hi, depth + 1)))
            else:
                mid = (d_lo + d_hi)/2
                boxes.extend(((g_lo, g_hi, d_lo, mid, depth + 1),
                              (g_lo, g_hi, mid, d_hi, depth + 1)))

    return leaves, max_depth, max_bound


def check_shifted_traded_dual():
    shift = Q(47, 200)
    slope = Q(206, 25)
    k = Q(247, 450) - Q(71, 50)*shift + Q(29, 25)*shift**2
    a = Q(1, 6) - shift/2 + Q(3, 4)*shift**2
    b = Q(11, 36) - Q(3, 4)*shift**2
    c = Q(1, 9) + shift**2/4
    cap = Q(2401, 8256)
    allowance = slope - 9*shift
    assert allowance > 0 and allowance**2 == 129*cap
    assert slope < Q(824633, 100000)
    leaves, max_depth, max_bound = traded_dual_cover(k, a, b, c, cap)
    assert (leaves, max_depth) == (2090, 20)
    assert cap - max_bound == Q(2944163971066786348717, 241875000000000000000000000000) > 0
    print(f"PASS shifted odd dual at shift {shift}, slope {slope}, and residual cap {cap} "
          f"on {leaves} closed boxes (maximum depth {max_depth}) and the outer region.")
    return slope


def check_shifted_traded_width():
    slope = check_shifted_traded_dual()
    grid = 10**12
    for denominator, seed_lower, feedback_lower in (
        (12431, 24075911, 1396733663348),
        (Q(62152, 5), 1331837, 1396650727525),
        (12430, -13831704, 1396595436302),
    ):
        _, _, _, _, seed, feedback, _ = discounted_traded_width_endpoint(
            denominator, sharpen_tangent=True, odd_slope=slope
        )
        assert Q(seed_lower, grid) < seed < Q(seed_lower + 1, grid)
        assert Q(feedback_lower, grid) < feedback < Q(feedback_lower + 1, grid)
        assert feedback > 1 and (seed > 0 if denominator != 12430 else seed < 0)
        print(f"Shifted dual at {1/Q(denominator)}: "
              f"seed ({seed_lower},{seed_lower + 1})/10^12, "
              f"feedback ({feedback_lower},{feedback_lower + 1})/10^12.")

    assert Q(1, 12432) < Q(1, 12431) < Q(5, 62152) < Q(1, 12430)
    print("PASS exact sufficient width 5/62152 for strict raw PPT purity below 49.")


def check_weighted_shifted_traded_dual():
    shift = Q(1, 4)
    theta = Q(3, 10)
    slope = Q(82303, 10000)
    energy = (1-theta)*129 + theta*123
    eigenvalues = (Q(1), Q(3, 2), Q(9, 4), Q(4), Q(6))
    weights = tuple((1-shift*f)**2 / ((1-theta)*f + theta) for f in eigenvalues)
    assert energy == Q(636, 5)
    assert weights == (Q(9, 16), Q(125, 432), Q(49, 480), 0, Q(1, 18))

    def residual(g, d, q):
        # These five squared components come from the inverse frame of P_0.
        u, h = (1-g)/2, Q(2, 5)+d
        components = (
            (1+u)/2 - h + q,
            (6*h-2*u)/5 - 2*q,
            q - Q(1, 25) - d/5,
            (2*u-h)/5,
            d/5,
        )
        return sum(weight*component for weight, component in zip(weights, components, strict=True))

    k = residual(Q(0), Q(0), Q(0))
    a = k - residual(Q(1), Q(0), Q(0))
    b = k - residual(Q(0), Q(1), Q(0))
    c = residual(Q(0), Q(0), Q(1)) - k
    assert (k, a, b, c) == (Q(59143, 216000), Q(143, 1728), Q(539, 2400), Q(371, 4320))

    allowance = slope - 9*shift
    assert allowance > 0 and slope < Q(206, 25)
    cap = allowance**2 / energy
    assert cap == TRADED_SCHMIDT_CAP
    leaves, max_depth, max_bound = traded_dual_cover(k, a, b, c, cap)
    assert (leaves, max_depth) == (2213, 22)
    slack = cap - max_bound
    assert slack == Q(44780950292935915577, 9158400000000000000000000000) > 0
    print(f"PASS weighted shifted odd dual at shift {shift}, theta {theta}, slope {slope}, "
          f"and residual cap {cap} on {leaves} closed boxes (maximum depth {max_depth}) "
          f"and the outer region. Exact slack {slack}.")
    return slope


def check_weighted_shifted_traded_width():
    slope = check_weighted_shifted_traded_dual()
    grid = 10**12
    for width, seed_lower, feedback_lower in (
        (Q(2, 24857), 6272202, 1396388936156),
        (Q(3, 37285), -46378, 1396365897218),
    ):
        _, _, _, _, seed, feedback, _ = discounted_traded_width_endpoint(
            1/width, sharpen_tangent=True, odd_slope=slope
        )
        assert Q(seed_lower, grid) < seed < Q(seed_lower + 1, grid)
        assert Q(feedback_lower, grid) < feedback < Q(feedback_lower + 1, grid)
        assert feedback > 1
        print(f"Weighted shifted dual at {width}: "
              f"seed ({seed_lower},{seed_lower + 1})/10^12, "
              f"feedback ({feedback_lower},{feedback_lower + 1})/10^12.")

    assert Q(2, 24857) - Q(5, 62152) == Q(19, 1544912264) > 0
    assert Q(2, 24857) < Q(3, 37285)
    print("PASS exact sufficient width 2/24857 for strict raw PPT purity below 49.")
    return slope


def joint_traded_trace_margin(denominator, slope):
    grid = 10**12
    M = Q(N, denominator)
    F, E = 123 * M**2, 129 * M**2
    s = 1 + slope * M
    z = s**2
    d = joint_traded_deficit_cap(F, s)
    assert 0 < F < 1 and 1 < z < Q(8, 5)
    b, theta = traded_rectangle_trace_cap(E, z, sharpen_tangent=True)
    h = 1 - b*b/(16*z)
    g = 1 + theta
    assert 0 < h < d < 1 and 1 - 6*d + 5*h > 0
    grid_step = Q(1, grid)
    w_bar = upper_root(2*(d-h)/g)
    r_lo = upper_root(1-d) - grid_step
    k0 = r_lo - w_bar
    assert k0 > w_bar > 0
    b_lo = upper_root(1 - 6*d + 5*h) - grid_step
    p_lo = upper_root((1-d)*(1-6*d+5*h)) - grid_step
    assert b_lo > 0 and p_lo > 0
    assert 3*w_bar < (r_lo + b_lo)/2
    K_derivative_hi = Q(5, 4)/b_lo - 1/(g*w_bar)
    psi_derivative_hi = (4+6*d)/(2*p_lo) + 4*k0*K_derivative_hi
    assert K_derivative_hi < 0 and psi_derivative_hi < 0
    feedback = k0*(k0-w_bar)/(w_bar*(k0+w_bar))
    assert feedback > 1
    # The earlier separate contraction estimate used this seed.
    old_seed = 2*k0*k0 - 1 - d
    assert old_seed < 0

    L0 = z * (9*(1-d) + 8*(d-h)/g + 2*k0*k0)
    n = 10
    # B = 2 P_R + P_T has diagonal multiplicities 2,2,2,2,1,1.
    v_even_sq = 18 - Q(n*n, 25)
    alice_trace_sq = sum((j - Q(n, 5))**2 for j in (6, 4, 0, 0, 0))
    bob_trace_sq = sum((j - Q(n, 5))**2 for j in (4, 4, 1, 1, 0))
    v_norm_bound = v_even_sq - Q(3, 20)*(alice_trace_sq + bob_trace_sq)
    assert (alice_trace_sq, bob_trace_sq, v_norm_bound) == (32, 14, Q(71, 10))
    v_hi = upper_root(E*v_norm_bound)
    assert L0 > n+v_hi and z-2*(n+L0)/25 < 0

    q = 4*(1+z*(1-d)) - 2*(1+z)
    assert q > 0
    alice_first = q + 2
    alice_second = q + 2*z*k0*k0
    marginal_lower = (alice_first**2 + alice_second**2
                      + (alice_first+alice_second)**2/3 + Q(10, 3)*q*q)
    observable_bound = (18 + 32*z*(1-h) + z*(L0+b*b/2)
                        - (n+L0)**2/25 - Q(3, 20)*marginal_lower)
    assert observable_bound > 0
    lhs = L0-n+(L0-n-v_hi)**2/(n+v_hi)
    upper = upper_root(E*observable_bound)
    margin = lhs - upper
    for label, value in (
        ("d", d), ("h", h), ("g", g), ("w_bar", w_bar), ("k0", k0),
        ("feedback", feedback), ("old_seed", old_seed),
        ("K_derivative_hi", K_derivative_hi), ("psi_derivative_hi", psi_derivative_hi),
        ("L0", L0), ("v_hi", v_hi), ("marginal_lower", marginal_lower),
        ("B_hi", observable_bound), ("PPT_lhs", lhs), ("PPT_rhs_hi", upper),
        ("contradiction_margin", margin),
    ):
        lower = value * grid // 1
        print(f"m=1/{denominator} {label} [{lower},{lower + 1})/10^12")
    return margin


def check_joint_traded_trace_width(mask, slope, ray_upper_squared):
    serialized = dumps(
        sorted((a, b, s, t) for (a, s), (b, t) in mask),
        separators=(",", ":"),
    )
    mask_hash = sha256(serialized.encode()).hexdigest()
    assert mask_hash == "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
    print(f"PASS canonical traded mask SHA256 {mask_hash}")

    grid = 10**12
    margin = joint_traded_trace_margin(10687, slope)
    assert Q(36340310, grid) <= margin < Q(36340311, grid)
    next_margin = joint_traded_trace_margin(10686, slope)
    assert Q(-6864850, grid) <= next_margin < Q(-6864849, grid)

    baseline, improved = Q(2, 24857), Q(1, 10687)
    assert improved - baseline == Q(3483, 265646759) > 0
    assert improved / baseline - 1 == Q(3483, 21374)
    assert improved**2 < ray_upper_squared
    assert (improved/16, improved/32) == (Q(1, 170992), Q(1, 341984))
    print(f"PASS m_* > {improved}; exact increase {improved-baseline}; relative gain {improved/baseline-1}")
    print("PASS identical scalar certificate at 1/10686 has negative contradiction margin.")


def traded_triangle(data, expected_denominator):
    denominator = data["denominator"]
    upper = data["upper_triangle"]
    assert type(denominator) is int and denominator == expected_denominator
    assert list(map(len, upper)) == list(range(N, 0, -1))
    assert all(type(value) is int for row in upper for value in row)
    return [[Q(upper[min(i, j)][abs(i-j)], denominator)
             for j in range(N)] for i in range(N)]


def read_traded_ray(filename):
    data = loads(Path(__file__).with_name(filename).read_text())
    return traded_triangle(data, 10**12)


def traded_ports():
    for a, b, s, t in product(PAIRS, PAIRS, SIGNS, SIGNS):
        yield pair(a, s), pair(b, t)


def check_traded_ppt_pencil(mask, centered, shift, *, grid=None):
    gamma = partial_transpose(centered)
    check_psd = run_path(str(Path(__file__).with_name("flat-product-ppt-signed-orbits.py")))["check_psd"]
    for value in (centered, gamma):
        assert all(value[i][j] == value[j][i] for i, j in product(range(N), repeat=2))
        assert sum(value[i][i] for i in range(N)) == 0
        shifted = [[(1-shift)*(i == j) + value[i][j]
                    for j in range(N)] for i in range(N)]
        if grid is not None:
            # The entrywise rounding residual has Frobenius norm < N in grid units.
            # Subtracting N*I makes a PSD check imply strict positivity before rounding.
            shifted = [[grid * entry // 1 - N * (i == j)
                        for j, entry in enumerate(row)] for i, row in enumerate(shifted)]
        check_psd(shifted)

    wide_widths, narrow_widths = [], []
    for port in traded_ports():
        score = raw_outcome(centered, *port)
        assert score == raw_outcome(gamma, *port)
        deviation = score / N
        assert 0 <= Q(1, N) + deviation <= 1
        widths = wide_widths if port in mask else narrow_widths
        widths.append(abs(deviation))
    assert (len(wide_widths), len(narrow_widths)) == (48, 352)
    energy = sum(value**2 for row in centered for value in row)
    return energy, max(wide_widths), max(narrow_widths)


def check_critical_traded_width(mask):
    margin = dual_purity_margin(14060)
    assert Q(2331, 10**7) < margin < Q(2332, 10**7)
    assert dual_purity_margin(14050) < 0

    ray = read_traded_ray("flat-product-four-port-traded-ray.json")
    energy, wide, narrow = check_traded_ppt_pencil(mask, ray, Q(1, 10**9))
    assert (wide, 2*narrow) == (Q(354259996059, 10**14), Q(354259996034, 10**14))
    assert energy == Q(24000092039919209651037354, 10**24)
    crossing_squared = 24/energy
    assert 0 < crossing_squared < 1
    upper_square = crossing_squared * max(wide, 2*narrow)**2
    assert upper_square == Q(125500144807722695531481, 10000038349966337354598897500)
    assert Q(3542593167680, 10**15)**2 < upper_square < Q(3542593167681, 10**15)**2
    print("PASS exact lower width 1/14060 and the 400-port PPT ray upper bracket.")
    return upper_square


def improve_rational_traded_witness(centered):
    gamma = partial_transpose(centered)
    even = [[(centered[i][j] + gamma[i][j])/2 for j in range(N)] for i in range(N)]
    odd = [[(centered[i][j] - gamma[i][j])/2 for j in range(N)] for i in range(N)]
    even_energy = sum(value**2 for row in even for value in row)
    odd_energy = sum(value**2 for row in odd for value in row)
    assert even_energy > 0 and odd_energy > 0 and even_energy + odd_energy == 24
    parameter = Q(7, 10**12)
    q = even_energy*odd_energy*parameter**2
    even_scale = (1 - q - 2*odd_energy*parameter)/(1 + q)
    odd_scale = (1 - q + 2*even_energy*parameter)/(1 + q)
    assert 0 < even_scale < 1
    improved = [[even_scale*even[i][j] + odd_scale*odd[i][j]
                 for j in range(N)] for i in range(N)]
    return improved, even_scale


def check_refined_traded_upper(mask, previous_square):
    ray = read_traded_ray("flat-product-four-port-refined-traded-ray.json")
    energy, wide, narrow = check_traded_ppt_pencil(mask, ray, Q(1, 10**9))
    assert energy == Q(12000000065073750130793061, 500000000000000000000000)
    assert wide == Q(44281637401, 12500000000000)
    assert narrow == Q(177126549583, 100000000000000)
    assert energy > 24 and 2*narrow < wide
    upper_square = (24/energy) * wide**2
    assert upper_square == Q(31373814574618272556816, 2500000013557031277248554375)
    assert Q(354253098247, 10**14)**2 < upper_square < Q(354253098248, 10**14)**2
    print(f"PASS exact refined 400-port PPT ray with upper width squared {upper_square}.")

    # Reconstruct the rational state at purity 49/625 from the same ray.
    reference = [[0] * N for _ in range(N)]
    for i, j, value in ((1, 24, -1), (2, 23, 1), (3, 22, -1), (4, 21, 1),
                        (6, 19, -1), (7, 18, -1), (8, 17, 1), (9, 16, 1),
                        (11, 19, 1), (12, 18, 1), (13, 17, -1), (14, 16, -1)):
        reference[i][j] = reference[j][i] = value
    separation = sum((ray[i][j] - reference[i][j])**2
                     for i, j in product(range(N), repeat=2))
    weight = (energy - 24) / separation
    witness = [[(1-weight)*ray[i][j] + weight*reference[i][j]
                for j in range(N)] for i in range(N)]
    energy, wide, narrow = check_traded_ppt_pencil(mask, witness, Q(1, 10**10))
    assert energy == 24 and (N + energy) / N**2 == Q(49, 625)
    assert wide == Q(2248653796736561625494672, 634759105150243753269826525)
    assert narrow == Q(1124326898234981401007422, 634759105150243753269826525)
    assert 2*narrow < wide and upper_square < wide**2 < previous_square
    print(f"PASS exact rational 400-port PPT witness at purity 49/625 and width {wide}.")

    improved, even_scale = improve_rational_traded_witness(witness)
    improved_energy, improved_wide, improved_narrow = check_traded_ppt_pencil(
        mask, improved, Q(1, 10**11)
    )
    assert improved_energy == 24
    assert (improved_wide, improved_narrow) == (even_scale*wide, even_scale*narrow)
    assert 2*improved_narrow < improved_wide < Q(3542530982, 10**12)
    assert Q(3542530982, 10**12)**2 < upper_square
    print("PASS exact improved rational 400-port PPT witness at purity 49/625 "
          "and width below 3542530982/10^12, strictly below both refined upper witnesses.")
    return improved, improved_wide


def matrix_inner(left, right):
    return sum(a*b for lrow, rrow in zip(left, right, strict=True)
               for a, b in zip(lrow, rrow, strict=True))


def tighter_traded_witness(anchor, target):
    # Project onto the tangent space at the traceless anchor, then use
    # the rational stereographic chart of the radius-sqrt(24) sphere.
    mean = sum(target[i][i] for i in range(N)) / N
    projection = matrix_inner(target, anchor) / 24
    tangent = [[(target[i][j] - mean*(i == j) - projection*anchor[i][j])/2
                for j in range(N)] for i in range(N)]
    assert sum(tangent[i][i] for i in range(N)) == matrix_inner(tangent, anchor) == 0
    energy = matrix_inner(tangent, tangent)
    return [[((24-energy)*anchor[i][j] + 48*tangent[i][j])/(24+energy)
             for j in range(N)] for i in range(N)]


def check_traded_neighborhood(mask, witness, dual):
    assert dual.keys() == {"denominator", "positive", "negative", "factors"}
    positive, negative = dual["positive"], dual["negative"]
    assert len(positive) == len(negative) == 400
    assert all(type(weight) is int and weight >= 0 for weight in positive + negative)
    assert sum(weight > 0 for weight in positive + negative) == 288
    total = sum(positive) + sum(negative)
    weighted = [[Q(0)] * N for _ in range(N)]
    for port, plus, minus in zip(traded_ports(), positive, negative, strict=True):
        weight = Q((plus-minus)*(1 if port in mask else 2), total)
        if weight:
            for (i, k), a in projector(port[0]).items():
                for (j, l), b in projector(port[1]).items():
                    weighted[D*i+j][D*k+l] += weight*a*b

    denominator = dual["denominator"]
    assert type(denominator) is int and denominator == 10**16

    def gram(rows):
        assert len(rows) == N and all(len(row) == 9 for row in rows)
        assert all(type(value) is int for row in rows for value in row)
        return [[Q(sum(a*b for a, b in zip(row, col, strict=True)), denominator**2)
                 for col in rows] for row in rows]

    primal, transposed = map(gram, dual["factors"])
    gamma = partial_transpose(transposed)
    support = [[weighted[i][j] - primal[i][j] - gamma[i][j]
                for j in range(N)] for i in range(N)]
    pairing = matrix_inner(support, witness)
    slope = pairing / 24
    mean = sum(support[i][i] for i in range(N)) / N
    residual = [[support[i][j] - slope*witness[i][j] - mean*(i == j)
                 for j in range(N)] for i in range(N)]
    residual_cap = Q(3, 200000000)
    assert matrix_inner(residual, residual) < residual_cap**2
    assert Q(3704, 10**5) < slope < Q(3705, 10**5)
    intercept = pairing - sum(primal[i][i] + transposed[i][i] for i in range(N))
    assert Q(3542530827961619, 10**18) < intercept/N < Q(3542530827961620, 10**18)
    radius = Q(1, 10**6)
    local_floor = (intercept - slope*radius**2/2 - residual_cap*radius) / N
    assert Q(3542530827960278, 10**18) < local_floor < Q(3542530827960279, 10**18)
    print("PASS exact local PPT width above 3542530827960278/10^18 within raw radius 1/10^6.")


def check_rational_traded_upper_fixture(mask, filename):
    path = Path(__file__).with_name(filename)
    fixture = loads(path.read_bytes())
    assert fixture.keys() == {"denominator", "upper_triangle"}
    denominator = fixture["denominator"]
    assert type(denominator) is int and denominator > 0
    centered = traded_triangle(fixture, denominator)
    energy, wide, narrow = check_traded_ppt_pencil(mask, centered, Q(1, 10**18), grid=10**24)
    assert energy == 24 and Q(N + energy, N**2) == Q(49, 625)

    probabilities = {port: (1 + raw_outcome(centered, *port))/N for port in traded_ports()}
    assert len(probabilities) == 400 and mask <= probabilities.keys()
    assert all(value > 0 for value in probabilities.values())
    assert sum(value/16 for value in probabilities.values()) == 1
    width = max(wide, 2*narrow)
    assert wide < width
    binding = (pair((1, 4), -1), pair((0, 4), -1))
    assert binding not in mask and probabilities[binding] == Q(1, N) - width/2
    assert [port for port, value in probabilities.items()
            if (1 if port in mask else 2)*abs(value - Q(1, N)) == width] == [binding]
    return centered, width


def check_tangent_traded_upper(mask, baseline_width):
    _, width = check_rational_traded_upper_fixture(
        mask, "flat-product-four-port-tangent-ppt.json"
    )
    assert width < baseline_width, "tangent witness must strictly improve the exact rational width"
    lower = Q(354253082797682395182416, 10**26)
    upper = Q(354253082797682395182417, 10**26)
    assert lower < width < upper < baseline_width
    assert Q(18728422, 10**26) < baseline_width - width < Q(18728423, 10**26)
    print("PASS R107 tangent PPT witness with trace one and purity 49/625, "
          "both raw pencils strictly above I/10^18.")
    print("PASS R107 all 400 exact projector and POVM readings, "
          "width (354253082797682395182416,354253082797682395182417)/10^26.")
    print("PASS R107 strict width improvement over the pinned rational witness, "
          "gain (18728422,18728423)/10^26.")


def rotate_traded_witness(centered, i, j, parameter, *, bob=False):
    # Lift a rational plane rotation to the product basis.
    r = parameter
    c, s = (1-r*r)/(1+r*r), 2*r/(1+r*r)
    assert c*c+s*s == 1
    rows = [((k, 1),) for k in range(N)]
    for k in range(D):
        p, q = (D*k+i, D*k+j) if bob else (D*i+k, D*j+k)
        rows[p] = ((p, c), (q, s))
        rows[q] = ((p, -s), (q, c))
    return [[sum(a*b*centered[k][l] for k, a in left for l, b in right)
             for right in rows] for left in rows]


def r110_traded_witness(anchor):
    gamma = partial_transpose(anchor)
    even = [[(a+b)/2 for a, b in zip(row, grow)] for row, grow in zip(anchor, gamma)]
    odd = [[(a-b)/2 for a, b in zip(row, grow)] for row, grow in zip(anchor, gamma)]
    e, o = matrix_inner(even, even), matrix_inner(odd, odd)
    assert e+o == 24 and matrix_inner(even, odd) == 0

    t = Q(119036, 10**24)
    q = e*o*t*t
    alpha = (1-q-2*o*t)/(1+q)
    beta = (1-q+2*e*t)/(1+q)
    assert e*alpha**2+o*beta**2 == 24
    moved = [[alpha*a+beta*b for a, b in zip(erow, orow)]
             for erow, orow in zip(even, odd)]

    return rotate_traded_witness(moved, 0, 1, Q(2, 10**22))


def check_r110_traded_upper(mask):
    anchor, old_width = check_rational_traded_upper_fixture(
        mask, "flat-product-four-port-tangent-ppt.json"
    )
    centered = r110_traded_witness(anchor)
    energy, wide, narrow = check_traded_ppt_pencil(mask, centered, Q(1, 10**24), grid=10**30)
    assert energy == 24 and Q(N + energy, N**2) == Q(49, 625)

    probabilities = {port: (1 + raw_outcome(centered, *port))/N for port in traded_ports()}
    assert len(probabilities) == 400 and mask <= probabilities.keys()
    assert all(0 < value < 1 for value in probabilities.values())
    assert sum(probabilities.values())/16 == 1
    width = max(wide, 2*narrow)
    binding = (pair((3, 4), -1), pair((0, 1), 1))
    assert wide < width and binding not in mask
    assert probabilities[binding] == Q(1, N) + width/2
    assert [port for port, value in probabilities.items()
            if (1 if port in mask else 2)*abs(value - Q(1, N)) == width] == [binding]

    scale = 10**32
    lower, upper = 354253082797682393226864981550, 354253082797682393226864981551
    assert Q(1, 10435) < Q(lower, scale) < width < Q(upper, scale) < old_width
    assert Q(1955551910720, scale) < old_width - width < Q(1955551910721, scale)
    print("PASS R110 exact trace-one PPT witness at purity 49/625, "
          "both raw pencils strictly above I/10^24.")
    print(f"PASS R110 all 400 projector and POVM readings, width ({lower},{upper})/10^32, "
          "unique positive narrow binding port (34,01,-1,+1).")
    print("PASS R110 width exceeds 1/10435 and strictly improves the #2971 witness "
          "by (1955551910720,1955551910721)/10^32.")
    return centered


def check_r114_traded_upper(mask, r110):
    canonical = dumps(sorted((a, b, s, t) for (a, s), (b, t) in mask), separators=(",", ":"))
    assert sha256(canonical.encode()).hexdigest() == (
        "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
    )
    ports = tuple(traded_ports())
    assert len(set(ports)) == 400 and len(mask) == 48 and mask <= set(ports)
    assert all(((a, (b, t)) in mask) == ((a, (b, -t)) in mask)
               for a, (b, t) in ports)

    r112 = rotate_traded_witness(r110, 0, 2, Q(612, 10**24), bob=True)
    centered = rotate_traded_witness(r112, 2, 4, Q(600, 10**24), bob=True)
    centered = rotate_traded_witness(centered, 0, 1, Q(200, 10**24))
    centered = rotate_traded_witness(centered, 1, 4, Q(200, 10**24))
    energy, wide, narrow = check_traded_ppt_pencil(mask, centered, Q(1, 10**24), grid=10**30)
    assert energy == 24 and Q(N + energy, N**2) == Q(49, 625)

    def weighted_scores(matrix):
        return {port: (1 if port in mask else 2)*raw_outcome(matrix, *port)/N
                for port in ports}

    deviations = {port: raw_outcome(centered, *port)/N for port in ports}
    assert all(0 < Q(1, N) + value < 1 for value in deviations.values())
    assert sum(Q(1, N) + value for value in deviations.values())/16 == 1
    scores = {port: (1 if port in mask else 2)*value
              for port, value in deviations.items()}
    width = max(wide, 2*narrow)
    binding = (pair((3, 4), -1), pair((0, 1), 1))
    companion = (binding[0], pair((0, 1), -1))
    assert ports[361] == binding and binding not in mask and scores[binding] == width
    other_width = max(abs(score) for port, score in scores.items() if port != binding)
    assert scores[companion] <= other_width < width

    scale = 10**32
    lower, upper = 354253082797682393226304205266, 354253082797682393226304205267
    assert Q(1, 10420) < Q(lower, scale) < width < Q(upper, scale)
    assert Q(46769227, scale) < width - other_width < Q(46769228, scale)
    r110_width = max(map(abs, weighted_scores(r110).values()))
    r112_width = max(map(abs, weighted_scores(r112).values()))
    assert Q(560776284, scale) < r110_width - width < Q(560776285, scale)
    assert Q(263163215, scale) < r112_width - width < Q(263163216, scale)
    print("PASS R114 exact trace-one PPT witness at purity 49/625, "
          "both raw pencils strictly above I/10^24.")
    print(f"PASS R114 all 400 projector and POVM readings, width ({lower},{upper})/10^32, "
          "unique positive narrow binding port (34,01,-1,+1).")
    print("PASS R114 gains over R110 and R112, all 200 Bob sign pairs have equal weights, "
          "and the binding port's same-deviation-sign companion has strict slack.")
    return centered, width


def check_radial_traded_upper(centered, width):
    # Use the checked R114 pencils, both strictly above t*I.
    t = Q(1, 10**24)
    gamma = partial_transpose(centered)
    even_energy = sum(((value + transposed)/2)**2
                      for row, grow in zip(centered, gamma)
                      for value, transposed in zip(row, grow))
    odd_energy = 24 - even_energy
    assert 0 < even_energy < 1 and 0 < odd_energy < 25

    a, b = 1 - 7*t/10, 1 + t/20
    assert 0 < a < 1 < b
    # Frobenius bounds imply either pencil moves by less than 19*t/20.
    assert (1 - a) + 5*(b - 1) == 19*t/20
    energy = a*a*even_energy + b*b*odd_energy
    assert energy > 24 + 9*t/10
    # Radial mixing gives purity 49/625 and preserves the pencil floor t/20.
    radial_squared = 24/energy
    assert 0 < radial_squared < 1 and Q(N + radial_squared*energy, N**2) == Q(49, 625)

    # All registered readouts see only the even part and scale by a*sqrt(radial_squared).
    width_squared = radial_squared * (a*width)**2
    scale = 10**32
    lower, upper = 354253082797682393226303948598, 354253082797682393226303948599
    assert Q(1, 10420) < Q(lower, scale) < Q(upper, scale) < a*width < width
    assert Q(lower, scale)**2 < width_squared < Q(upper, scale)**2
    print("PASS R116 exact-purity PPT witness at trace one and purity 49/625, "
          "both raw pencils strictly above I/(20*10^24).")
    print(f"PASS R116 width ({lower},{upper})/10^32 with the inherited unique positive "
          "narrow binding port (34,01,-1,+1).")


def check_improved_radial_traded_upper(mask, centered, width):
    # R139: rescale the checked R114 even/odd components, then mix with I/25.
    t = Q(1, 10**24)
    gamma = partial_transpose(centered)
    even = [[(value + transposed)/2 for value, transposed in zip(row, grow)]
            for row, grow in zip(centered, gamma)]
    odd = [[(value - transposed)/2 for value, transposed in zip(row, grow)]
           for row, grow in zip(centered, gamma)]
    assert partial_transpose(even) == even
    assert partial_transpose(odd) == [[-value for value in row] for row in odd]
    assert sum(even[i][i] for i in range(N)) == sum(odd[i][i] for i in range(N)) == 0
    v, x = matrix_inner(even, even), matrix_inner(odd, odd)
    assert matrix_inner(even, odd) == 0 and 0 < v < 1 and x == 24-v

    a, b = 1 - 37*t/50, 1 + t/20
    old_a = 1 - 7*t/10
    assert 0 < a < old_a < 1 < b
    assert (1-a) + 5*(b-1) == 99*t/100
    moved = [[a*e + b*o for e, o in zip(erow, orow)]
             for erow, orow in zip(even, odd)]
    moved_gamma = partial_transpose(moved)
    assert moved_gamma == [[a*e - b*o for e, o in zip(erow, orow)]
                           for erow, orow in zip(even, odd)]
    # Exact shifted Schur tests for I+aV+bX and I+aV-bX.
    floor = t/100
    energy, wide, narrow = check_traded_ppt_pencil(mask, moved, floor, grid=10**32)
    assert energy == a*a*v + b*b*x > 24
    radial_squared = 24/energy
    assert 0 < floor < 1 and 0 < radial_squared < 1
    # The positive square root mixes each raw pencil with I and preserves its floor.
    for pencil in (moved, moved_gamma):
        assert sum(pencil[i][i] for i in range(N)) == 0
        assert Q(N + radial_squared*matrix_inner(pencil, pencil), N**2) == Q(49, 625)

    ports = tuple(traded_ports())
    assert len(ports) == len(set(ports)) == 400 and len(mask) == 48 and mask <= set(ports)
    deviations = {port: raw_outcome(moved, *port)/N for port in ports}
    assert all(deviation == a*raw_outcome(centered, *port)/N
               == raw_outcome(moved_gamma, *port)/N for port, deviation in deviations.items())
    assert all(0 < Q(1, N) + deviation < 1 for deviation in deviations.values())
    assert sum(deviations.values()) == 0 and Q(len(ports), 16*N) == 1
    # After radial mixing the same positive factor multiplies every deviation.
    scores = {port: (1 if port in mask else 2)*deviation
              for port, deviation in deviations.items()}
    moved_width = max(map(abs, scores.values()))
    assert moved_width == max(wide, 2*narrow) == a*width
    binding = (pair((3, 4), -1), pair((0, 1), 1))
    assert ports[361] == binding and binding not in mask and scores[binding] == moved_width
    other_width = max(abs(score) for port, score in scores.items() if port != binding)
    assert other_width < moved_width

    width_squared = radial_squared*moved_width**2
    old_squared = 24*(old_a*width)**2/(old_a*old_a*v+b*b*x)
    scale = 10**32
    lower, upper = 354253082797682393226303934909, 354253082797682393226303934910
    old_lower, old_upper = 354253082797682393226303948598, 354253082797682393226303948599
    assert Q(lower, scale)**2 < width_squared < Q(upper, scale)**2
    assert Q(upper, scale)**2 < Q(old_lower, scale)**2 < old_squared < Q(old_upper, scale)**2
    # Positive gap from every other weighted absolute deviation, after mixing.
    slack_squared = radial_squared*(moved_width-other_width)**2
    assert Q(46769227, scale)**2 < slack_squared < Q(46769228, scale)**2
    assert (old_lower-upper, old_upper-lower) == (13688, 13690)
    print("PASS R139 exact-purity PPT witness at trace one and purity 49/625, "
          "both raw pencils strictly above I/10^26.")
    print(f"PASS R139 all 400 projector and POVM readings, width ({lower},{upper})/10^32, "
          "unique positive narrow binding port 361 (34,01,-1,+1).")
    print("PASS R139 strict gain over R116 in (13688,13690)/10^32, "
          "gap to every other weighted absolute deviation at least 46769227/10^32.")
    return width_squared


def check_rational_traded_upper(mask, previous, previous_width):
    centered, width = check_rational_traded_upper_fixture(
        mask, "flat-product-four-port-rational-ppt.json"
    )
    lower = Q(3542530827976824139108, 10**24)
    upper = Q(3542530827976824139109, 10**24)
    assert Q(5, 53308) < lower < width < upper < previous_width

    delta = [[value - old for value, old in zip(row, old_row, strict=True)]
             for row, old_row in zip(centered, previous, strict=True)]
    assert matrix_inner(delta, delta) < Q(1, 10**6)**2
    print("PASS rational PPT witness at purity 49/625 with both raw pencils strictly above I/10^18.")
    print("PASS all 400 projector and POVM readings, width (3542530827976824139108,3542530827976824139109)/10^24, "
          "unique narrow binding port (14,04,-1,-1) with negative deviation.")
    print("PASS strict width improvement within the previous closed raw Frobenius ball.")
    check_tangent_traded_upper(mask, width)


def check_tighter_traded_upper(mask, anchor, anchor_width):
    def unique_keys(items):
        data = dict(items)
        if len(data) != len(items):
            raise ValueError("Repeated key in traded PPT neighborhood certificate.")
        return data

    path = Path(__file__).with_name("flat-product-four-port-traded-neighborhood.json")
    certificate = loads(path.read_text(), object_pairs_hook=unique_keys)
    assert certificate.keys() == {"target", "dual"}
    assert certificate["target"].keys() == {"denominator", "upper_triangle"}
    target = traded_triangle(certificate["target"], 10**16)
    witness = tighter_traded_witness(anchor, target)
    energy, wide, narrow = check_traded_ppt_pencil(mask, witness, Q(1, 10**14))
    assert energy == 24 and (N + energy) / N**2 == Q(49, 625)
    assert 2*narrow < wide
    assert Q(3542530827994, 10**15) < wide < Q(3542530827995, 10**15)
    assert Q(1, 12432) < wide < Q(3542530828, 10**12) < anchor_width
    assert Q(1538, 10**13) < anchor_width - wide < Q(1539, 10**13)
    binding = [port for port in traded_ports()
               if (1 if port in mask else 2) * abs(raw_outcome(witness, *port)) == N*wide]
    assert binding == [(pair((0, 4), -1), pair((0, 1), 1))]
    delta = [[witness[i][j] - anchor[i][j] for j in range(N)] for i in range(N)]
    assert Q(448, 10**9)**2 < matrix_inner(delta, delta) < Q(449, 10**9)**2
    print("PASS tighter rational PPT witness at purity 49/625 with width in "
          "(3542530827994,3542530827995)/10^15 and unique binding port (04,01,-1,+1).")
    check_traded_neighborhood(mask, witness, certificate["dual"])
    check_rational_traded_upper(mask, witness, wide)


def traded_interval(value):
    grid = 10**12
    n = value * grid // 1
    return f"[{n},{n+1})/10^12"


def traded_rational_inverse(matrix):
    size = len(matrix)
    rows = [[Q(v) for v in row] + [Q(i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    for i in range(size):
        pivot = next((k for k in range(i, size) if rows[k][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for k in range(size):
            if k != i and rows[k][i]:
                rows[k] = [v - rows[k][i]*w for v, w in zip(rows[k], rows[i], strict=True)]
    return [row[size:] for row in rows]


def check_traded_weighted_energy(mask, width, *, mixed_tie=0):
    assert mixed_tie in (-1, 0, 1)
    reading_weight, frobenius_weight = (1, 2) if mixed_tie else (7, 3)
    canonical = dumps(sorted((a,b,s,t) for (a,s),(b,t) in mask), separators=(",", ":"))
    digest = sha256(canonical.encode()).hexdigest()
    assert len(mask) == 48 and digest == "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
    print("PASS canonical mask 48/352 and SHA256", digest)
    bases = []
    for edges in combinations(PAIRS, 5):
        matrix = [[int(i in edge) for i in range(5)] for edge in edges]
        inv = traded_rational_inverse(matrix)
        if inv is not None:
            twice = tuple(tuple(2*x for x in row) for row in inv)
            assert all(x.denominator == 1 for row in twice for x in row)
            bases.append((tuple(PAIRS.index(a) for a in edges),
                          tuple(tuple(int(x) for x in row) for row in twice)))
    assert len(bases) == 162

    @lru_cache
    def maximize(widths):
        # The readouts and r are scaled by 8. Divide the squared
        # objective by 64 and include both Bob signs.
        levels = [sorted({s*h+t*k for s,t in product(SIGNS, repeat=2)})
                  for h,k in widths]
        best = (-1, 0)
        witness = None
        for edges, twice in bases:
            for endpoints in product(*(levels[j] for j in edges)):
                if next((x for x in endpoints if x), 0) < 0:
                    continue
                twice_r = [sum(a*b for a,b in zip(row, endpoints, strict=True)) for row in twice]
                assert all(x % 2 == 0 for x in twice_r)
                r = tuple(x//2 for x in twice_r)
                sums = tuple(r[i]+r[k] for i,k in PAIRS)
                bounds = [(max(-h, S-k), min(h, S+k))
                          for S,(h,k) in zip(sums, widths, strict=True)]
                if any(lo > hi for lo,hi in bounds):
                    continue
                p = tuple(max((lo,hi), key=lambda x: abs(2*x-S))
                          for S,(lo,hi) in zip(sums,bounds,strict=True))
                q = tuple(S-x for S,x in zip(sums,p,strict=True))
                diff = tuple(x-y for x,y in zip(p,q,strict=True))
                reading = 2*sum(x*x+y*y for x,y in zip(p,q,strict=True))
                frobenius = 2*sum(x*x for x in r)+sum(x*x for x in diff)
                score = (reading_weight*reading + frobenius_weight*frobenius,
                         mixed_tie*reading)
                if score > best:
                    best, witness = score, (r, diff)
        assert witness is not None
        return Q(best[0],64), witness

    W = [[Q(0) for _ in CELLS] for _ in CELLS]
    totals = []
    for b in PAIRS:
        widths = []
        for a in PAIRS:
            flags = []
            for s in (1,-1):
                flag = (pair(a,s),pair(b,1)) in mask
                assert flag == ((pair(a,s),pair(b,-1)) in mask)
                flags.append(4*(1+flag))
            widths.append(tuple(flags))
        maximum,(r,diff) = maximize(tuple(widths))
        totals.append(maximum)
        j,l = b
        for i,n in enumerate(r):
            W[5*i+j][5*i+l] = W[5*i+l][5*i+j] = Q(n,8)
        for (i,k),n in zip(PAIRS,diff,strict=True):
            for b1,b2 in (b,b[::-1]):
                W[5*i+b1][5*k+b2] = W[5*k+b2][5*i+b1] = Q(n,16)
    if mixed_tie:
        assert totals == list(map(Q, ("53","141/4","30","30","141/4",
                                     "30","30","177/4","141/4","48")))
        assert sum(totals) == 371
    else:
        assert totals == list(map(Q, ("357/2","951/8","211/2","211/2","951/8",
                                      "211/2","211/2","1191/8","951/8","160")))
        assert sum(totals) == 1266
    print("PASS 162 incidence bases and exact weighted Bob-pair maxima", ",".join(map(str,totals)))

    y = {}
    for a,s,b,t in product(PAIRS,SIGNS,PAIRS,SIGNS):
        port = pair(a,s),pair(b,t)
        y[port] = raw_outcome(W,*port)
        assert abs(y[port]) <= (1 if port in mask else Q(1,2))
    assert partial_transpose(W) == W and all(W[i][i] == 0 for i in range(25))
    score, even = sum(x*x for x in y.values()), sum(x*x for row in W for x in row)
    assert reading_weight*score + frobenius_weight*even == sum(totals)
    assert score <= 129 and even <= 123
    if mixed_tie:
        assert (score, even) == ((129, 121) if mixed_tie > 0 else (125, 123))
    M = 25*width
    min_diagonal_surplus = min(1-M*sum(abs(x) for x in row) for row in W)
    assert min_diagonal_surplus > 0
    print(f"PASS weighted maximum attained by trace-normalized PPT even fixture. E/M^2={score}, F/M^2={even}, diagonal surplus={min_diagonal_surplus}")
    return sum(totals) if mixed_tie else Q(sum(totals),10)


def check_traded_trace_identities():
    def mul(a,b):
        return [[sum(x*y for x,y in zip(row,col,strict=True) if x and y)
                 for col in zip(*b)] for row in a]
    def add(a,b,c=1):
        return [[x+c*y for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]
    def tr(a):
        assert len(a)==len(a[0])
        return sum(row[i] for i,row in enumerate(a))
    def diag(values):
        return [[Q(x if i==j else 0) for j in range(len(values))]
                for i,x in enumerate(values)]
    check_psd = run_path(str(Path(__file__).with_name("flat-product-ppt-signed-orbits.py")))["check_psd"]

    def psd(a):
        assert a == list(map(list, zip(*a)))
        check_psd([row.copy() for row in a])

    local = [[Q(2) if i==j else Q(1,2) for j in range(5)] for i in range(5)]
    local_projs = [projector(pair(a,s)) for a,s in product(PAIRS,SIGNS)]
    for i,j in CELLS:
        assert sum(p.get((i,i),0)*p.get((j,j),0) for p in local_projs) == local[i][j]
    for a in PAIRS:
        for b in PAIRS:
            assert sum(2*p.get(a,0)*p.get(b,0) for p in local_projs) == (a==b)
        for i in range(5):
            assert sum(p.get((i,i),0)*p.get(a,0) for p in local_projs) == 0
    print("PASS exact local frame blocks and eigenvalues 1, 3/2, 4")

    I = diag([1]*25)
    B = diag([2 if i<2 and j<2 else int(i==0 and j in (2,3)) for i,j in CELLS])
    e = Q(1,10000)
    V = diag([e if ij==(0,0) else -e if ij==(1,1) else 0 for ij in CELLS])
    A = add(I,V)
    def skew(a,b):
        return int((a,b)==(0,1))-int((a,b)==(1,0))
    X = [[(1-2*e)*skew(i,k)*skew(j,l) for k,l in CELLS] for i,j in CELLS]
    assert tr(A)==25 and mul(A,X)!=mul(X,A)
    assert partial_transpose(add(A,X))==add(A,X,-1)
    for sign in SIGNS:
        psd(add(A,X,sign))
    schur_term=mul(mul(X,traded_rational_inverse(A)),X)
    psd(add(A,schur_term,-1))
    L=tr(mul(B,mul(X,X)))
    t=tr(mul(B,A))
    S=tr(mul(B,schur_term))
    U=tr(mul(B,mul(mul(X,A),X)))
    G=add(B,mul(mul(X,B),X))
    n=tr(B)
    assert 0<=S<=t and L*L<=S*U
    assert n+tr(mul(V,G))-L-(L-t)**2/t==((t-S)*U+S*U-L*L)/t>=0
    assert tr(mul(mul(X,B),mul(X,B)))>=0
    H=mul(X,X)
    z=Q(1)
    psd(add(I,H,-1))
    assert z*tr(mul(mul(B,B),H))-tr(mul(mul(B,H),mul(B,H)))==tr(mul(mul(mul(B,H),B),add(I,H,-1)))>=0
    print("PASS exact noncommuting 25-by-25 pencils, Schur Loewner check and mixed/norm trace identities")


def feedback_traded_trace_margins(width, slope, feedback_steps):
    grid = 10**12
    M=25*width
    F,E=123*M*M,129*M*M
    s=1+slope*M
    z=s*s
    d=joint_traded_deficit_cap(F,s)
    b,theta=traded_rectangle_trace_cap(E,z,sharpen_tangent=True)
    h,g=1-b*b/(16*z),1+theta
    assert 0<F<1 and 1<z<Q(8,5) and 0<h<d<1 and 1-6*d+5*h>0
    w=upper_root(2*(d-h)/g)
    r0=upper_root(1-d)-Q(1,grid)
    b0=upper_root(1-6*d+5*h)-Q(1,grid)
    p0=upper_root((1-d)*(1-6*d+5*h))-Q(1,grid)
    k=r0-w
    assert 0<w<k and 0<b0 and 0<p0 and 3*w<(r0+b0)/2
    prime=Q(5,4)/b0-1/(g*w)
    psi_prime=(4+6*d)/(2*p0)+4*k*prime
    leakage_feedback=k*(k-w)/(w*(k+w))
    assert prime<0 and psi_prime<0 and leakage_feedback>1
    L0=z*(9*(1-d)+8*(d-h)/g+2*k*k)
    n=10
    t_hi=n+upper_root(E*Q(71,10))
    assert L0>t_hi and z<2*(n+L0)/25
    lhs=L0-n+(L0-t_hi)**2/t_hi
    assert lhs>0
    base=18+32*z*(1-h)+z*(L0+b*b/2)-(n+L0)**2/25

    # The two passes narrow the upper bound for the same L and G.
    upper_L=n*z
    margins=[]
    for iteration in range(feedback_steps+1):
        q=4*(1+z*(1-d))-(n+upper_L)/5
        assert q>0
        a1,a2=q+2,q+2*z*k*k
        marginal=a1*a1+a2*a2+(a1+a2)**2/3+Q(10,3)*q*q
        G_bound=base-Q(3,20)*marginal
        assert G_bound>0
        rhs=upper_root(E*G_bound)
        margin=lhs-rhs
        margins.append(margin)
        print(f"width {width}, slope {slope}, pass {iteration}: U {traded_interval(upper_L)}, L0 {traded_interval(L0)}, "
              f"t_hi {traded_interval(t_hi)}, norm bound {traded_interval(G_bound)}, margin {traded_interval(margin)}")
        if iteration < feedback_steps:
            discriminant=4*t_hi*(n+rhs)-3*t_hi*t_hi
            assert discriminant>0 and margin<0
            refined=(t_hi+upper_root(discriminant))/2
            assert L0<=refined<upper_L
            upper_L=refined
        else:
            assert (lhs*lhs>E*G_bound)==(margin>0)
    print(f"PASS derivative guards {traded_interval(prime)} {traded_interval(psi_prime)} and leakage feedback {traded_interval(leakage_feedback)}")
    return tuple(margins)


def check_feedback_traded_trace_width(mask, old_slope, ray_upper_squared):
    goal=Q(5,53308)
    energy=check_traded_weighted_energy(mask,goal)
    check_traded_trace_identities()
    cap=TRADED_SCHMIDT_CAP
    assert (old_slope-Q(9,4))**2==Q(636,5)*cap
    slope=Q(9,4)+upper_root(energy*cap)
    assert slope==Q(4108089423441,500000000000)<old_slope
    print(f"PASS exact weighted energy {energy} and odd slope {slope}")

    baseline=feedback_traded_trace_margins(Q(1,10686),old_slope,0)
    assert traded_interval(baseline[-1])=="[-6864850,-6864849)/10^12"
    old=feedback_traded_trace_margins(goal,old_slope,2)
    assert traded_interval(old[-1])=="[-648447,-648446)/10^12"
    improved=feedback_traded_trace_margins(goal,slope,2)
    assert traded_interval(improved[-1])=="[2618396,2618397)/10^12"
    wider=feedback_traded_trace_margins(Q(2,21323),slope,2)
    assert traded_interval(wider[-1])=="[-1700064,-1700063)/10^12"
    gain=goal-Q(1,10687)
    assert gain==Q(127,569702596)>0
    assert goal**2 < ray_upper_squared
    assert (goal/16, goal/32) == (Q(5, 852928), Q(5, 1705856))
    print(f"PASS m_* > {goal}, exact gain {gain}. At 2/21323 this test has a negative margin.")
    joint_goal = Q(1, 10555)
    assert goal < joint_goal and joint_goal**2 < ray_upper_squared
    assert joint_rectangle_wing_trace(joint_goal, slope, 256, Q(7, 3), True)
    assert not joint_rectangle_wing_trace(joint_goal, slope, 256, Q(7, 3), False)
    print(f"PASS m_* > {joint_goal} by the joint rectangle and wing second moment.")
    stronger_goal = Q(1, 10529)
    assert stronger_goal - joint_goal == Q(26, 111133595) > 0
    assert stronger_goal**2 < ray_upper_squared
    check_stronger_joint_traded_trace(stronger_goal, slope)
    print(f"PASS m_* > {stronger_goal} by the parity and Schur-complement reserves.")
    print("Normalized POVM half-widths excluded", stronger_goal/16, stronger_goal/32)
    projected_goal = Q(1, 10496)
    assert projected_goal - stronger_goal == Q(33, 110512384) > 0
    assert projected_goal**2 < ray_upper_squared
    check_stronger_joint_traded_trace(projected_goal, slope, projected_parity=True)
    print(f"PASS m_* > {projected_goal} by projected parity and the two-wing trace.")
    print("Normalized POVM half-widths excluded", projected_goal/16, projected_goal/32)
    joint_projected_goal = Q(1, 10482)
    gain = joint_projected_goal - projected_goal
    assert gain == Q(7, 55009536) > 0 and joint_projected_goal**2 < ray_upper_squared
    check_stronger_joint_traded_trace(
        joint_projected_goal, slope, projected_parity=True, joint_deficit=True
    )
    print(f"PASS m_* > {joint_projected_goal} by the joint projected deficit, exact gain {gain}.")
    print("Normalized POVM half-widths excluded", joint_projected_goal/16, joint_projected_goal/32)


def lower_root(value):
    return upper_root(value) - Q(1, 10**12)


def joint_rectangle_wing_bounds(width, slope, *, readout_cap=129, even_cap=123):
    M = 25*width
    F,E = even_cap*M*M,readout_cap*M*M
    z = (1+slope*M)**2
    assert 0<F<1 and 1<z<Q(8,5)
    d = joint_traded_deficit_cap(F, 1+slope*M)
    b, theta = traded_rectangle_trace_cap(E, z, sharpen_tangent=True)
    g,h = 1+theta,1-b*b/(16*z)
    assert 0<h<d<1 and 1-6*d+5*h>0
    w = upper_root(2*(d-h)/g)
    r = lower_root(1-d)
    k0 = r-w
    beta = lower_root(1-6*d+5*h)
    assert k0>w>0 and beta>0 and 3*w<(r+beta)/2
    kprime = 5/(4*beta)-1/(g*w)
    gain = k0*(k0-w)/(w*(k0+w))
    assert kprime<0 and gain>1
    return E, z, d, h, g, w, r, beta, kprime, gain


def joint_rectangle_wing_frame(E, weight):
    n = 4*weight+2
    squared_frob = 4*weight**2+2
    squared_marginals = ((2*weight+2)**2+3*(2*weight)**2+2-2*n*n/5)
    frame_cap = squared_frob-n*n/25-Q(3,20)*squared_marginals
    assert weight >= 1 and frame_cap > 0
    T = n+upper_root(frame_cap*E)
    return n, squared_frob, T


def joint_rectangle_wing_trace(width, slope, cells, weight, use_slack):
    E, z, d, h, g, w, r, beta, kprime, gain = joint_rectangle_wing_bounds(width, slope)
    k0 = r-w
    pi = lower_root((1-d)*(1-6*d+5*h))
    assert pi>0 and (weight+1)*w<(r+beta)/2
    assert (4+6*d)/(2*pi)+4*k0*kprime<0
    print("PASS rectangle and wing guards; d",traded_interval(d),"h",traded_interval(h),"leakage coefficient",traded_interval(gain))

    n, squared_frob, T = joint_rectangle_wing_frame(E, weight)
    min_margin = None
    cut_by_trace = cut_by_norm = unresolved = 0
    min_slack = None
    max_unresolved = None
    lower_bounds = []
    # Each closed interval uses bounds from its respective left and right endpoints.
    for j in range(cells):
        left = h+(d-h)*Q(j,cells)
        right = h+(d-h)*Q(j+1,cells)
        wing_sum = (lower_root(1-right)+lower_root(1-6*d+5*right))/2
        k_local = max(k0, wing_sum-upper_root(2*(right-h)/g))
        product_bound = lower_root((1-right)*(1-6*d+5*right))
        L_lo = z*(4*weight*(1-right)+4*weight*(right-h)/g+product_bound+2*k_local*k_local)
        lower_bounds.append(L_lo)
        LR_hi = 4*z*(1-left)+4*z*(left-h)/g
        assert L_lo > T and z < 2*(n+L_lo)/25
        assert 0 < LR_hi <= 4*z and weight*(1-right) >= k_local**2
        CG = (squared_frob+8*weight**2*z*(1-left)
              + z*(L_lo+weight*(weight-1)*LR_hi)-(n+L_lo)**2/25)
        lhs = L_lo+(L_lo-T)**2/T-n
        assert lhs>0
        U = n*z
        for _ in range(5):
            if L_lo>U:
                cut_by_trace += 1
                break
            q = 2*weight*(1+z*(1-right))-(n+U)/5
            assert q>0
            a1,a2 = q+2,q+2*z*k_local*k_local
            D = a1*a1+a2*a2+(a1+a2)**2/3+Q(10,3)*q*q
            slack = z*(weight**2*(1-right)*(4*z-LR_hi)
                       + k_local**2*max(0,2*z-U+weight*LR_hi)) if use_slack else Q(0)
            assert slack >= 0
            norm = CG-slack-Q(3,20)*D
            if lhs**2 > E*norm:
                margin = lhs-upper_root(max(0,E*norm))
                assert margin>0
                min_margin = margin if min_margin is None else min(min_margin,margin)
                min_slack = slack if min_slack is None else min(min_slack,slack)
                cut_by_norm += 1
                break
            R = upper_root(E*norm)
            discriminant = 4*T*(n+R)-3*T*T
            assert discriminant>0
            U = min(U,(T+upper_root(discriminant))/2)
        else:
            unresolved += 1
            margin = lhs-R
            max_unresolved = margin if max_unresolved is None else max(max_unresolved,margin)
    print("cells",cells,"trace cuts",cut_by_trace,"moment cuts",cut_by_norm,"unresolved",unresolved)
    print("least L lower",traded_interval(min(lower_bounds)),"T",traded_interval(T))
    if min_margin is not None:
        print("smallest positive moment margin",traded_interval(min_margin))
        print("smallest used second moment slack",traded_interval(min_slack))
    if max_unresolved is not None:
        print("largest unresolved margin",traded_interval(max_unresolved))
    return not unresolved


def projected_joint_traded_parity(z, weight, left, right, p_lo, k_lo,
                                  leakage_lo, leakage_hi, baseline):
    # Partial transpose sends the strong-wing/interior cross term into
    # the strong wing's kernel. The leakage through T has a two-column cap.
    disjoint = baseline + z**2*(
        k_lo**2*p_lo
        + 2*(weight-1)*(1-right)*max(0, leakage_lo-2*right)
    )

    # The wing trace bounds k^2 + j, where j is the leakage through T.
    # Young's inequality bounds the cancellation by a concave quadratic in j.
    a = weight*lower_root(1-right)
    young_scale = Q(7, 10)
    assert a >= upper_root(1-left) and a > young_scale and a**2 >= k_lo**2
    quadratic = a/young_scale - 1
    k_square_plus_leakage = (2-p_lo+leakage_hi)/2
    linear = a*young_scale + quadratic*k_square_plus_leakage - k_lo**2
    j = min(leakage_hi, 2*right, max(0, linear/(2*quadratic)))
    coupled = z**2*((a**2-k_lo**2)*leakage_lo + k_lo**2*p_lo
                     - j*(linear-quadratic*j))
    return max(disjoint, coupled)


def joint_projected_deficit(z, weight, left, right, p_lo, k_lo,
                            leakage_lo, leakage_hi, y_lo, q):
    # Same-state bound k^2+j <= (2-p+e-y/z)/2; j is nonnegative.
    trace_cap = (2-p_lo+leakage_hi-y_lo/z)/2
    k2 = k_lo**2
    if trace_cap < k2:
        return None
    j_hi = min(leakage_hi, 2*right, trace_cap-k2)
    a = weight*lower_root(1-right)
    scale = Q(7, 10)
    assert a >= upper_root(1-left) and a > scale and a**2 >= k2 and q > 0
    assert 0 <= leakage_lo <= leakage_hi and y_lo >= 0 and j_hi >= 0

    # The Bob U_0 marginal trace increases by at least z*j. Its
    # weighted norm bonus is at least (q*z/2)*j, on the same slice
    # used in the parity cancellation. Subtract it from the loss.
    quadratic = a/scale - 1
    linear = a*scale + quadratic*trace_cap - k2 - q/(2*z)
    j = min(j_hi, max(0, linear/(2*quadratic)))
    return z**2*((a**2-k2)*leakage_lo+k2*p_lo-j*(linear-quadratic*j))


def check_stronger_joint_traded_trace(width, slope, *, projected_parity=False,
                                      joint_deficit=False, readout_cap=129,
                                      even_cap=123, depth_limit=30,
                                      trace_metrics=()):
    assert not joint_deficit or projected_parity
    assert not trace_metrics or joint_deficit
    weight = Q(13, 5)
    E, z, d, h, g, w, r, _, _, gain = joint_rectangle_wing_bounds(
        width, slope, readout_cap=readout_cap, even_cap=even_cap
    )
    k0 = r - w
    n, squared_frob, T = joint_rectangle_wing_frame(E, weight)
    if trace_metrics:
        # The physical Bob-scalar sector can see either marginal after
        # orienting the stronger wing. Use their smaller squared norm.
        smaller = 2*(2*weight)**2 + 2 - n*n/5
        larger = (2*weight+2)**2 + (2*weight)**2 - n*n/5
        assert 0 < smaller <= larger
        frame_cap = squared_frob - n*n/25 - Q(3, 20)*(smaller+larger)
        for credit, energy in trace_metrics:
            assert credit > 0 and energy > 0 and frame_cap > credit*smaller
            T = min(T, n+upper_root(energy*(frame_cap-credit*smaller)))
    print(f"Endpoint {width} rectangle weight {weight} with parity and refined deficit reserves")
    if projected_parity:
        print("Using the projected parity and two-wing trace reserves")
    if joint_deficit:
        print("Using the joint wing deficit and projected Bob marginal reserve")
    print("PASS rectangle and wing guards; h", traded_interval(h), "d", traded_interval(d),
          "leakage coefficient", traded_interval(gain))

    def cell_cut(left, right, v_lo, v_hi):
        # The relative leakage coordinate v means w = v * sqrt(2 * (delta - h) / g).
        W2_lo, W2_hi = 2*(left-h)/g, 2*(right-h)/g
        w_hi = v_hi*upper_root(W2_hi)
        A_lo = (lower_root(1-left) + lower_root(1-6*d+5*left))/2
        p_lo = lower_root((1-left)*(1-6*d+5*left))
        k_lo = max(k0, A_lo-w_hi)
        LR_hi = 4*z*(1-left) + 2*z*v_hi**2*W2_lo
        LT_lo = z*(p_lo + 2*k_lo**2)
        assert 0 < LR_hi <= 4*z and A_lo > w_hi and p_lo > 0
        if trace_metrics:
            assert g > 1 and 4+6*d-10*right > 0 and 1-6*d+5*right <= 1-right
            assert k_lo > 0 and 4*v_hi**2/g < 4
        wing_deficit_hi = 2*z - LT_lo
        if wing_deficit_hi < 0:
            return "wing trace", None, False, False

        # Minimize the joint trace quadratic over the cell's leakage range.
        if (weight+1)*w_hi <= A_lo:
            L_lo = z*(4*weight*(1-right) + 2*weight*v_hi**2*W2_lo) + LT_lo
        else:
            w_minimizer = A_lo/(weight+1)
            L_lo = z*(4*weight*(1-right) + p_lo
                      + 2*weight*w_minimizer**2 + 2*(A_lo-w_minimizer)**2)
        if L_lo <= T or z >= 2*(n+L_lo)/25:
            return None, None, False, False

        full_norm_cap = (squared_frob + 8*weight**2*z*(1-left)
                         + z*(L_lo + weight*(weight-1)*LR_hi) - (n+L_lo)**2/25)
        # Bob transpose exchanges the rectangle-interior and cross-wing blocks.
        leakage_lo = 2*v_lo**2*W2_lo
        parity = z**2*(weight-1)**2*(1-right)*leakage_lo
        if projected_parity:
            leakage_hi = 2*v_hi**2*W2_hi
            parity = projected_joint_traded_parity(
                z, weight, left, right, p_lo, k_lo, leakage_lo, leakage_hi, parity
            )
        rectangle_coeff = z*weight**2*(1-right)
        # The Schur complement bounds the mixed block square by z*right times the wing deficit.
        old_wing_coeff = z*k_lo**2
        wing_coeff = max(old_wing_coeff, z - wing_deficit_hi - 2*weight*z*right)
        assert 0 < wing_coeff and weight*wing_coeff <= rectangle_coeff

        lhs = L_lo + (L_lo-T)**2/T - n
        assert lhs > 0
        U = n*z
        for _ in range(12):
            if L_lo > U:
                return "trace iteration", None, False, False
            q = 2*weight*(1+z*(1-right)) - (n+U)/5
            assert q > 0
            a1, a2 = q+2, q+2*z*k_lo**2
            marginal_floor = a1**2+a2**2+(a1+a2)**2/3+Q(10, 3)*q**2
            y_min = max(0, 2*z-U+weight*LR_hi)
            deficit = rectangle_coeff*(4*z-LR_hi) + wing_coeff*y_min
            projected_reserve = parity
            uses_joint = False
            if joint_deficit:
                # The projected term needs a lower bound on the actual wing
                # deficit. The Schur substitution above instead uses R_hi
                # inside a combined expression decreasing in the rectangle trace.
                LR_lo = z*(4*(1-right)+leakage_lo)
                y_lo = max(Q(0), 2*z-U+weight*LR_lo)
                joint = joint_projected_deficit(
                    z, weight, left, right, p_lo, k_lo, leakage_lo, leakage_hi, y_lo, q
                )
                if joint is None:
                    return "trace iteration", None, False, False
                uses_joint = joint > parity
                projected_reserve = max(parity, joint)
            norm = full_norm_cap - deficit - projected_reserve - Q(3, 20)*marginal_floor
            response_square = E*norm
            if trace_metrics:
                weak_marginal = Q(10, 3)*q*q
                assert marginal_floor >= 2*weak_marginal > 0
                # The joint reserve already uses an increment at the baseline
                # coefficient 3/20. Each credit below is an additional coefficient.
                response_square = min(response_square, *(
                    energy*(norm-credit*weak_marginal) for credit, energy in trace_metrics
                ))
            if lhs**2 > response_square:
                margin = lhs - upper_root(max(0, response_square))
                assert margin > 0
                return "moment", margin, wing_coeff > old_wing_coeff and y_min > 0, uses_joint
            response = upper_root(response_square)
            discriminant = 4*T*(n+response) - 3*T**2
            assert discriminant > 0
            U = min(U, (T+upper_root(discriminant))/2)
        if L_lo > U:
            return "trace iteration", None, False, False
        return None, None, False, False

    todo = [(h, d, Q(0), Q(1), 0)]
    cuts = Counter()
    covered_area = Q(0)
    min_margin = None
    max_depth = splits = refined_cuts = joint_cuts = 0
    while todo:
        left, right, v_lo, v_hi, depth = todo.pop()
        assert h <= left < right <= d and 0 <= v_lo < v_hi <= 1
        max_depth = max(max_depth, depth)
        reason, margin, refined, used_joint = cell_cut(left, right, v_lo, v_hi)
        if reason is not None:
            cuts[reason] += 1
            refined_cuts += refined
            joint_cuts += used_joint
            covered_area += (right-left)*(v_hi-v_lo)
            if margin is not None:
                min_margin = margin if min_margin is None else min(min_margin, margin)
            continue
        assert depth < depth_limit, ("unresolved rectangle-wing cell", left, right, v_lo, v_hi)
        splits += 1
        if depth % 2 == 0:
            mid = (left+right)/2
            todo.extend(((left, mid, v_lo, v_hi, depth+1), (mid, right, v_lo, v_hi, depth+1)))
        else:
            mid = (v_lo+v_hi)/2
            todo.extend(((left, right, v_lo, mid, depth+1), (left, right, mid, v_hi, depth+1)))

    assert sum(cuts.values()) == splits+1 and covered_area == d-h
    assert min_margin is not None and min_margin > 0
    print(f"PASS closed cover with {sum(cuts.values())} leaves at depth {max_depth}, "
          f'{cuts["wing trace"]} wing trace cuts, {cuts["trace iteration"]} trace iteration cuts, '
          f'{cuts["moment"]} moment cuts and 0 unresolved cells.')
    print("Refined deficit used in", refined_cuts, "strict moment cuts")
    if joint_deficit:
        print("Joint projected reserve used in", joint_cuts, "strict moment cuts")
    print("Smallest positive moment margin", traded_interval(min_margin))
    return {
        "leaves": sum(cuts.values()), "depth": max_depth, "splits": splits,
        "wing_trace_cuts": cuts["wing trace"], "trace_iteration_cuts": cuts["trace iteration"],
        "moment_cuts": cuts["moment"], "refined_moment_cuts": refined_cuts,
        "joint_moment_cuts": joint_cuts, "unresolved": 0,
        "minimum_positive_margin": traded_interval(min_margin),
        "h": traded_interval(h), "d": traded_interval(d), "leakage_coefficient": traded_interval(gain),
    }


def check_mixed_traded_width(mask):
    goal = Q(1, 10435)
    for tie in (1, -1):
        assert check_traded_weighted_energy(mask, goal, mixed_tie=tie) == 371

    cuts = tuple(map(Q, ("0", "121", "121.1", "121.2", "121.3", "121.4",
                         "121.5", "121.75", "122", "122.5", "123")))
    assert cuts[0] == 0 and cuts[-1] == 123
    expected = ((281, 23), (460, 27), (351, 23), (302, 23), (271, 23),
                (243, 23), (346, 23), (254, 23), (532, 31), (228, 21))
    counts = []
    for left, right in zip(cuts, cuts[1:]):
        assert left < right
        # Here left <= ||V||_F^2/M^2 <= right.
        readout_cap = min(129, 371 - 2*left)
        budget = min(Q(1266), 2597 - 11*left)/10  # 7E + 3F = 7(E + 2F) - 11F.
        slope = Q(9, 4) + upper_root(budget*TRADED_SCHMIDT_CAP)
        print(f"Closed even-energy strip [{left},{right}], readout cap {readout_cap}, "
              f"weighted energy budget {budget}, odd slope {slope}")
        stats = check_stronger_joint_traded_trace(
            goal, slope, projected_parity=True, joint_deficit=True,
            readout_cap=readout_cap, even_cap=right, depth_limit=32,
        )
        counts.append((stats["leaves"], stats["depth"]))
    assert tuple(counts) == expected
    gain = goal - Q(1, 10482)
    assert gain == Q(47, 109379670) > 0
    assert (goal/16, goal/32) == (Q(1, 166960), Q(1, 333920))
    print(f"PASS m_* > {goal} by the mixed energy bound, exact gain {gain}, "
          f"{sum(n for n, _ in counts)} closed leaves at depth {max(d for _, d in counts)}.")
    print("Normalized POVM half-widths excluded", goal/16, goal/32)


def check_bob_frame_traded_width(mask):
    goal = Q(1, 10420)
    M = 25*goal
    # These maxima use the Frobenius squares of the individual Bob
    # contractions, whose sum is the Bob-frame energy of V.
    assert check_traded_weighted_energy(mask, goal) == Q(633, 5)
    assert check_traded_weighted_energy(mask, goal, mixed_tie=1) == 371
    assert len(set(traded_ports()) - mask) == 352

    endpoints = (0, 115, 118, 120, 121, Q(243, 2), 122, 123)
    assert endpoints[0] == 0 and endpoints[-1] == 123
    rows = []
    for a, b in zip(endpoints, endpoints[1:]):
        assert 0 <= a < b <= 123
        readout_cap = min(129, 371-2*a)
        budget = Q(min(1266, 2597-11*a))/10
        slope = Q(9, 4) + upper_root(budget*TRADED_SCHMIDT_CAP)
        metrics = (
            (Q(9, 740), (1266-3*a)*M*M/7),
            (Q(3, 100), (371-2*a)*M*M),
        )
        print(f"Closed even-energy strip [{a},{b}], readout cap {readout_cap}, "
              f"weighted energy budget {budget}, odd slope {slope}")
        rows.append(check_stronger_joint_traded_trace(
            goal, slope, projected_parity=True, joint_deficit=True,
            readout_cap=readout_cap, even_cap=b, depth_limit=32, trace_metrics=metrics,
        ))

    expected = ((43, 13), (62, 15), (83, 17), (55, 15), (48, 13), (48, 13), (49, 13))
    assert tuple((row["leaves"], row["depth"]) for row in rows) == expected
    assert tuple(sum(row[key] for row in rows) for key in (
        "leaves", "wing_trace_cuts", "trace_iteration_cuts", "moment_cuts",
        "joint_moment_cuts", "unresolved",
    )) == (388, 81, 0, 307, 307, 0)
    assert tuple(row["minimum_positive_margin"] for row in rows) == tuple(
        f"[{lo},{lo+1})/10^12" for lo in (
            438474773, 39168366, 3235668, 67571881, 41846425, 184624884, 89733376,
        )
    )
    gain = goal - Q(1, 10435)
    assert gain == Q(3, 21746540) > 0
    assert (goal/16, goal/32) == (Q(1, 166720), Q(1, 333440))
    print(f"PASS m_* > {goal}, exact gain {gain}, 388 closed leaves at depth 17, "
          "81 wing-trace cuts, 307 strict moment cuts, 0 unresolved cells.")
    print("Smallest positive moment margin [3235668,3235669)/10^12")
    print("Normalized POVM half-widths excluded", goal/16, goal/32)


def _common_trace_joint_parameters(z, right, p, k, el, eh, y, q):
    trace = (2-p+eh-y/z)/2
    if trace < k*k:
        return None
    limit = min(eh,2*right,trace-k*k)
    a = Q(13, 5)*lower_root(1-right)
    scale = Q(7,10)
    assert a > scale and a*a >= k*k
    assert 0 <= el <= eh and y >= 0 and q > 0 and 0 <= z*limit <= 2
    curvature = a/scale-1
    linear = a*scale+curvature*trace-k*k
    constant = (a*a-k*k)*el+k*k*p
    return constant, linear, curvature, limit

def _common_trace_projected_reserve(z, parameters, q, coefficient):
    constant, linear, curvature, limit = parameters
    linear -= coefficient*Q(10,3)*q/z
    curvature += coefficient*Q(5,6)
    j = min(limit,max(Q(0),linear/(2*curvature)))
    return z*z*(constant-j*(linear-curvature*j))

def _common_trace_complement_reserve(z, params, q, gap, weak_charge):
    """Minimize projected parity plus both weak-marginal increments."""
    constant, linear, curvature, limit = params
    slope = Q(49,10)*z
    weight = Q(2,3)*weak_charge
    A = z*z*(curvature+Q(5,6)*weak_charge)
    B = z*z*(-linear+Q(10,3)*weak_charge*q/z)
    assert A > 0 and limit >= 0 and weight >= 0 and slope > 0
    kink = min(limit,max(Q(0),-gap/slope))
    candidates = []
    for lo,hi,w in ((Q(0),kink,Q(0)),(kink,limit,weight)):
        j = min(hi,max(lo,-(B+2*w*gap*slope)/(2*(A+w*slope*slope))))
        candidates.append(z*z*constant+B*j+A*j*j+weight*max(0,gap+slope*j)**2)
    return min(candidates)


def _common_trace_physical_response(z, params, q, gap, weak, strong, parity,
                                    residual, metrics, inherited):
    """Take the weaker of the two physical orientation bounds."""
    complement = Q(2,3)*max(0,gap)**2
    orientation_caps = []
    for bob_is_weak in (True,False):
        cap = inherited
        for base,extra,energy in metrics:
            weak_charge = base+extra if bob_is_weak else base
            strong_charge = base if bob_is_weak else base+extra
            reserve = weak_charge*weak+strong_charge*strong+max(
                parity+weak_charge*complement,
                _common_trace_complement_reserve(z,params,q,gap,weak_charge),
            )
            cap = min(cap,energy*(residual-reserve))
        orientation_caps.append(cap)
    return max(orientation_caps)


def _projection_trace_cap(M, a, b, n, squared_frob, weak_B, strong_B):
    """Outward trace cap from the shared scalar and correlation energy budget."""
    p = (weak_B+strong_B)/5
    c = squared_frob-n*n/25-p
    assert (p, c) == (Q(9182, 625), Q(5124, 625))
    G = min(b, (129-a)/3, Q(371, 3)-a, Q(129, 4), Q(371, 6))
    assert 0 <= G and 0 <= a < b <= 123
    lines = ((b, 1), (Q(129), 4), (Q(371, 3), 2))
    knots = {Q(0), G}
    for (u, v), (s, t) in combinations(lines, 2):
        crossing = (u-s)/(v-t)
        if 0 < crossing < G:
            knots.add(crossing)
    pieces = tuple(pairwise(sorted(knots))) or ((Q(0), Q(0)),)
    upper_responses = []
    for lo, hi in pieces:
        u, v = min(lines, key=lambda line: line[0]-line[1]*(lo+hi)/2)
        assert all(u-v*g == min(s-t*g for s, t in lines) for g in (lo, hi))
        assert u-v*hi >= 0
        stationary = p*u/(v*(p+v*c))
        g = min(hi, max(lo, stationary))
        scalar_sq, correlation_sq = M*M*p*g, M*M*c*(u-v*g)
        scalar, correlation = upper_root(scalar_sq), upper_root(correlation_sq)
        assert scalar >= 0 and scalar*scalar >= scalar_sq
        assert correlation >= 0 and correlation*correlation >= correlation_sq
        upper_responses.append(scalar+correlation)
    assert pieces[0][0] == 0 and pieces[-1][1] == G
    return n+max(upper_responses)


def _common_trace_geometry(width, a, b, *, projection=False):
    alpha = Q(13, 5)
    n = 4*alpha+2
    squared_frob = 4*alpha**2+2
    weak_B = 2*(2*alpha)**2+2-n*n/5
    strong_B = (2*alpha+2)**2+(2*alpha)**2-n*n/5
    assert 0 < weak_B < strong_B
    M = 25*width
    E_cap = min(Q(129),371-2*a)
    # 7E_0+3F_0 <= min(1266, 2597-11a) M^2 on this strip.
    schmidt_budget = Q(min(1266,2597-11*a))/10
    assert TRADED_SCHMIDT_CAP == Q(3576398809,12720000000)
    slope = Q(9,4)+upper_root(schmidt_budget*TRADED_SCHMIDT_CAP)
    E,z,d,h,g,w,r,*tail = joint_rectangle_wing_bounds(
        width,slope,readout_cap=E_cap,even_cap=b)
    assert E == E_cap*M*M and z == (1+slope*M)**2
    assert 0 < h < d < 1 and g > 1 and tail[-1] > 1
    metrics = ((Q(0),E),(Q(9,740),(1266-3*a)*M*M/7),(Q(3,100),(371-2*a)*M*M))
    cap_B = squared_frob-n*n/25-Q(3,20)*(weak_B+strong_B)
    assert all(energy > 0 and cap_B-credit*weak_B > 0 for credit,energy in metrics)
    T = n+min(upper_root(energy*(cap_B-credit*weak_B)) for credit,energy in metrics)
    trace_budget = None
    if projection:
        cap = _projection_trace_cap(M, a, b, n, squared_frob, weak_B, strong_B)
        trace_budget = dict(inherited=str(T), new=str(cap), used=str(min(T, cap)))
        T = min(T, cap)
    return z,d,h,g,r-w,metrics,T,trace_budget

def _capped_rectangle_gap(cap, x_lo, x_hi):
    """Lower bound cap*x - tr(D_R**2) on the feasible trace interval."""
    assert cap > 0 and 0 <= x_lo <= x_hi
    if x_lo > 4*cap:
        return None
    x_hi = min(x_hi, 4*cap)
    bin_index = x_lo // cap
    if x_hi > (bin_index+1)*cap:
        return Q(0)
    residual_lo, residual_hi = x_lo-bin_index*cap, x_hi-bin_index*cap
    return min(residual_lo*(cap-residual_lo), residual_hi*(cap-residual_hi))


def _shared_leakage_reserve(alpha, cap, x_lo, x_hi, y_lo, leakage_cap, rectangle_reserve):
    """Strengthen the quadratic deficit by bounding the mixed block and rectangle jointly."""
    assert cap > 0 and 0 <= x_lo <= x_hi <= 4*cap and y_lo >= 0 and leakage_cap >= 0
    threshold = Q(9,10)*cap
    gap = cap-threshold
    cases = []
    # For max d_i <= threshold, Schur bounds the mixed norm by threshold*y.
    capped_gap = _capped_rectangle_gap(threshold, x_lo, x_hi)
    if capped_gap is not None:
        cases.append(alpha**2*(gap*x_lo+capped_gap)+2*alpha*gap*y_lo)
    # For max d_i >= threshold, its row norm squared is at most leakage_cap*gap.
    if x_hi >= threshold:
        other_cap = min(cap, x_hi-threshold)
        mixed_gap = max(Q(0), (cap-other_cap)*y_lo-(1-other_cap/cap)*leakage_cap*gap)
        cases.append(rectangle_reserve+2*alpha*mixed_gap)
    assert cases
    return max(rectangle_reserve, min(cases))


def _contraction_reserve(alpha, cap, leakage_cap, y_lo, rectangle_reserve):
    """Bound the quadratic deficit reserve via the two blocks of K² <= K."""
    if leakage_cap == 0:
        return rectangle_reserve
    assert cap > 0 and leakage_cap > 0 and y_lo >= 0
    # K is D scaled to the interval [0, I] by diag(cap I_R, leakage_cap I_T).
    # Its block inequalities bound the mixed squared norm t by
    # (leakage_cap/cap)*(cap*x-tr(D_R**2)) and cap*(y-tr(D_T**2)/leakage_cap).
    ratio = cap/leakage_cap
    wing_factor = 2*alpha*ratio-1
    by_wing = rectangle_reserve+(1+min(wing_factor,wing_factor/2))*y_lo**2
    remainder = 2*alpha-alpha**2*ratio
    if remainder < 0:
        return by_wing
    both_factor = remainder*ratio-1
    by_both = alpha**2*ratio*cap*y_lo+(1+min(both_factor,both_factor/2))*y_lo**2
    return max(by_wing, by_both)


def _coupled_wing_deficit(alpha, z, right, k, U, R_plus, wing_deficit, rectangle_reserve):
    """Use the same rectangle trace in both parts of the moment deficit."""
    cap = z*right
    leakage_cap = z*(1-k*k)
    r = z*alpha**2*(1-right)
    s = z-2*alpha*cap
    x_lo = 4*z-R_plus
    assert cap > 0 and leakage_cap >= 0 and x_lo >= 0 and wing_deficit >= 0
    if leakage_cap == 0:
        return None

    ratio = cap/leakage_cap
    c = 2*alpha*ratio-1
    polynomials = [(s, min(c, c/2), rectangle_reserve, "wing")]
    remainder = 2*alpha-alpha**2*ratio
    if remainder >= 0:
        f = remainder*ratio-1
        polynomials.append((s+alpha**2*cap*ratio, min(f, f/2), Q(0), "both"))
    # The derivative guard makes r*(4*z-L_R) + P(Y(L_R)) nonincreasing.
    y = min(wing_deficit, max(Q(0), 2*z-U+alpha*R_plus))
    bounds = []
    for linear, quadratic, constant, branch in polynomials:
        end_slope = linear+2*quadratic*wing_deficit
        if min(linear, end_slope) >= 0 and alpha*max(linear, end_slope) <= r:
            bounds.append((r*x_lo+linear*y+quadratic*y*y+constant, branch))
    return max(bounds, default=None)


def _gram_wing_reserves(alpha, z, right, k, U, R_plus, wing_deficit,
                         rectangle_reserve, y_low, leakage_limit):
    """Return guarded base deficits and same-state linear leakage credits."""
    cap = z*right
    leakage_cap = z*(1-k*k)
    if leakage_cap <= 0 or y_low <= 0 or leakage_limit <= 0:
        return ()
    x_lo = 4*z-R_plus
    r = z*alpha**2*(1-right)
    s = z-2*alpha*cap
    ratio = cap/leakage_cap
    remainder = 2*alpha-alpha**2*ratio
    y = min(wing_deficit,max(Q(0),2*z-U+alpha*R_plus))
    assert cap > 0 and x_lo >= 0 and 0 < y_low <= y <= wing_deficit
    branches = [(s,2*alpha*ratio-1,rectangle_reserve)]
    if remainder >= 0:
        branches.append((s+alpha**2*cap*ratio,remainder*ratio-1,Q(0)))
    reserves = []
    for linear,curvature,constant in branches:
        if curvature <= 0 or linear < 0 or alpha*(linear+curvature*wing_deficit) > r:
            continue
        base = r*x_lo+linear*y+curvature*y*y/2+constant
        slope = curvature*y_low*y_low*z/(4*leakage_cap)
        reserves.append((base,slope))
    return reserves


def _gram_physical_response(z, params, q, gap, weak, strong, parity,
                            norm, metrics, inherited, reserves):
    """Minimize each Gram branch with the physical charges for its orientation."""
    if not reserves:
        return inherited
    constant, linear, curvature, limit = params
    complement = Q(2,3)*max(0,gap)**2
    orientation_caps = []
    for bob_is_weak in (True,False):
        cap = inherited
        for base,slope in reserves:
            # Projected parity has linear term -z^2*linear*j.
            tilted = (constant,linear-slope/(z*z),curvature,limit)
            for symmetric,extra,energy in metrics:
                bw = symmetric+extra if bob_is_weak else symmetric
                bs = symmetric if bob_is_weak else symmetric+extra
                uniform = parity+bw*complement
                joint = _common_trace_complement_reserve(z,tilted,q,gap,bw)
                cap = min(cap,energy*(norm-base-bw*weak-bs*strong-max(uniform,joint)))
        orientation_caps.append(cap)
    return max(orientation_caps)


def _common_trace_cover(width, a, b, depth_limit, *, mode="rect",
                        cell=None, on_split=None, on_response=None,
                        joint_parameters=_common_trace_joint_parameters,
                        physical_response=_common_trace_physical_response,
                        on_gram_reserves=None, on_feedback=None):
    alpha = Q(13, 5)
    n = 4*alpha+2
    squared_frob = 4*alpha**2+2
    gram = mode == "gram"
    physical = gram or mode == "physical"
    coupled = physical or mode == "coupled"
    projection = coupled or mode == "projection"
    z,d,h,g,k0,metrics,T,trace_budget = _common_trace_geometry(width,a,b,projection=projection)
    active_energy = coupled or mode == "hybrid"
    symmetric = projection or mode == "symmetric" or active_energy
    if symmetric:
        # J_2 = 2*S-I has energy 2*E_0-F_0 and two equal marginal charges.
        symmetric_energy = 2*metrics[0][1] - a*(25*width)**2
        symmetric_charge = Q(6,35)
        assert symmetric_energy > 0
    if active_energy:
        # J = 2*S + 4*K - 5*I, with K = I tensor S_B in physical coordinates.
        # Use the registered E_0 + 2*F_B cap on this same strip.
        hybrid_energy = (742-5*a)*(25*width)**2
        hybrid_charge = Q(18,95)
        bob_extra = hybrid_charge-symmetric_charge
        assert hybrid_energy > 0 and bob_extra == Q(12,665)
    if physical:
        physical_metrics = tuple((Q(3,20),credit,energy) for credit,energy in metrics) + (
            (symmetric_charge,Q(0),symmetric_energy),
            (symmetric_charge,bob_extra,hybrid_energy),
        )
    counts = Counter()
    margins = []
    def cut(left,right,v_lo,v_hi):
        W2_lo, W2_hi = 2*(left-h)/g, 2*(right-h)/g
        w_hi = v_hi*upper_root(W2_hi)
        A = (lower_root(1-left)+lower_root(1-6*d+5*left))/2
        p = lower_root((1-left)*(1-6*d+5*left))
        k = max(k0,A-w_hi)
        el,eh = 2*v_lo**2*W2_lo,2*v_hi**2*W2_hi
        R_plus = z*(4*(1-left)+2*v_hi**2*W2_lo)
        R_minus = z*(4*(1-right)+el)
        T_minus = z*(p+2*k*k)
        assert 0 < R_plus <= 4*z and A > w_hi and p > 0 and k > 0
        assert 4+6*d-10*right > 0 and 1-6*d+5*right <= 1-right and 4*v_hi**2/g < 4
        assert R_minus <= R_plus and alpha*lower_root(1-right) >= upper_root(1-left)
        wing_deficit = 2*z-T_minus
        if wing_deficit < 0:
            return "wing trace",None
        # Minimize the joint leakage cost over the cell, including its kink at A-k0.
        w_lo = v_lo*lower_root(W2_lo)
        w_opt = min(A/(alpha+1), max(Q(0), A-k0))
        w_use = min(w_hi, max(w_lo, w_opt))
        assert 0 <= w_lo <= w_use <= w_hi
        L_min = z*(4*alpha*(1-right)+p+2*(alpha*w_use**2+max(k0,A-w_use)**2))
        if L_min <= T or z >= 2*(n+L_min)/25:
            return None,None
        r_coeff = z*alpha**2*(1-right)
        t_coeff = max(z*k*k,z-wing_deficit-2*alpha*z*right)
        assert 0 < t_coeff and alpha*t_coeff <= r_coeff

        # The trace of the rank-four rectangle deficit determines how many
        # eigenvalues can saturate its cap. The reserve is concave on each bin.
        eigenvalue_cap = z*right
        x_lo, x_hi = 4*z-R_plus, 4*z-R_minus
        assert 0 <= x_lo <= x_hi <= 4*eigenvalue_cap
        rectangle_reserve = alpha**2 * _capped_rectangle_gap(eigenvalue_cap, x_lo, x_hi)
        assert rectangle_reserve >= 0

        parity = z*z*((alpha-1)**2*(1-right)*el+k*k*p+
                      2*(alpha-1)*(1-right)*max(0,el-2*right))

        ratio = L_min/T
        # Each choice of supporting slopes stays fixed during cell feedback.
        choices = [(Q(1),Q(1),"separate"), (ratio,ratio,"joint")]
        if mode in ("mixed", "contraction") or symmetric:
            choices.append((ratio+Q(1,500),ratio-Q(3,500),"split"))
        shapes = []
        for kappa_r,kappa_t,name in choices:
            lhs_slope = 2*kappa_t-1
            assert lhs_slope > 0
            sigma_r, sigma_t = kappa_r**2, kappa_t**2
            n_sigma = 4*alpha*sigma_r+2*sigma_t
            centered_trace = n_sigma+L_min
            assert z < 2*centered_trace/25
            norm = (4*alpha**2*sigma_r**2+2*sigma_t**2+8*sigma_r*alpha**2*z*(1-left)
                    +z*(L_min+alpha*(alpha-1)*R_plus)-centered_trace**2/25)
            rectangle_term = 2*alpha*(kappa_r-kappa_t)
            rectangle_term *= R_minus if rectangle_term >= 0 else R_plus
            lhs = (L_min+(L_min-T)**2/T-n if name == "separate"
                   else lhs_slope*L_min+rectangle_term-n_sigma)
            assert lhs > 0
            shapes.append((sigma_r,sigma_t,n_sigma,rectangle_term,lhs_slope,norm,lhs,name))
        U = n*z
        last_update = "initial"
        for _ in range(12):
            if L_min > U:
                counts[last_update+" feedback trace"] += 1
                return "trace iteration",None
            if on_feedback is not None:
                on_feedback(U)
            q = 2*alpha*(1+z*(1-right))-(n+U)/5
            y_low = max(0,2*z-U+alpha*R_minus)
            params = joint_parameters(z,right,p,k,el,eh,y_low,q)
            if params is None:
                counts[last_update+" projected trace"] += 1
                return "trace iteration",None
            y_sub = max(0,2*z-U+alpha*R_plus)
            wing_slope = z*(1-2*alpha*right)
            deficit = r_coeff*x_lo+t_coeff*y_sub+rectangle_reserve
            if 2*wing_deficit <= wing_slope and alpha*wing_slope <= r_coeff:
                quadratic_deficit = r_coeff*x_lo+y_sub*(wing_slope-y_sub)
                deficit = max(deficit, quadratic_deficit+rectangle_reserve)
                if mode in ("mixed", "contraction") or symmetric:
                    leakage_cap = z*(1-k*k)
                    reserve = _shared_leakage_reserve(
                        alpha, eigenvalue_cap, x_lo, x_hi, y_low, leakage_cap, rectangle_reserve,
                    )
                    if mode == "contraction" or symmetric:
                        contraction = _contraction_reserve(
                            alpha, eigenvalue_cap, leakage_cap, y_low, rectangle_reserve,
                        )
                        if contraction > reserve:
                            counts["contraction strengthened iterates"] += 1
                            reserve = contraction
                    if quadratic_deficit+reserve > deficit:
                        counts["mixed spectral strengthened iterates"] += 1
                        deficit = quadratic_deficit+reserve
            if coupled:
                bound = _coupled_wing_deficit(
                    alpha, z, right, k, U, R_plus, wing_deficit, rectangle_reserve,
                )
                if bound is not None and bound[0] > deficit:
                    deficit, branch = bound
                    counts["coupled "+branch+" improvements"] += 1
            gram_reserves = _gram_wing_reserves(
                alpha,z,right,k,U,R_plus,wing_deficit,rectangle_reserve,y_low,params[-1],
            ) if gram else ()
            if on_gram_reserves is not None:
                on_gram_reserves(gram_reserves)
            updates = []
            cuts = []
            for sigma_r,sigma_t,n_sigma,rectangle_term,lhs_slope,norm,lhs,name in shapes:
                qc = q+2*alpha*(sigma_r-1)-(n_sigma-n)/5
                a1,a2 = qc+2*sigma_t,qc+2*z*k*k
                complement_gap = sigma_t+z*(3*k*k-2-alpha*eh)+y_low
                complement_floor = Q(2,3)*max(0,complement_gap)**2
                weak = Q(10,3)*qc**2
                strong = a1*a1+a2*a2+(a1+a2)**2/3
                marginal = strong+weak+complement_floor
                parity_limit = params[-1]
                orientation_floor = min(complement_floor,
                    max(Q(0),strong-Q(5,6)*(2*qc+z*parity_limit)**2))
                assert qc > 0 and strong >= Q(5,6)*(2*qc+z*parity_limit)**2
                response = min(
                    energy*(norm-deficit-Q(3,20)*marginal-credit*(weak+orientation_floor)-
                            max(parity,_common_trace_projected_reserve(z,params,qc,Q(3,20)+credit)))
                    for credit,energy in metrics
                )
                if symmetric:
                    projected = _common_trace_projected_reserve(z,params,qc,symmetric_charge)
                    symmetric_response = symmetric_energy*(
                        norm-deficit-symmetric_charge*marginal-max(parity,projected)
                    )
                    if symmetric_response < response:
                        counts["symmetric metric strengthened responses"] += 1
                        response = symmetric_response
                if active_energy:
                    # The extra charge uses the physical tr_A marginal floor
                    # in either wing orientation and the same leakage interval.
                    projected = _common_trace_projected_reserve(z,params,qc,hybrid_charge)
                    hybrid_response = hybrid_energy*(
                        norm-deficit-symmetric_charge*marginal
                        -bob_extra*(weak+orientation_floor)-max(parity,projected)
                    )
                    if hybrid_response < response:
                        counts["hybrid strengthened responses"] += 1
                        response = hybrid_response
                if physical:
                    bound = physical_response(
                        z,params,qc,complement_gap,weak,strong,parity,
                        norm-deficit,physical_metrics,response,
                    )
                    if bound < response:
                        counts["wing complement strengthened responses"] += 1
                        response = bound
                if gram_reserves:
                    bound = _gram_physical_response(
                        z,params,qc,complement_gap,weak,strong,parity,
                        norm,physical_metrics,response,gram_reserves,
                    )
                    if bound < response:
                        counts["Gram strengthened responses"] += 1
                        response = bound
                if on_response is not None:
                    on_response(lhs, response)
                if lhs**2 > response:
                    margin = lhs-upper_root(max(0,response))
                    assert margin > 0
                    cuts.append((name,margin))
                    continue
                response_root = upper_root(response)
                if name != "separate":
                    candidate = (n_sigma-rectangle_term+response_root)/lhs_slope
                else:
                    disc = 4*T*(n+response_root)-3*T*T
                    assert disc > 0
                    candidate = (T+upper_root(disc))/2
                updates.append((candidate,name))
            if cuts:
                name,margin = cuts[0]
                counts[name+" moment"] += 1
                if name == "split":
                    counts["split-only at current iterate"] += 1
                return "moment",margin
            update,name = min(updates)
            if update >= U:
                break
            U,last_update = update,name
        if L_min > U:
            counts[last_update+" feedback trace"] += 1
            return "trace iteration",None
        return None,None

    domain = (h,d,Q(0),Q(1)) if cell is None else cell
    domain_area = (domain[1]-domain[0])*(domain[3]-domain[2])
    todo = [(*domain,0)]
    area = Q(0)
    unresolved_cells = []
    unresolved_area = Q(0)
    depth_reached = 0
    while todo:
        left,right,v_lo,v_hi,depth = todo.pop()
        assert h <= left < right <= d and 0 <= v_lo < v_hi <= 1
        depth_reached = max(depth_reached,depth)
        reason,margin = cut(left,right,v_lo,v_hi)
        if reason:
            counts[reason] += 1
            area += (right-left)*(v_hi-v_lo)
            if margin is not None:
                margins.append(margin)
            continue
        if depth == depth_limit:
            if not coupled:
                return dict(strip=[str(a),str(b)], unresolved=True, depth=depth,
                            cell=list(map(str,(left,right,v_lo,v_hi))),counts=dict(counts)),None
            unresolved_cells.append(list(map(str,(left,right,v_lo,v_hi))))
            unresolved_area += (right-left)*(v_hi-v_lo)
            continue
        counts["splits"] += 1
        if on_split is not None:
            on_split((left,right,v_lo,v_hi),depth)
        if depth % 2 == 0:
            mid = (left+right)/2
            todo.extend(((left,mid,v_lo,v_hi,depth+1),(mid,right,v_lo,v_hi,depth+1)))
        else:
            mid = (v_lo+v_hi)/2
            todo.extend(((left,right,v_lo,mid,depth+1),(left,right,mid,v_hi,depth+1)))
    leaves = sum(counts[key] for key in ("wing trace","trace iteration","moment"))
    assert leaves + len(unresolved_cells) == counts["splits"]+1
    assert area + unresolved_area == domain_area and (unresolved_area == 0) == (not unresolved_cells)
    assert counts["moment"] == len(margins)
    margin = min(margins,default=None)
    row = dict(strip=[str(a),str(b)], unresolved=False, depth=depth_reached,
               leaves=leaves, checked_area=True, counts=dict(counts),
               minimum_margin=traded_interval(margin) if margin is not None else None)
    if projection:
        row["trace_budget"] = trace_budget
    if coupled:
        row.update(unresolved=len(unresolved_cells), unresolved_cells=unresolved_cells,
                   excluded_area=str(area), unresolved_area=str(unresolved_area), domain_area=str(domain_area),
                   exact_minimum_margin=str(margin) if margin is not None else None)
    return row,margin

def _check_10320_refinement(width, frontier):
    """Replay the first depth-14 parent and its alternative closed v split."""
    assert len(frontier) == 35 and len({(a,b) for a,b,_ in frontier}) == 8
    a,b,cell = frontier[0]
    assert (a,b) == (Q(118),Q(473,4))
    _,d,h,*_ = _common_trace_geometry(width,a,b,projection=True)
    left,right,v_lo,v_hi = cell
    assert ((left-h)/(d-h),(right-h)/(d-h),v_lo,v_hi) == (Q(127,128),1,Q(127,128),1)
    gaps = []
    parent,margin = _common_trace_cover(
        width,a,b,0,mode="physical",cell=cell,
        on_response=lambda lhs,cap: gaps.append(lhs*lhs-cap),
    )
    assert parent["unresolved"] == 1 and margin is None
    assert len(gaps) == 21 and max(gaps) < 0
    assert traded_interval(max(gaps)) == "[-10719934,-10719933)/10^12"
    split = Q(191,192)
    assert split == v_lo+(v_hi-v_lo)/3
    children = ((left,right,v_lo,split),(left,right,split,v_hi))
    results = []
    for child,expected in zip(children,("[20976869,20976870)/10^12",
                                        "[15642400,15642401)/10^12")):
        row,margin = _common_trace_cover(width,a,b,0,mode="physical",cell=child)
        assert row["unresolved"] == 0 and row["leaves"] == row["counts"]["moment"] == 1
        assert row["checked_area"] and margin > 0 and traded_interval(margin) == expected
        results.append(dict(cell=list(map(str,child)),margin=str(margin),margin_interval=expected))
    return dict(kind="10320_refinement",depth14_parents=len(frontier),
                affected_strips=8,strip=list(map(str,(a,b))),cell=list(map(str,cell)),
                evaluations=len(gaps),best_squared_gap=str(max(gaps)),
                best_squared_gap_interval=traded_interval(max(gaps)),
                split_v=str(split),children=results)


def _kernel_complement_reserve(z, params, q, gap, kernel_gap, weak_charge):
    """Minimize the joint reserve against both same-state marginal bounds."""
    constant, linear, curvature, limit = params
    A = z*z*(curvature+Q(5,6)*weak_charge)
    B = -z*z*linear+Q(10,3)*weak_charge*q*z
    weight = Q(2,3)*weak_charge
    lines = ((Q(0),Q(0)), (gap,Q(49,10)*z), (kernel_gap,z))
    assert A > 0 and weight >= 0 and limit >= 0 and z > 0
    knots = {Q(0),limit}
    for (c1,s1),(c2,s2) in combinations(lines,2):
        cross = (c2-c1)/(s1-s2)
        if 0 < cross < limit:
            knots.add(cross)
    pieces = tuple(pairwise(sorted(knots))) or ((Q(0),Q(0)),)
    values = []
    for lo,hi in pieces:
        c,s = max(lines,key=lambda line: line[0]+line[1]*(lo+hi)/2)
        assert all(c+s*j == max(ci+si*j for ci,si in lines) for j in (lo,hi))
        vertex = -(B+2*weight*c*s)/(2*(A+weight*s*s))
        j = min(hi,max(lo,vertex))
        values.append(z*z*constant+B*j+A*j*j+weight*(c+s*j)**2)
    return min(values)


def _check_10318_refinement(width, frontier):
    """Verify the first inherited parent and its same-state kernel marginal cut."""
    assert len(frontier) == 40
    a,b,cell = frontier[0]
    assert (a,b) == (Q(471,4),Q(118))
    z,d,h,g,k0,*_ = _common_trace_geometry(width,a,b,projection=True)
    left,right,v_lo,v_hi = cell
    normalized = ((left-h)/(d-h),(right-h)/(d-h),v_lo,v_hi)
    assert normalized == (Q(127,128),1,Q(127,128),1) and right == d
    alpha = Q(13,5)
    wbar = upper_root(2*(d-h)/g)
    assert k0 > wbar > 0
    gain = k0*(k0-wbar)/(wbar*(k0+wbar))
    assert gain > 1
    A = (lower_root(1-left)+lower_root(1-6*d+5*left))/2
    k = max(k0,A-v_hi*wbar)
    ratio = right/(1-k*k)
    eta = 2*alpha-alpha**2*ratio
    wing,both = 2*alpha*ratio-1,eta*ratio-1
    assert eta > 0 and wing < 0 and both < 0
    assert tuple(map(traded_interval,(ratio,wing,both))) == (
        "[112373402181,112373402182)/10^12",
        "[-415658308658,-415658308657)/10^12",
        "[-501022111719,-501022111718)/10^12",
    )

    def audit(part=cell, mode="physical", **callbacks):
        pairs = []
        row,margin = _common_trace_cover(
            width,a,b,0,mode=mode,cell=part,
            on_response=lambda lhs,cap: pairs.append((lhs,cap)), **callbacks,
        )
        return row,margin,pairs

    baseline,margin,old = audit()
    assert baseline["unresolved"] == 1 and margin is None and len(old) == 21
    old_gap = max(lhs*lhs-cap for lhs,cap in old)
    assert old_gap < 0 and traded_interval(old_gap) == "[-4006904,-4006903)/10^12"
    gram_reserves = []
    gram,margin,gram_pairs = audit(mode="gram",on_gram_reserves=gram_reserves.append)
    assert gram["unresolved"] == 1 and margin is None and gram_pairs == old
    assert len(gram_reserves) == 7 and not any(gram_reserves)

    mid = (left+right)/2
    assert (mid-h)/(d-h) == Q(255,256)
    area = (right-left)*(v_hi-v_lo)
    children = []
    for part,expected in zip(((left,mid,v_lo,v_hi),(mid,right,v_lo,v_hi)),
                             ("[1496866544,1496866545)/10^12","[645852879,645852880)/10^12")):
        row,margin,_ = audit(part)
        assert row["unresolved"] == 0 and row["leaves"] == row["counts"]["moment"] == 1
        assert row["checked_area"] and margin > 0 and traded_interval(margin) == expected
        children.append(dict(cell=part,margin=margin,margin_interval=expected,area=row["excluded_area"]))
    assert sum(Q(child["area"]) for child in children) == area

    def variant(*, kernel, narrow, uniform_only=False):
        states = []
        feedback = []

        def joint_parameters(z,right,p,k,el,eh,y,q):
            params = _common_trace_joint_parameters(z,right,p,k,el,eh,y,q)
            H = 2-p-2*k*k-y/z
            assert params is not None and p > eh and H >= 0
            limit = min(params[-1],H) if narrow else params[-1]
            gamma_hi = min(eh,H/(gain-1))
            U = feedback[-1]
            R_minus = z*(4*(1-right)+el)
            assert y == max(0,2*z-U+alpha*R_minus)
            states.append(dict(y_lower=y,U=U,
                               inherited_limit=params[-1],overlap_H=H,
                               limit=limit,gamma_upper=gamma_hi,
                               extra_gap=alpha*z*(eh+el/2-Q(3,2)*gamma_hi),
                               responses=[]))
            if narrow and not kernel:
                return params[:-1]+(limit,)
            return params

        def response(z,params,q,gap,weak,strong,parity,norm,metrics,inherited):
            state = states[-1]
            original = params[:-1]+(state["inherited_limit"],)
            control = _common_trace_physical_response(
                z,original,q,gap,weak,strong,parity,norm,metrics,inherited,
            )
            if not kernel:
                return _common_trace_physical_response(
                    z,params,q,gap,weak,strong,parity,norm,metrics,control,
                )
            selected = params[:-1]+(state["limit"],)
            kernel_gap = gap+state["extra_gap"]
            caps = []
            assert len(metrics) == 5
            for bob_is_weak in (True,False):
                cap = control
                for base,extra,energy in metrics:
                    bw = base+extra if bob_is_weak else base
                    bs = base if bob_is_weak else base+extra
                    if uniform_only:
                        joint = _common_trace_complement_reserve(z,selected,q,gap,bw)
                    else:
                        joint = _kernel_complement_reserve(z,selected,q,gap,kernel_gap,bw)
                    uniform = parity+Q(2,3)*bw*max(0,gap,kernel_gap)**2
                    cap = min(cap,energy*(norm-bw*weak-bs*strong-max(uniform,joint)))
                caps.append(cap)
            new = max(caps)
            assert new <= control
            state["responses"].append(dict(control_at_same_U=control,new=new,
                                           baseline_gap=gap,kernel_gap=kernel_gap,
                                           orientation_caps=caps))
            return new

        row,margin,pairs = audit(joint_parameters=joint_parameters,physical_response=response,
                                 on_feedback=feedback.append)
        if kernel:
            responses = [item for state in states for item in state["responses"]]
            for (lhs,cap),item in zip(pairs,responses,strict=True):
                assert item["new"] == cap
                item.update(demand=lhs,old_gap=lhs*lhs-item["control_at_same_U"],
                            new_gap=lhs*lhs-cap,improvement=item["control_at_same_U"]-cap)
        return row,margin,pairs,states

    leakage,_,leakage_pairs,leakage_states = variant(kernel=False,narrow=True)
    uniform,_,uniform_pairs,_ = variant(kernel=True,narrow=False,uniform_only=True)
    assert leakage["unresolved"] == uniform["unresolved"] == 1
    assert leakage_pairs == uniform_pairs == old and len(leakage_states) == 7
    assert all(state["limit"] < state["inherited_limit"] for state in leakage_states)
    joint,margin,pairs,states = variant(kernel=True,narrow=False)
    narrowed,narrowed_margin,narrowed_pairs,_ = variant(kernel=True,narrow=True)
    assert pairs == narrowed_pairs and margin == narrowed_margin
    assert pairs[:3] == old[:3] and len(states) == 2 and len(pairs) == 6
    assert all(len(state["responses"]) == 3 for state in states)
    assert joint["unresolved"] == narrowed["unresolved"] == 0
    assert joint["leaves"] == joint["counts"]["split moment"] == 1
    assert Q(joint["excluded_area"]) == Q(narrowed["excluded_area"]) == area
    decisive = states[1]["responses"][2]
    assert decisive["control_at_same_U"] == old[5][1] and decisive["demand"] == old[5][0]
    assert decisive["new_gap"]-decisive["old_gap"] == decisive["improvement"] > 0
    assert decisive["new_gap"] == max(lhs*lhs-cap for lhs,cap in pairs)
    intervals = {key: traded_interval(decisive[key]) for key in ("old_gap","new_gap","improvement")}
    assert intervals == dict(old_gap="[-9165577,-9165576)/10^12",
                             new_gap="[1349630,1349631)/10^12",
                             improvement="[10515207,10515208)/10^12")
    assert margin > 0 and traded_interval(margin) == "[3545323,3545324)/10^12"
    pair_digests = {
        name: sha256(dumps(values,default=str,separators=(",",":")).encode()).hexdigest()
        for name,values in (("inherited",old),("gram",gram_pairs),("leakage_only",leakage_pairs),
                            ("uniform_only",uniform_pairs),("joint",pairs),("joint_narrowed",narrowed_pairs))
    }
    return dict(kind="10318_refinement",depth14_parents=len(frontier),strip=(a,b),cell=cell,
                normalized=normalized,split_delta_normalized=Q(255,256),children=children,
                area=area,margin=margin,margin_interval=traded_interval(margin),
                inherited_best_squared_gap=old_gap,gram_iterations=len(gram_reserves),
                gram_admitted_reserves=sum(map(len,gram_reserves)),gram_ratio=ratio,
                gram_eta=eta,wing_curvature=wing,both_curvature=both,wing_gain=gain,
                pair_digests=pair_digests,feedback_states=states,intervals=intervals)


def _selected_column_response_hooks(stats, *, gain=None, states=None, comparisons=None):
    """Strengthen the physical response using the same two rectangle columns."""
    if gain is not None:
        assert 1 < gain < 2
    old = selected = combined = None
    selected_credit = combined_credit = Q(0)

    def tighten(z, p, k, el, eh, y, bound, limit=None):
        # g_2 >= p-e+j+max(0,e-bound) and k_phys^2+j <= trace.
        trace = (2-p+bound-y/z)/2
        credit = k*k*max(0,el-bound)
        if trace < k*k or bound < 0:
            return None,z*z*credit
        constant,linear,curvature,J = old
        new_limit = min(J,trace-k*k) if limit is None else min(J,trace-k*k,limit)
        assert 0 <= new_limit <= J
        return (constant+credit,linear-curvature*(eh-bound)/2,curvature,new_limit),z*z*credit

    def parameters(z,right,p,k,el,eh,y,q):
        nonlocal old,selected,combined,selected_credit,combined_credit
        old = _common_trace_joint_parameters(z,right,p,k,el,eh,y,q)
        if old is None:
            return None
        bound = min(eh,2*right)
        selected,selected_credit = tighten(z,p,k,el,eh,y,bound)
        if selected is None:
            stats["selected_column_trace_exclusions"] += 1
        elif selected != old:
            stats["selected_column_joint_strengthenings"] += 1
        if gain is not None:
            H = 2-p-2*k*k-y/z
            bound = min(bound,H/(gain-1))
            combined,combined_credit = tighten(z,p,k,el,eh,y,bound,H)
            if states is not None:
                states.append(dict(z=z,u=right,p=p,k=k,el=el,eh=eh,y=y,H=H,
                                   combined_bound=bound,combined_params=combined))
        # The inherited scalar caps retain their original parameters.
        return old

    def response(z,params,q,gap,weak,strong,parity,norm,metrics,inherited):
        assert params == old
        def cap(parameters,credit,control):
            if parameters is None:
                return min(Q(0),control)
            return _common_trace_physical_response(
                z,parameters,q,gap,weak,strong,parity+credit,norm,metrics,control,
            )
        control = cap(old,Q(0),inherited)
        selected_cap = cap(selected,selected_credit,control)
        assert selected_cap <= control
        if selected_cap < control:
            stats["selected_column_response_strengthenings"] += 1
        if gain is None:
            return selected_cap
        new = cap(combined,combined_credit,selected_cap)
        assert new <= selected_cap
        if comparisons is not None:
            comparisons.append(dict(control=control,selected=selected_cap,new=new,
                                    credit=combined_credit,normal=parity,combined_params=combined))
        return new

    return dict(joint_parameters=parameters,physical_response=response)


def _check_10317_refinement(width, frontier):
    """Compare the same first depth-14 parent with and without the wing loss."""
    a,b,cell,depth = frontier[0]
    assert (a,b,depth) == (Q(471,4),Q(118),14)
    z,d,h,g,k0,*_ = _common_trace_geometry(width,a,b,projection=True)
    left,right,v_lo,v_hi = cell
    normalized = ((left-h)/(d-h),(right-h)/(d-h),v_lo,v_hi)
    assert normalized == (Q(127,128),1,Q(127,128),1)
    wbar = upper_root(2*(d-h)/g)
    assert 0 < wbar < k0
    gain = k0*(k0-wbar)/(wbar*(k0+wbar))
    assert 1 < gain < 2

    def audit(**hooks):
        pairs = []
        row,margin = _common_trace_cover(
            width,a,b,0,mode="physical",cell=cell,
            on_response=lambda lhs,cap: pairs.append((lhs,cap)),**hooks,
        )
        return row,margin,pairs,max(lhs*lhs-cap for lhs,cap in pairs)

    control,_,old,old_gap = audit()
    selected,_,column,column_gap = audit(**_selected_column_response_hooks(Counter()))
    states,comparisons = [],[]
    combined,margin,pairs,new_gap = audit(**_selected_column_response_hooks(
        Counter(),gain=gain,states=states,comparisons=comparisons,
    ))
    area = (right-left)*(v_hi-v_lo)
    assert control["unresolved"] == selected["unresolved"] == 1
    assert len(old) == len(column) == 21
    assert len(states) == 3 and len(pairs) == len(comparisons) == 9
    assert combined["unresolved"] == 0 and combined["leaves"] == combined["counts"]["moment"] == 1
    assert Q(combined["excluded_area"]) == Q(combined["domain_area"]) == area
    assert all(0 <= state["combined_bound"] < state["el"] for state in states)
    for (lhs,cap),item in zip(pairs,comparisons,strict=True):
        assert cap == item["new"]
        item.update(demand=lhs,baseline_gap=lhs*lhs-item["control"],
                    selected_gap=lhs*lhs-item["selected"],combined_gap=lhs*lhs-cap)
    decisive = comparisons[-1]
    assert decisive["selected_gap"] < 0 < decisive["combined_gap"] == new_gap
    intervals = dict(inherited=traded_interval(old_gap),selected=traded_interval(column_gap),
                     combined=traded_interval(new_gap),margin=traded_interval(margin),
                     same_feedback_inherited=traded_interval(decisive["baseline_gap"]),
                     same_feedback_selected=traded_interval(decisive["selected_gap"]))
    assert intervals == dict(inherited="[-20665642,-20665641)/10^12",
                             selected="[-7299192,-7299191)/10^12",
                             combined="[11369220,11369221)/10^12",
                             margin="[29871652,29871653)/10^12",
                             same_feedback_inherited="[-20547924,-20547923)/10^12",
                             same_feedback_selected="[-7262768,-7262767)/10^12")
    pair_digests = {
        name: sha256(dumps(values,default=str,separators=(",",":")).encode()).hexdigest()
        for name,values in (("inherited",old),("selected",column),("combined",pairs))
    }
    return dict(kind="10317_refinement",strip=(a,b),cell=cell,depth=depth,normalized=normalized,
                area=area,gain=gain,intervals=intervals,margin=margin,
                gaps=dict(inherited=old_gap,selected=column_gap,combined=new_gap),
                pair_digests=pair_digests,feedback_states=states,same_feedback=comparisons)


def _product_overlap_response_hooks(d, h, g, k0, column_stats, overlap_stats):
    """Compose the selected-column cap with the same-state product bound."""
    alpha = Q(13,5)
    wbar = upper_root(2*(d-h)/g)
    assert wbar > 0
    gain = k0*(k0-wbar)/(wbar*(k0+wbar))
    selected = _selected_column_response_hooks(column_stats)
    overlap = None

    def parameters(z, right, p, k, el, eh, y, q):
        nonlocal overlap
        old = selected["joint_parameters"](z,right,p,k,el,eh,y,q)
        overlap = None
        if old is None:
            return None
        if not (0 < wbar < k0 and gain > 1):
            overlap_stats["gain_guard_fallback_iterates"] += 1
            return old
        H = 2-p-2*k*k-y/z
        if H < 0:
            overlap_stats["trace_impossible_iterates"] += 1
            return None
        gamma_bound = min(eh,H/(gain-1))
        A = alpha*lower_root(1-right)
        assert 0 <= gamma_bound and k >= k0 and A >= k > 0
        if gamma_bound < p and A > k:
            # The concave simultaneous product is bounded at its endpoints.
            product_floor = min(k*k*p,(k*k+gain*gamma_bound/2)*(p-gamma_bound))
            slope = A/k-1
            overlap = (A*A*el+product_floor,2*A*k-k*k+slope*(H+gamma_bound)/2,
                       slope/2,min(old[-1],H))
            overlap_stats["admitted_iterates"] += 1
        else:
            overlap_stats["product_guard_fallback_iterates"] += 1
        return old

    def response(z, params, q, gap, weak, strong, parity, norm, metrics, incoming):
        control = selected["physical_response"](
            z,params,q,gap,weak,strong,parity,norm,metrics,incoming,
        )
        if overlap is None:
            return control
        cap = _common_trace_physical_response(
            z,overlap,q,gap,weak,strong,parity,norm,metrics,control,
        )
        assert cap <= control
        overlap_stats["strengthened_responses"] += int(cap < control)
        return cap

    return dict(joint_parameters=parameters,physical_response=response),wbar,gain


def _closed_cover_paths(domain, splits):
    """Reconstruct the full closed partition from the recorded midpoint splits."""
    pending = [(domain,"")]
    used = set()
    terminals = []
    while pending:
        cell,path = pending.pop()
        if cell not in splits:
            terminals.append((cell,path))
            continue
        assert cell not in used and splits[cell] == len(path)
        used.add(cell)
        left,right,v_lo,v_hi = cell
        if len(path) % 2 == 0:
            mid = (left+right)/2
            children = (left,mid,v_lo,v_hi),(mid,right,v_lo,v_hi)
        else:
            mid = (v_lo+v_hi)/2
            children = (left,right,v_lo,mid),(left,right,mid,v_hi)
        pending.extend((child,path+str(i)) for i,child in enumerate(children))
    assert used == splits.keys()
    return terminals


def _check_product_overlap_cover(width, strips, depth_limit):
    """Replay the selected-column and product-overlap response on all strips."""
    rows,frontier = [],[]
    counts,column_stats,overlap_stats = Counter(),Counter(),Counter()
    for index,(a,b) in enumerate(strips,1):
        z,d,h,g,k0,metrics,T,budget = _common_trace_geometry(width,a,b,projection=True)
        M = 25*width
        root_input = Q(min(1266,2597-11*a),10)*TRADED_SCHMIDT_CAP
        root = upper_root(root_input)
        grid = Q(1,10**12)
        assert 0 <= root-grid and (root-grid)**2 <= root_input <= root**2
        assert (root/grid).denominator == 1
        assert z == (1+M*(Q(9,4)+root))**2 and 1 < z < Q(8,5)
        assert 0 < h < d < 1 and 1-6*d+5*h > 0 and g > 1 and k0 > 0
        assert 0 < b*M*M < 1 and metrics[0] == (0,min(129,371-2*a)*M*M)
        assert Q(62,5) < T < Q(62,5)*z and T == min(Q(budget["new"]),Q(budget["inherited"]))

        splits = {}
        columns,overlap = Counter(),Counter()
        hooks,wbar,gain = _product_overlap_response_hooks(d,h,g,k0,columns,overlap)

        def record_split(cell, depth):
            assert cell not in splits
            splits[cell] = depth
            if depth >= 14:
                frontier.append((a,b,cell,depth))

        row,margin = _common_trace_cover(
            width,a,b,depth_limit,mode="physical",on_split=record_split,**hooks,
        )
        terminals = _closed_cover_paths((h,d,Q(0),Q(1)),splits)
        assert row["checked_area"] and row["unresolved"] == 0 and not row["unresolved_cells"]
        assert len(terminals) == row["leaves"] and len(splits) == row["counts"].get("splits",0)
        assert max(len(path) for _,path in terminals) == row["depth"]
        exact_area = sum((u-l)*(v_hi-v_lo) for (l,u,v_lo,v_hi),_ in terminals)
        assert exact_area == Q(row["excluded_area"]) == Q(row["domain_area"]) == d-h
        assert Q(row["unresolved_area"]) == 0
        assert margin is None or margin > 0
        counts.update(row["counts"])
        column_stats.update(columns)
        overlap_stats.update(overlap)
        rows.append(dict(
            index=index,row=row,geometry=dict(z=z,d=d,h=h,g=g,k0=k0,metrics=metrics,T=T,
                                             trace_budget=budget,wbar=wbar,gain=gain),
            column_stats=columns,overlap_stats=overlap,
            terminal_paths=[path for _,path in terminals],unresolved_paths=[],
        ))

    minimum = min(Q(item["row"]["exact_minimum_margin"]) for item in rows
                  if item["row"]["exact_minimum_margin"] is not None)
    summary = dict(
        mode="both",width=width,depth_limit=depth_limit,counts=counts,
        depth=max(item["row"]["depth"] for item in rows),
        leaves=sum(item["row"]["leaves"] for item in rows),unresolved=0,
        exact_minimum_margin=minimum,minimum_margin_interval=traded_interval(minimum),
        strips=len(rows),column_stats=column_stats,overlap_stats=overlap_stats,
        frontier_count=len(frontier),
        frontier_sha256=sha256(dumps(frontier,default=str,separators=(",",":")).encode()).hexdigest(),
    )
    if width == Q(1,10300):
        leaves, moment, splits, split_frontier = 1446, 1175, 1388, 200
        least_margin = "[73504,73505)/10^12"
        increment = Q(7,106162100)
        half_widths = (Q(1,20600),Q(1,164800),Q(1,329600))
        certificate_sha256 = "cd87088e33b15cb500a164b24c2736a11090fc1514c790f8ea37217a39055cbd"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10307):
        leaves, moment, splits, split_frontier = 1285, 1021, 1227, 95
        least_margin = "[313977,313978)/10^12"
        increment = Q(1,106244556)
        half_widths = (Q(1,20614),Q(1,164912),Q(1,329824))
        certificate_sha256 = "4156d7711af4aa8274f76eeb2280cc50632d293ef5e0dd6e4c958026a1b7b553"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10308):
        leaves, moment, splits, split_frontier = 1265, 1001, 1207, 84
        least_margin = "[711508,711509)/10^12"
        increment = Q(1,106265172)
        half_widths = (Q(1,20616),Q(1,164928),Q(1,329856))
        certificate_sha256 = "3bf45e65b6615224f3b2f9e8bf59af4afe74469f43d48ee1233b871000df2599"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10309):
        leaves, moment, splits, split_frontier = 1252, 988, 1194, 76
        least_margin = "[397664,397665)/10^12"
        increment = Q(1,106285790)
        half_widths = (Q(1,20618),Q(1,164944),Q(1,329888))
        certificate_sha256 = "39915ace3dd33629ae23d96a565a26c5fd2cf42bd1f49a1ea66c59d993fe7652"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10310):
        leaves, moment, splits, split_frontier = 1238, 974, 1180, 67
        least_margin = "[90138,90139)/10^12"
        increment = Q(1,106306410)
        half_widths = (Q(1,20620),Q(1,164960),Q(1,329920))
        certificate_sha256 = "fd55bc4d88fa9649fe25ff9cc76d5acfbc7c86f9959bc4a08c18577b4f3e4707"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10311):
        leaves, moment, splits, split_frontier = 1221, 957, 1163, 60
        least_margin = "[612980,612981)/10^12"
        increment = Q(1,106327032)
        half_widths = (Q(1,20622),Q(1,164976),Q(1,329952))
        certificate_sha256 = "f0436fa20a24fcb4aadcf279cc05e60736c687171c16d70a5b58ddf02617a7ba"
        assert width < Q(354253082797682393226303934909,10**32)
    elif width == Q(1,10312):
        leaves, moment, splits, split_frontier = 1202, 940, 1144, 51
        least_margin = "[150446,150447)/10^12"
        increment = Q(1,106347656)
        half_widths = (Q(1,20624),Q(1,164992),Q(1,329984))
        certificate_sha256 = "e655d1ecfe83df1628b1f36542163a60f9ac00b67d92afa7313aae0a6d7f4e63"
    elif width == Q(1,10313):
        leaves, moment, splits, split_frontier = 1188, 928, 1130, 45
        least_margin = "[350367,350368)/10^12"
        increment = Q(1,106368282)
        half_widths = (Q(1,20626),Q(1,165008),Q(1,330016))
        certificate_sha256 = "f6b35308a5e95ea9ac1d6de1514bde718f8f5d3ffd27287352c37b16a6b29e3f"
    elif width == Q(1,10314):
        leaves, moment, splits, split_frontier = 1176, 916, 1118, 41
        least_margin = "[983904,983905)/10^12"
        increment = Q(1,106388910)
        half_widths = (Q(1,20628),Q(1,165024),Q(1,330048))
        certificate_sha256 = "dc7c15bc4ccb2f2498c11d3aa3904e501819aebe113671fd0e76847f55459934"
    elif width == Q(1,10315):
        leaves, moment, splits, split_frontier = 1166, 906, 1108, 38
        least_margin = "[322611,322612)/10^12"
        increment = Q(1,106409540)
        half_widths = (Q(1,20630),Q(1,165040),Q(1,330080))
        certificate_sha256 = "dcb4bd5070f1a9b50ea57ef6731c5c7e69417610065915b955e122d253216652"
    else:
        assert width == Q(1,10316)
        leaves, moment, splits, split_frontier = 1160, 900, 1102, 36
        least_margin = "[2016159,2016160)/10^12"
        increment = Q(1,106430172)
        half_widths = (Q(1,20632),Q(1,165056),Q(1,330112))
        certificate_sha256 = "04559fbf6ad2f59c1de2d243dfe3f9f97c79bb941f276ccf334a721da1a5b4aa"
    deepest = {10300: 19, 10307: 17, 10308: 17, 10309: 17, 10310: 17, 10311: 17, 10312: 17, 10313: 16}.get(width.denominator, 15)
    assert (summary["strips"],summary["leaves"],summary["depth"],depth_limit) == (58,leaves,deepest,19)
    wing_trace = {10300: 271, 10307: 264, 10308: 264, 10309: 264, 10310: 264, 10311: 264, 10312: 262}.get(width.denominator, 260)
    assert (counts["wing trace"],counts["moment"],counts["trace iteration"],counts["splits"]) == (wing_trace,moment,0,splits)
    assert len(frontier) == split_frontier
    assert all(14 <= depth < deepest for _,_,_,depth in frontier)
    assert summary["minimum_margin_interval"] == least_margin
    previous_denominator = 10307 if width == Q(1,10300) else width.denominator+1
    assert width-Q(1,previous_denominator) == increment
    assert (width/2,width/16,width/32) == half_widths
    assert width < Q(354253082797682393226303948598,10**32)
    certificate = dumps(dict(rows=rows,summary=summary,frontier=frontier),
                        default=str,sort_keys=True,separators=(",",":"))
    # Pin the exact combined-mode certificate, including all rational geometry and paths.
    assert sha256((certificate+"\n").encode()).hexdigest() == certificate_sha256
    print(certificate,flush=True)


def check_common_trace_traded_width(mask, denominator=10329):
    """Exclude the chosen closed endpoint in the registered real fixed-mask model."""
    mode = {
        10300: "physical",
        10307: "physical", 10308: "physical", 10309: "physical", 10310: "physical", 10311: "physical", 10312: "physical", 10313: "physical", 10314: "physical", 10315: "physical", 10316: "physical",
        10317: "physical", 10318: "physical", 10319: "physical", 10320: "physical", 10321: "gram", 10322: "physical", 10323: "coupled", 10324: "projection", 10325: "hybrid", 10326: "symmetric",
        10327: "contraction",
        10328: "mixed", 10329: "rect",
    }[denominator]
    width = Q(1, denominator)
    depth_limit = 19 if mode in ("gram", "physical", "coupled") else 31
    ports = set(traded_ports())
    assert len(ports) == 400 and mask <= ports
    assert len(mask) == 48 and len(ports - mask) == 352
    assert check_traded_weighted_energy(mask, width) == Q(633, 5)
    assert check_traded_weighted_energy(mask, width, mixed_tie=1) == 371
    endpoints = (Q(0), Q(108)) + tuple(Q(i, 4) for i in range(436, 493))
    if mode == "contraction":
        # Quarter the original closed strip [118, 473/4].
        endpoints = tuple(sorted((*endpoints, Q(1889,16), Q(945,8), Q(1891,16))))
    strips = tuple(pairwise(endpoints))
    assert endpoints[0] == 0 and endpoints[-1] == 123
    assert all(a < b for a, b in strips) and sum(b-a for a, b in strips) == 123
    if denominator in (10300,10307,10308,10309,10310,10311,10312,10313,10314,10315,10316):
        _check_product_overlap_cover(width,strips,depth_limit)
        print(f"PASS m_* > {width} for the fixed traded mask.")
        print("Normalized POVM half-widths excluded", width/16, width/32)
        return
    rows, margins = [], []
    frontier14 = []
    frontier17 = []
    column_stats = Counter()
    hooks = _selected_column_response_hooks(column_stats) if denominator == 10317 else {}
    for a, b in strips:
        def record_split(cell,depth):
            if depth == 14:
                frontier14.append((a,b,cell))
            if denominator == 10317 and depth >= 14:
                frontier17.append((a,b,cell,depth))
        if denominator in (10317, 10318, 10319, 10320):
            z,d,h,g,k,metrics,T,budget = _common_trace_geometry(width,a,b,projection=True)
            M = 25*width
            root_input = Q(min(1266,2597-11*a),10)*TRADED_SCHMIDT_CAP
            root = upper_root(root_input)
            grid = Q(1,10**12)
            assert (root-grid)**2 <= root_input < root**2 and (root/grid).denominator == 1
            assert 0 < b*M*M < 1 and z == (1+M*(Q(9,4)+root))**2 and 1 < z < Q(8,5)
            assert 0 < h < d < 1 and 1-6*d+5*h > 0 and g > 1 and k > 0
            assert metrics[0] == (0,min(129,371-2*a)*M*M)
            assert Q(62,5) < T < Q(62,5)*z and T == min(Q(budget["new"]),Q(budget["inherited"]))
        row, margin = _common_trace_cover(
            width,a,b,depth_limit,mode=mode,
            on_split=record_split if denominator in (10317,10318,10320) else None,
            **hooks,
        )
        if denominator in (10317,10318):
            assert row["checked_area"] and not row["unresolved"]
            assert Q(row["excluded_area"]) == Q(row["domain_area"]) == d-h
        print(dumps(row, sort_keys=True), flush=True)
        if mode not in ("gram", "physical", "coupled"):
            assert not row["unresolved"], row
        rows.append(row)
        if margin is not None:
            margins.append(margin)
    assert all(not row["unresolved"] for row in rows)
    totals = Counter()
    for row in rows:
        totals.update(row["counts"])
    summary = dict(
        width=str(width), mode=mode, depth_limit=depth_limit, strips=len(rows),
        leaves=sum(row["leaves"] for row in rows), depth=max(row["depth"] for row in rows),
        counts=dict(totals), unresolved=0, minimum_positive_margin=traded_interval(min(margins)),
    )
    assert min(margins) > 0
    if denominator == 10317:
        assert (summary["strips"],summary["leaves"],summary["depth"],depth_limit) == (58,1170,15,19)
        assert (totals["wing trace"],totals["moment"],totals["trace iteration"],totals["splits"]) == (258,912,0,1112)
        assert column_stats == dict(selected_column_joint_strengthenings=7661,
                                    selected_column_response_strengthenings=15403)
        assert summary["minimum_positive_margin"] == "[1732648,1732649)/10^12"
        assert len(frontier17) == 41 and max(row["depth"] for row in rows[:37]) == 14
        assert width-Q(1,10318) == Q(1,106450806)
        assert (width/2,width/16,width/32) == (Q(1,20634),Q(1,165072),Q(1,330144))
        assert width < Q(354253082797682393226303948598,10**32)
        summary["exact_minimum_margin"] = str(min(margins))
        summary["selected_columns_stats"] = dict(column_stats)
        summary["frontier_depth_at_least_14"] = len(frontier17)
        summary["frontier_sha256"] = sha256(dumps(frontier17,default=str,separators=(",",":")).encode()).hexdigest()
        refinement = _check_10317_refinement(width,frontier17)
        assert refinement["margin"] > min(margins)
        print(dumps(refinement,default=str,sort_keys=True))
    elif denominator == 10318:
        assert (summary["strips"],summary["leaves"],summary["depth"],depth_limit) == (58,1168,15,19)
        assert (totals["wing trace"],totals["moment"],totals["splits"]) == (258,910,1110)
        assert summary["minimum_positive_margin"] == "[91414,91415)/10^12"
        assert rows[37]["strip"] == ["471/4","118"] and rows[37]["depth"] == 15
        assert max(row["depth"] for row in rows[:37]) == 14
        assert width-Q(1,10319) == Q(1,106471442)
        assert (width/2,width/16,width/32) == (Q(1,20636),Q(1,165088),Q(1,330176))
        assert width < Q(354253082797682393226303948598,10**32)
        summary["exact_minimum_margin"] = str(min(margins))
        refinement = _check_10318_refinement(width,frontier14)
        assert refinement["margin"] > min(margins)
        print(dumps(refinement,default=str,sort_keys=True))
    elif denominator == 10319:
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1156, 15)
        assert (totals["wing trace"], totals["moment"], totals["splits"]) == (257, 899, 1098)
        assert summary["minimum_positive_margin"] == "[5285127,5285128)/10^12"
        assert width-Q(1,10320) == Q(1,106492080)
        assert (width/2,width/16,width/32) == (Q(1,20638),Q(1,165104),Q(1,330208))
        summary["exact_minimum_margin"] = str(min(margins))
    elif denominator == 10320:
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1147, 15)
        assert totals == {
            "splits": 1089, "wing trace": 257, "moment": 890,
            "separate moment": 871, "joint moment": 18, "split moment": 1,
            "split-only at current iterate": 1, "mixed spectral strengthened iterates": 2817,
            "contraction strengthened iterates": 2866, "coupled wing improvements": 2308,
            "coupled both improvements": 3673, "symmetric metric strengthened responses": 17874,
            "hybrid strengthened responses": 4989, "wing complement strengthened responses": 5124,
        }
        assert summary["minimum_positive_margin"] == "[1826753,1826754)/10^12"
        assert width-Q(1,10321) == Q(1,106512720)
        assert (width/2,width/16,width/32) == (Q(1,20640),Q(1,165120),Q(1,330240))
        summary["exact_minimum_margin"] = str(min(margins))
        summary["gram_strict_response_improvements"] = 0
        refinement = _check_10320_refinement(width,frontier14)
        assert all(Q(child["margin"]) > min(margins) for child in refinement["children"])
        print(dumps(refinement,sort_keys=True))
    elif mode == "gram":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1136, 15)
        assert (totals["wing trace"], totals["moment"], totals["splits"]) == (257, 879, 1078)
        assert totals["Gram strengthened responses"] == 0
        assert summary["minimum_positive_margin"] == "[660334,660335)/10^12"
        assert width-Q(1, 10322) == Q(1, 106533362)
        assert (width/2, width/16, width/32) == (Q(1, 20642), Q(1, 165136), Q(1, 330272))
        summary["exact_minimum_margin"] = str(min(margins))
        summary["gram_strict_response_improvements"] = totals["Gram strengthened responses"]
    elif mode == "physical":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1125, 15)
        assert (totals["wing trace"], totals["moment"], totals["splits"]) == (255, 870, 1067)
        assert totals["wing complement strengthened responses"] == 5051
        assert summary["minimum_positive_margin"] == "[338512,338513)/10^12"
        assert width-Q(1, 10323) == Q(1, 106554006)
        assert (width/2, width/16, width/32) == (Q(1, 20644), Q(1, 165152), Q(1, 330304))
        summary["exact_minimum_margin"] = str(min(margins))
    elif mode == "coupled":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1117, 15)
        assert totals == {
            "splits": 1059, "wing trace": 255, "moment": 862,
            "separate moment": 844, "joint moment": 18,
            "mixed spectral strengthened iterates": 2626, "contraction strengthened iterates": 2680,
            "symmetric metric strengthened responses": 17190, "hybrid strengthened responses": 4866,
            "coupled wing improvements": 2128, "coupled both improvements": 3657,
        }
        assert summary["minimum_positive_margin"] == "[467827,467828)/10^12"
        assert width-Q(1, 10324) == Q(1, 106574652)
        assert (width/2, width/16, width/32) == (Q(1, 20646), Q(1, 165168), Q(1, 330336))
        summary["exact_minimum_margin"] = str(min(margins))
    elif mode == "projection":
        budgets = [row["trace_budget"] for row in rows]
        improvements = sum(Q(trace["used"]) < Q(trace["inherited"]) for trace in budgets)
        summary["strict_trace_improvement_strips"] = improvements
        assert improvements == 57
        representative = rows[strips.index((Q(485, 4), Q(243, 2)))]["trace_budget"]
        assert Q(representative["inherited"]) == Q(12491501283489, 10**12)
        assert Q(representative["used"]) == Q(representative["new"]) == Q(12490012035237, 10**12)
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1281, 17)
        assert totals == {
            "splits": 1223, "wing trace": 270, "moment": 1011,
            "separate moment": 980, "joint moment": 21, "split moment": 10,
            "split-only at current iterate": 10, "mixed spectral strengthened iterates": 3625,
            "contraction strengthened iterates": 3626, "symmetric metric strengthened responses": 20050,
        }
        assert summary["minimum_positive_margin"] == "[1386408,1386409)/10^12"
        assert width-Q(1, 10325) == Q(1, 106595300)
        assert (width/2, width/16, width/32) == (Q(1, 20648), Q(1, 165184), Q(1, 330368))
    elif mode == "hybrid":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1101, 15)
        assert totals == {
            "splits": 1043, "wing trace": 255, "moment": 846,
            "separate moment": 822, "joint moment": 23, "split moment": 1,
            "split-only at current iterate": 1, "mixed spectral strengthened iterates": 2522,
            "contraction strengthened iterates": 2577, "symmetric metric strengthened responses": 16434,
            "hybrid strengthened responses": 4749,
        }
        assert summary["minimum_positive_margin"] == "[1620440,1620441)/10^12"
        assert width-Q(1, 10326) == Q(1, 106615950)
        assert (width/2, width/16, width/32) == (Q(1, 20650), Q(1, 165200), Q(1, 330400))
    elif mode == "symmetric":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 1242, 16)
        assert totals == {
            "splits": 1184, "wing trace": 270, "moment": 972,
            "separate moment": 931, "joint moment": 34, "split moment": 7,
            "split-only at current iterate": 7, "mixed spectral strengthened iterates": 3350,
            "contraction strengthened iterates": 3378, "symmetric metric strengthened responses": 19016,
        }
        assert summary["minimum_positive_margin"] == "[34127,34128)/10^12"
        assert width-Q(1, 10327) == Q(1, 106636602)
        assert (width/16, width/32) == (Q(1, 165216), Q(1, 330432))
    elif mode == "contraction":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (61, 2243, 23)
        assert totals == {
            "splits": 2182, "wing trace": 280, "moment": 1963,
            "separate moment": 1712, "joint moment": 129, "split moment": 122,
            "split-only at current iterate": 122, "mixed spectral strengthened iterates": 10092,
            "contraction strengthened iterates": 9353,
        }
        assert summary["minimum_positive_margin"] == "[181243,181244)/10^12"
        assert width-Q(1, 10328) == Q(1, 106657256)
        assert (width/16, width/32) == (Q(1, 165232), Q(1, 330464))
    elif mode == "mixed":
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 2024, 25)
        assert totals == {
            "splits": 1966, "wing trace": 268, "moment": 1756,
            "separate moment": 1459, "joint moment": 155, "split moment": 142,
            "split-only at current iterate": 142, "mixed spectral strengthened iterates": 5884,
        }
        assert summary["minimum_positive_margin"] == "[63251,63252)/10^12"
        assert width-Q(1, 10329) == Q(1, 106677912)
        assert (width/16, width/32) == (Q(1, 165248), Q(1, 330496))
    else:
        assert (summary["strips"], summary["leaves"], summary["depth"]) == (58, 2307, 29)
        assert totals == {"splits": 2249, "wing trace": 268, "moment": 2039,
                          "separate moment": 1552, "joint moment": 487}
        assert summary["minimum_positive_margin"] == "[7047,7048)/10^12"
        assert width-Q(1, 10332) == Q(1, 35573076)
        assert (width/16, width/32) == (Q(1, 165264), Q(1, 330528))
    print(dumps(summary, sort_keys=True))
    print(f"PASS m_* > {width} for the fixed traded mask.")
    print("Normalized POVM half-widths excluded", width/16, width/32)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    if argv[1:] == ["--ppt-10289"]:
        replay = run_path(str(Path(__file__).with_name("flat-product-ppt-10289-cover.py")))
        replay["check_cover"](globals())
        raise SystemExit(0)
    if argv[1:] == ["--ppt-10290"]:
        replay = run_path(str(Path(__file__).with_name("flat-product-ppt-10290-cover.py")))
        replay["check_cover"](globals())
        raise SystemExit(0)
    if argv[1:] in (["--ppt-10300"], ["--ppt-10307"], ["--ppt-10308"], ["--ppt-10309"], ["--ppt-10310"], ["--ppt-10311"], ["--ppt-10312"], ["--ppt-10313"], ["--ppt-10314"], ["--ppt-10315"], ["--ppt-10316"], ["--ppt-10317"], ["--ppt-10318"], ["--ppt-10319"], ["--ppt-10320"], ["--ppt-10321"], ["--ppt-10322"], ["--ppt-10323"], ["--ppt-10324"], ["--ppt-10325"],
                    ["--ppt-10326"], ["--ppt-10327"], ["--ppt-10328"], ["--ppt-10329"]):
        denominator = int(argv[1].removeprefix("--ppt-"))
        traded = check_traded_masked_threshold()
        check_common_trace_traded_width(traded, denominator)
        check_radial_traded_upper(*check_r114_traded_upper(traded, check_r110_traded_upper(traded)))
        raise SystemExit(0)
    if argv[1:] == ["--ppt-10420"]:
        check_bob_frame_traded_width(check_traded_masked_threshold())
        raise SystemExit(0)
    if argv[1:] == ["--ppt-active-port"]:
        traded = check_traded_masked_threshold()
        check_r114_traded_upper(traded, check_r110_traded_upper(traded))
        raise SystemExit(0)
    if argv[1:] == ["--ppt-r139-upper"]:
        traded = check_traded_masked_threshold(mask_only=True)
        check_improved_radial_traded_upper(
            traded, *check_r114_traded_upper(traded, check_r110_traded_upper(traded)))
        raise SystemExit(0)
    if argv[1:] == ["--ppt-radial-upper"]:
        traded = check_traded_masked_threshold()
        check_radial_traded_upper(*check_r114_traded_upper(traded, check_r110_traded_upper(traded)))
        raise SystemExit(0)
    settings = check_schedule()
    check_sharp_energy_fixture(settings)
    check_four_port_frame()
    check_weighted_dual()
    check_threshold(check_direct_box(check_schmidt_certificate()))
    check_masked_fixture(check_masked_threshold(), settings)
    traded = check_traded_masked_threshold()
    check_sharp_traded_energies(traded, settings)
    previous_square = check_critical_traded_width(traded)

    assert check_joint_purity_bound(34150, Q(0), Q(43, 1000)) == Q(10435089, 125000000000) > 0
    assert check_joint_purity_bound(50820, Q(7, 125), Q(7, 100)) == Q(248175381, 31250000000) > 0
    print("Joint even and odd bounds certify raw purity below 49 at width 1/34150.")
    check_refined_traded_width()
    check_quadratic_traded_width()
    check_conditioned_traded_width()
    check_discounted_traded_width()
    check_sharpened_traded_width()
    anchor, anchor_width = check_refined_traded_upper(traded, previous_square)
    check_tighter_traded_upper(traded, anchor, anchor_width)
    check_shifted_traded_width()
    slope = check_weighted_shifted_traded_width()
    check_joint_traded_trace_width(traded, slope, previous_square)
    check_feedback_traded_trace_width(traded, slope, previous_square)
    check_mixed_traded_width(traded)
    r110 = check_r110_traded_upper(traded)
    check_bob_frame_traded_width(traded)
    centered, width = check_r114_traded_upper(traded, r110)
    check_radial_traded_upper(centered, width)
    check_improved_radial_traded_upper(traded, centered, width)
