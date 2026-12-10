"""Exact checks of real projective outcome and purity certificates."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from json import loads
from math import isqrt
from pathlib import Path
from runpy import run_path

D = 5
N = D * D
CELLS = tuple(product(range(D), repeat=2))
PAIRS = tuple(combinations(range(D), 2))
SIGNS = (-1, 1)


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


def check_traded_masked_threshold():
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


def joint_purity_margin(width_denominator, gap, first_tail, weight, tail):
    def upper_root(value):
        grid = 10**12
        result = Q(isqrt(value.numerator*grid**2 // value.denominator) + 1, grid)
        assert (result - Q(1, grid))**2 <= value < result**2
        return result

    width = Q(25, width_denominator)
    even_energy = 123*width**2
    odd_cap = 1 + Q(824633, 100000)*width
    deficit = 24 - (24 - even_energy - gap)/odd_cap**2
    tail_ratio = Q(9, 50)
    assert 0 < deficit < 2*tail_ratio*(1-tail_ratio) < Q(2, 5)
    diagonal_cap = upper_root(Q(24, 25)*even_energy)

    for previous, slope, proposed in (
        (tail_ratio*odd_cap, Q(9, 5), first_tail),
        (first_tail, weight, tail),
    ):
        assert slope > 1 - diagonal_cap and 0 < proposed < previous < slope/2
        assert odd_cap**2*(1-deficit) - previous**2 >= (slope-1+diagonal_cap)**2
        slack = slope*proposed - proposed**2 - gap - 2*even_energy
        assert slack > 0 and slack**2 > even_energy*(24*slope**2+Q(96, 25))

    selected_cap = upper_root(Q(126, 25)*even_energy)
    assert selected_cap < 7
    delta = 1 - (6-2*selected_cap-Q(32, 25)*even_energy-tail**2-gap)/(6*odd_cap**2)
    total = deficit + (tail/odd_cap)**2
    assert 0 < delta <= Q(1, 40) and 6*delta <= total <= Q(3, 10)
    first, second = 1-delta, 1-total+5*delta
    w = 1+total/2-5*delta
    h = 4*first*second+w*w-8*delta*(first+second)
    j = 4*w+16*delta
    assert min(first, second, w, h, j) > 0 and 4*first*second > w*w
    return h*h-j*j*first*second


def check_critical_traded_width(mask):
    folder = Path(__file__).parent
    data = loads((folder / "flat-product-four-port-traded-ray.json").read_text())
    denominator = data["denominator"]
    upper = data["upper_triangle"]
    assert denominator == 10**8 and list(map(len, upper)) == list(range(N, 0, -1))
    matrix = [[Q(upper[min(i, j)][abs(i-j)]) for j in range(N)] for i in range(N)]
    gamma = partial_transpose(matrix)
    even = [[(matrix[i][j]+gamma[i][j])/2 for j in range(N)] for i in range(N)]
    odd = [[(matrix[i][j]-gamma[i][j])/2 for j in range(N)] for i in range(N)]
    assert sum(even[i][i] for i in range(N)) == sum(odd[i][i] for i in range(N)) == 0
    assert sum(even[i][j]*odd[i][j] for i, j in product(range(N), repeat=2)) == 0
    even_energy = sum(x*x for row in even for x in row)
    odd_energy = sum(x*x for row in odd for x in row)
    assert (even_energy, odd_energy) == (8150550848913611, 231852803778964419)

    odd_scale = Q(4000163, 4000000)
    limit = Q(999953647, 1000000000)
    ray = [[even[i][j]+odd_scale*odd[i][j] for j in range(N)] for i in range(N)]
    ports = [(pair(a, s), pair(b, t)) for a, b, s, t in product(PAIRS, PAIRS, SIGNS, SIGNS)]
    widths = []
    for port in ports:
        u = 4*raw_outcome(matrix, *port)
        assert 4*raw_outcome(ray, *port) == u
        widths.append(abs(u) if port in mask else 2*abs(u))
    max_width = max(widths)
    assert len(widths) == 400 and max_width == 35427990

    endpoint = [[Q(i == j)+limit*ray[i][j]/denominator for j in range(N)] for i in range(N)]
    check_psd = run_path(str(folder / "flat-product-ppt-signed-orbits.py"))["check_psd"]
    for value in (endpoint, partial_transpose(endpoint)):
        assert all(value[i][j] == value[j][i] for i, j in product(range(N), repeat=2))
        assert sum(value[i][i] for i in range(N)) == N
        check_psd([[value[i][j]-Q(i == j, 10**10) for j in range(N)] for i in range(N)])

    energy = even_energy+odd_scale**2*odd_energy
    crossing_squared = 24*denominator**2/energy
    assert 0 < crossing_squared < limit**2 < 1
    assert limit*max_width/(100*denominator) == Q(3542634780637953, 10**18)
    upper_square = crossing_squared*(max_width/(100*denominator))**2
    assert upper_square == Q(48197471056899840000000000, 3840356016262273393205681648411)
    assert Q(3542634780421, 10**15)**2 < upper_square < Q(3542634780422, 10**15)**2

    assert joint_purity_margin(34110, Q(0), Q(43, 1000), Q(18401, 10000), Q(4177145, 10**8)) > 0
    assert joint_purity_margin(34109, Q(0), Q(43, 1000), Q(18401, 10000), Q(4177271, 10**8)) < 0
    print("PASS exact lower width 1/34110 and the 400-port PPT ray upper bracket.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    settings = check_schedule()
    check_sharp_energy_fixture(settings)
    check_four_port_frame()
    check_weighted_dual()
    check_threshold(check_direct_box(check_schmidt_certificate()))
    check_masked_fixture(check_masked_threshold(), settings)
    traded = check_traded_masked_threshold()
    check_sharp_traded_energies(traded, settings)
    check_critical_traded_width(traded)

    assert check_joint_purity_bound(34150, Q(0), Q(43, 1000)) == Q(10435089, 125000000000) > 0
    assert check_joint_purity_bound(50820, Q(7, 125), Q(7, 100)) == Q(248175381, 31250000000) > 0
    print("Joint even and odd bounds certify raw purity below 49 at width 1/34150.")
