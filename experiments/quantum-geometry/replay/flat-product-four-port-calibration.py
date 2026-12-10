"""Exact checks of real projective outcome and purity certificates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product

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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    settings = check_schedule()
    check_sharp_energy_fixture(settings)
    check_four_port_frame()
    check_weighted_dual()
    check_threshold(check_direct_box(check_schmidt_certificate()))
