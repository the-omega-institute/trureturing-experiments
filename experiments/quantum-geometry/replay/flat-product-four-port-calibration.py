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


def check_threshold():
    squared_coefficient = Q(2032, 9)
    centered_cutoff = Q(5951613, 250000)
    for denominator, succeeds in ((92611, True), (92610, False)):
        epsilon = Q(25, denominator)
        isolated_root = (24 - centered_cutoff - (centered_cutoff*squared_coefficient + 400)*epsilon**2) / (
            2*centered_cutoff*epsilon
        )
        assert isolated_root > 0
        assert (isolated_root**2 > squared_coefficient) == succeeds
    print("The four-port purity certificate holds at probability error 1/92611.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    settings = check_schedule()
    check_sharp_energy_fixture(settings)
    check_four_port_frame()
    check_weighted_dual()
    check_threshold()
