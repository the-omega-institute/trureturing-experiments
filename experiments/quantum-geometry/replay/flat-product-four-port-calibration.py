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


def check_threshold():
    root_lower = Q(168522995463527, 10**13)
    root_upper = Q(168522995463528, 10**13)
    assert root_lower**2 < 284 < root_upper**2
    denominator = 4290
    centered_cutoff = Q(381, 16)
    upper = 25 + centered_cutoff * (1 + root_upper / denominator)**2 + Q(400, denominator**2)
    assert upper < 49
    preceding = denominator - 1
    lower = 25 + centered_cutoff * (1 + root_lower / preceding)**2 + Q(400, preceding**2)
    assert lower > 49
    assert 25 * denominator == 107250
    print("The four-port purity certificate holds at probability error 1/107250.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    settings = check_schedule()
    check_sharp_energy_fixture(settings)
    check_four_port_frame()
    check_threshold()
