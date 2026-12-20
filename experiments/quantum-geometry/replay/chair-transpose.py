"""Exact replay of the Chapter 38 chair constraints and readouts."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations, product


def check(name, actual, expected):
    if actual != expected:
        raise AssertionError(f"{name}: got {actual}, expected {expected}")


def bit(n, k):
    return (n >> k) & 1


def placement():
    """Build each chair in its local frame before assigning matrix indices."""
    cells = {}
    for chair, slot in product(range(8), range(7)):
        if chair == 7:
            point = tuple(1 + bit(slot, k) for k in range(3))
        else:
            point = tuple(3 - bit(slot, k) if bit(chair, k) else bit(slot, k)
                          for k in range(3))
        cells[point] = chair, slot
    check("chair cover", set(cells), set(product(range(4), repeat=3))
          - set(product((2, 3), repeat=3)))
    return cells


def transpose(cells, code):
    # code[k][x] is the Morton digit 2*g+p at geometric coordinate x.
    slots = {}
    for point in product(range(4), repeat=3):
        digits = [axis[x] for axis, x in zip(code, point)]
        g, p = (sum(bit(d, b) << k for k, d in enumerate(digits)) for b in (1, 0))
        check("removed corner", point not in cells, g == p)
        slots[g, p] = cells.get(point)
    check("matrix units", len(slots), 64)
    swap = {slot: slots[p, g] for (g, p), slot in slots.items() if g != p}
    check("fixed-point-free involution",
          all(t != u and swap[t] == u for u, t in swap.items()), True)
    pairs = Counter((c, d) for (c, _), (d, _) in swap.items())
    expected = {(c, c): 6 for c in range(7)}
    for c in range(7):
        expected[c, 7] = expected[7, c] = 1
    check("transpose counts", pairs, expected)
    return swap


def kernel(swap, sign):
    """Find free components of L = +/- T L T, with L eight copies of B."""
    graph = defaultdict(set)
    for c, i, j in product(range(8), range(7), range(7)):
        d, u = swap[c, i]
        e, v = swap[c, j]
        # An entry between different chairs is structurally zero.
        other = (u, v) if d == e else None
        graph[i, j].add(other)
        graph[other].add((i, j))
    unseen = set(graph)
    basis = []
    while unseen:
        root = unseen.pop()
        values = {root: 1}
        pending = [root]
        consistent = True
        while pending:
            node = pending.pop()
            for neighbor in graph[node]:
                target = sign * values[node]
                if neighbor in values:
                    if values[neighbor] != target:
                        consistent = False
                else:
                    unseen.remove(neighbor)
                    pending.append(neighbor)
                    values[neighbor] = target
        if consistent and None not in values:
            basis.append(values)
    return basis


def check_codes():
    cells = placement()
    axes = [p for p in permutations(range(4)) if set(p[2:]) == {0, 3}]
    ranks = Counter()
    for code in product(axes, repeat=3):
        swap = transpose(cells, code)
        real = kernel(swap, 1)
        imaginary = kernel(swap, -1)
        check("real basis", real, [{(i, i): 1 for i in range(7)}])
        check("imaginary basis", imaginary, [])
        ranks[49 - len(real), 49 - len(imaginary)] += 1
    check("rank histogram", ranks, {(48, 49): 64})
    print(f"rank histogram (real, imaginary): {dict(ranks)}")


def uniform_output(gram):
    # On the uniform pure input the output density matrix is gram / 8.
    rho = [[Q(gram(i, j), 8) for j in range(8)] for i in range(8)]
    purity = sum(rho[i][j] * rho[j][i] for i, j in product(range(8), repeat=2))
    return rho, purity


def readouts(name, gram, expected):
    rho, purity = uniform_output(gram)
    flips = [sum(rho[i][i ^ s] for i in range(8)) for s in range(8)]
    check("trace", flips[0], 1)
    gap = purity - sum(x*x for x in flips) / 8
    check(name, (purity, flips[1:], gap), expected)
    print(name, f"purity={purity} gap={gap} flips:", *flips[1:])


def check_channels():
    def uniform(c):
        return lambda i, j: c + (1 - c) * (i == j)

    def high_bit(i, j):
        return Q(7, 9) + Q(2, 9) * (-1)**(bit(i, 2) + bit(j, 2))

    def marked(i, j):
        return (-1)**((i == 0) + (j == 0))

    half = uniform(Q(1, 2))
    readouts("half", half, (Q(11, 32), [Q(1, 2)] * 7, 0))
    readouts("marked", marked, (1, [Q(1, 2)] * 7, Q(21, 32)))
    readouts("uniform", uniform(Q(7, 9)), (Q(53, 81), [Q(7, 9)] * 7, 0))
    readouts("high bit", high_bit, (Q(53, 81), [1] * 3 + [Q(5, 9)] * 4, 0))

    # A rank-one remainder certifies C >= p I. Its null vector certifies
    # that increasing p makes the remainder indefinite.
    for gram, p, vector in ((half, Q(1, 2), [1] * 8),
                            (marked, 0, [-1] + [1] * 7)):
        for i, j in product(range(8), repeat=2):
            remainder = gram(i, j) - p * (i == j)
            check("rank-one remainder", remainder, (1 - p) * vector[i] * vector[j])
        check("null vector e1 - e2", vector[1], vector[2])
        print(f"record bound p={p}, rank(C-pI)=1")


def walsh_basis():
    walsh = [[(-1)**((i & j).bit_count()) for i in range(8)] for j in range(8)]
    for i, j in product(range(8), repeat=2):
        check("Walsh basis", sum(a*b for a, b in zip(walsh[i], walsh[j])), 8 * (i == j))
    return walsh


def check_sharp_bound(walsh):
    signs = [1] * 4 + [-1] * 4
    for k in range(6):
        t = Q(k, 70)

        def gram(i, j):
            return Q(1) if i == j else Q(1, 2) - t * signs[i] * signs[j]

        rho, purity = uniform_output(gram)
        returned = sum(map(sum, rho)) / 8
        deviation = Q(8, 7) * (purity - returned) + Q(1, 4)
        direct = sum((gram(i, j) - Q(1, 2))**2
                     for i, j in product(range(8), repeat=2) if i != j) / 56
        check("two observables", deviation, direct)
        check("squared deviation", deviation, t*t)

        spectrum = []
        for vector in walsh:
            image = [sum(gram(i, j) * vector[j] for j in range(8)) for i in range(8)]
            # Each vector starts with 1, so its image starts with its eigenvalue.
            check("Walsh eigenvector", image, [image[0] * x for x in vector])
            spectrum.append(image[0])
        p = min(spectrum)
        check("record probability", p, Q(5-k, 10))
        check("sharp bound", (Q(1, 2) - p)**2, 49 * deviation)
        print(f"t={t} purity={purity} return={returned} D={deviation} p={p}")


def seventh_interval(walsh, six):
    # For each nontrivial character, 4*w_m = -sum_s chi_m(s)*r_s >= 0.
    lower, upper = [], []
    for chi in walsh[1:]:
        known = sum(chi[s] * six[s-1] for s in range(1, 7))
        if chi[7] == -1:
            lower.append(known)
        else:
            upper.append(-known)
    lo, hi = max(lower), min(upper)
    return (lo, hi) if lo <= hi else None


def phase_rates(weights):
    return [sum(w for m, w in enumerate(weights, 1) if (m & s).bit_count() % 2)
            for s in range(1, 8)]


def check_rate_inverse(walsh):
    interval = seventh_interval(walsh, [1]*6)
    check("symmetric inputs", interval, (0, 2))
    check("one phase jump", seventh_interval(walsh, [1, 0, 1, 0, 1, 0]), (1, 1))
    check("broken triangle", seventh_interval(walsh, [1, 0, 0, 0, 0, 0]), None)
    for weights in product((0, 1), repeat=7):
        rates = phase_rates(weights)
        lo, hi = seventh_interval(walsh, rates[:6])
        check("known seventh rate", lo <= rates[6] <= hi, True)
        for r7 in {lo, hi, rates[6]}:
            completed = rates[:6] + [r7]
            recovered = [Q(-sum(a*b for a, b in zip(chi[1:], completed)), 4)
                         for chi in walsh[1:]]
            check("nonnegative generator", min(recovered) >= 0, True)
            if r7 == rates[6]:
                check("recovered weights", tuple(recovered), weights)
            check("endpoint reconstruction", phase_rates(recovered), completed)
    print(f"six unit rates give {interval[0]} <= r7 <= {interval[1]}")


def output_spectrum(walsh, x, r7):
    # x = exp(-t). Difference classes 1 through 6 have rate 1.
    factors = [Q(1)] + [x]*6 + [x**r7]
    rho, purity = uniform_output(lambda i, j: factors[i ^ j])
    probabilities = []
    for chi in walsh:
        image = [sum(a*b for a, b in zip(row, chi)) for row in rho]
        check("output eigenvector", image, [image[0]*v for v in chi])
        probabilities.append(image[0])
    check("normalization", sum(probabilities), 1)
    return rho, purity, probabilities


def check_holdout(walsh):
    x = Q(1, 2)
    for r7, expected in enumerate((Q(7, 16), Q(11, 32), Q(41, 128))):
        rho, purity, probabilities = output_spectrum(walsh, x, r7)
        check("phase mixture", min(probabilities) >= 0, True)
        check("purity", purity, expected)
        check("return", probabilities[0], sum(map(sum, rho)) / 8)
        flips = [sum(rho[i][i ^ s] for i in range(8)) for s in range(1, 8)]
        check("X flips", flips, [x]*6 + [x**r7])
        for mask in (1, 2, 4):
            kept = [i for i in range(8) if i & mask == 0]
            for i, j in product(kept, repeat=2):
                check("two-site marginal", rho[i][j] + rho[i | mask][j | mask],
                      Q(1, 4) if i == j else Q(1, 8))
        print(f"r7={r7} XXX={flips[-1]} purity={purity} return={probabilities[0]}")
    for x, minimum in ((Q(1, 2), Q(1, 64)), (Q(3, 4), Q(-5, 512))):
        _, purity, spectrum = output_spectrum(walsh, x, 3)
        check("outside the generator cone", min(spectrum), minimum)
        if x == Q(1, 2):
            check("covariant purity", purity, Q(161, 512))
        print(f"r7=3 exp(-t)={x} minimum eigenvalue={min(spectrum)}")


def check_covariance_control():
    # The quadratic sign is negative exactly on addresses of weight 2 or 3.
    signs = [1 if i.bit_count() < 2 else -1 for i in range(8)]

    def gram(i, j):
        if i == j:
            return 1
        return Q(7, 8) * (Q(4, 7) + Q(3, 7)*signs[i]*signs[j])

    check("translation by 2", (gram(0, 1), gram(2, 3)), (Q(7, 8), Q(1, 8)))
    readouts("noncovariant", gram,
             (Q(215, 512), [Q(1, 2)]*6 + [Q(1, 8)], Q(27, 256)))


if __name__ == "__main__":
    check_codes()
    check_channels()
    basis = walsh_basis()
    check_sharp_bound(basis)
    check_rate_inverse(basis)
    check_holdout(basis)
    check_covariance_control()
