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


def check_sharp_bound():
    signs = [1] * 4 + [-1] * 4
    walsh = [[(-1)**((i & j).bit_count()) for i in range(8)] for j in range(8)]
    for i, j in product(range(8), repeat=2):
        check("Walsh basis", sum(a*b for a, b in zip(walsh[i], walsh[j])), 8 * (i == j))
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


if __name__ == "__main__":
    check_codes()
    check_channels()
    check_sharp_bound()
