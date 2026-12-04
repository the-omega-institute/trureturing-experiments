"""Check normalized derivative indices by rational congruence on Sym(8)."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement


def inertia(matrix):
    counts = [0, 0, 0]  # positive, zero, negative
    while matrix:
        n = len(matrix)
        pivot = next((i for i in range(n) if matrix[i][i]), None)
        if pivot is not None:
            keep = [i for i in range(n) if i != pivot]
            counts[0 if matrix[pivot][pivot] > 0 else 2] += 1
            matrix = [[matrix[i][j] - matrix[i][pivot]*matrix[pivot][j]/matrix[pivot][pivot]
                       for j in keep] for i in keep]
            continue
        pair = next(((i, j) for i, j in combinations(range(n), 2) if matrix[i][j]), None)
        if pair is None:
            counts[1] += n
            break
        x, y = pair
        keep = [i for i in range(n) if i not in pair]
        counts[0] += 1
        counts[2] += 1
        matrix = [[matrix[i][j] - (matrix[i][x]*matrix[y][j] + matrix[i][y]*matrix[x][j])/matrix[x][y]
                   for j in keep] for i in keep]
    return counts


def full_indices(sigma, c, tau):
    coordinates = list(combinations_with_replacement(range(8), 2))
    matrix = []
    for i, j in coordinates:
        row = []
        for a, b in coordinates:
            # <Eij, (sigma Eab + Eab sigma)/tau - D_c^{-1} Eab>
            jordan = sigma[i][a]*(j == b) + sigma[b][j]*(i == a)
            if a != b:
                jordan += sigma[i][b]*(j == a) + sigma[a][j]*(i == b)
            inverse = Q(1) if a == b else 1/c
            row.append((1 + (i != j))*(jordan/tau - inverse*((a, b) == (i, j))))
        matrix.append(row)
    assert matrix == list(map(list, zip(*matrix)))
    counts = inertia(matrix)
    counts[0] -= 1  # remove the radial multiplier 2
    return tuple(counts)


def check_example(name, c, blocks, singletons=0):
    # Work in units of tau. A block is a connected projector and a root ratio.
    raw = [[Q(0) for _ in range(8)] for _ in range(8)]
    spectra = []
    offset = unstable = neutral = 0
    for projection, t in blocks:
        m = len(projection)
        k = sum(projection[i][i] for i in range(m))
        assert int(k) == k and all(projection[i][i] == k/m for i in range(m))
        assert projection == [[sum(projection[i][j]*projection[j][l] for j in range(m))
                               for l in range(m)] for i in range(m)]
        connected = {0}
        for _ in range(m):
            connected |= {i for i in range(m) if any(projection[i][j] for j in connected)}
        assert len(connected) == m
        k = int(k)
        low = 1/(c*(1+t))
        high = t*low
        for i in range(m):
            for j in range(m):
                raw[i+offset][j+offset] = (high-low)*projection[i][j] + low*(i == j)
        r = 2*(1-c)*raw[offset][offset]
        unstable += k*(k+1)//2 + m-1 + (r > 1)
        neutral += k*(m-k) - (m-1) + (r == 1)
        spectra.append([high]*k + [low]*(m-k))
        offset += m
    for _ in range(singletons):
        raw[offset][offset] = Q(1)
        spectra.append([Q(1)])
        unstable += 1
        offset += 1
    spectra.extend([[Q(0)] for _ in range(8-offset)])
    for first, second in combinations(spectra, 2):
        for a in first:
            for b in second:
                unstable += c*(a+b) > 1
                neutral += c*(a+b) == 1
    tau = 1/sum(raw[i][i] for i in range(8))
    sigma = [[x*tau for x in row] for row in raw]
    assert sum(x*x for row in sigma for x in row) == tau
    for i in range(8):
        for j in range(8):
            squared = sum(sigma[i][s]*sigma[s][j] for s in range(8))
            assert sigma[i][j]*tau == squared*(1 if i == j else c)
    expected = (unstable-1, neutral, 36-unstable-neutral)
    assert full_indices(sigma, c, tau) == expected
    print(f"{name}: normalized inertia {expected}")


def check_inertia():
    rank_one = [[Q(1, 5)]*5 for _ in range(5)]
    for t, c in [(Q(3, 2), Q(5, 11)), (Q(8, 3), Q(5, 11)), (Q(2), Q(4, 9))]:
        check_example(f"rank-one t={t}", c, [(rank_one, t)])
    # The off-diagonal 2x2 block is one half of a rational orthogonal matrix.
    signed = [[Q(i == j, 2) for j in range(4)] for i in range(4)]
    for i, j, value in [(0, 2, 3), (0, 3, 4), (1, 2, 4), (1, 3, -3)]:
        signed[i][j] = signed[j][i] = Q(value, 10)
    block = (signed, Q(3))
    check_example("signed rank-two plus flat and empty slots", Q(5, 8), [block], singletons=2)
    check_example("two signed rank-two components", Q(5, 8), [block, block])
