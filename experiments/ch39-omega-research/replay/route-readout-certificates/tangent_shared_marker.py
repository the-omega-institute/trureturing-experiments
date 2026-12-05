"""Read a transported edge half-turn and a co-moving third-axis marker."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod


def cube_frames():
    for p in permutations(range(3)):
        parity = (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k+1:])
        for signs in product((-1, 1), repeat=3):
            if prod(signs) == parity:
                yield tuple(tuple(signs[i] if p[i] == j else 0 for j in range(3))
                            for i in range(3))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def transport(u, a):
    return multiply(multiply(tuple(zip(*u)), a), u)


def score(a, b):
    return sum(x*y for aa, bb in zip(a, b) for x, y in zip(aa, bb))


def edge(i, j, sign):
    return tuple(tuple(sign if (x, y) in ((i, j), (j, i))
                       else -int(x == y and x not in (i, j)) for y in range(3))
                 for x in range(3))


def paired_law(path, slips, alpha):
    marker = ((0, 0, 1), (1, 0, 0), (0, 1, 0))
    distribution = Counter()
    for u, pu in slips.items():
        transported_path = transport(u, path)
        distribution[transport(u, marker), transported_path] += alpha*pu
        for v, pv in slips.items():
            distribution[transport(v, marker), transported_path] += (1-alpha)*pu*pv
    return distribution


def run():
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    quarters = [u for u in cube_frames() if sum(u[i][i] for i in range(3)) == 1]
    assert len(quarters) == 6
    for f in (Fraction(-1, 2), Fraction(-2, 3), Fraction(1, 5), Fraction(1)):
        slips = {identity: (1+f)/2, **{u: (1-f)/12 for u in quarters}}
        b = (1+2*f)/3
        for i, j in ((0, 1), (1, 2), (2, 0)):
            for alpha in (Fraction(0), Fraction(1, 7), Fraction(1)):
                pos, neg = [paired_law(edge(i, j, sign), slips, alpha)
                            for sign in (1, -1)]
                for law, sign in ((pos, 1), (neg, -1)):
                    assert sum(law.values()) == 1
                    assert all(score(*pair) in (-1, 1) for pair in law)
                    mean = sum(score(*pair)*p for pair, p in law.items())
                    assert mean == sign*(alpha + (1-alpha)*b*b)
                if f == Fraction(-1, 2):
                    tv = sum(abs(pos[p]-neg[p]) for p in pos.keys() | neg.keys())/2
                    assert tv == alpha
                    if alpha == 0:
                        # Taking the path marginal ignores the simultaneously read marker.
                        mass = Counter()
                        for (_, path), value in pos.items():
                            mass[path] += value
                        assert sorted(mass.values()) == [Fraction(1,8)]*4+[Fraction(1,4)]*2
    print('All three unordered pairs: singular TV=alpha and general-delay score verified.')


if __name__ == '__main__':
    run()
