"""Exact Berry transport and coherent difference-clock readout on the 19-site shell."""
from collections import Counter
from itertools import permutations, product
from math import gcd, prod
import json

R = 867
POLE = (17, 17, 17)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def det(x, y, z):
    return sum(x[i] * (y[(i+1) % 3] * z[(i+2) % 3] -
                       y[(i+2) % 3] * z[(i+1) % 3]) for i in range(3))


def primitive(u, v):
    divisor = gcd(u, v)
    return u // divisor, v // divisor


def multiply(left, right):
    u, v = left
    a, b = right
    return primitive(u*a - 3*v*b, u*b + v*a)


def norm(pair):
    a, b = pair
    return a*a + 3*b*b


def valuation(value, prime):
    exponent = 0
    while value % prime == 0:
        exponent += 1
        value //= prime
    return exponent


def build():
    first = sorted(set(permutations((1, 5, 29)))) + sorted(set(permutations((13, 13, 23))))
    sites = first + sorted(x for x in product(range(30), repeat=3) if dot(x, x) == R and x not in first)
    edges = {}
    norm_table = Counter()
    for i, x in enumerate(sites):
        for j, y in enumerate(sites[:i]):
            length = 2*(R-dot(x, y))
            if length > 804:
                continue
            # Original ascending address j -> i. sqrt(867) = 17 sqrt(3).
            u = R*(R + dot(POLE, y) + dot(y, x) + dot(x, POLE))
            v = -17*det(POLE, y, x)
            if length == 200:
                u, v = -u, -v
            assert norm((u, v)) == 2*R*(R+dot(POLE, y))*(R+dot(x, y))*(R+dot(POLE, x))
            a, b = int(length == 724), int(length == 804)
            q = primitive(u, v)
            edges[j, i] = a, b, q
            edges[i, j] = -a, -b, (q[0], -q[1])
            parity = valuation(norm(q), 37) % 2
            assert parity == b
            norm_table[length, parity] += 1
    return sites, edges, norm_table


def transport(path, edges):
    a = b = 0
    phase = (1, 0)
    for i, j in zip(path, path[1:]):
        x, y, q = edges[i, j]
        a, b, phase = a+x, b+y, multiply(phase, q)
    return (a, b), phase


def certificate():
    sites, edges, counts = build()
    assert len(sites) == 19 and len(edges) == 270
    # Saturating |a|+|b| <= length forces each step to be +724 or -804.
    walks = [(i,) for i in range(len(sites))]
    for _ in range(4):
        walks = [walk+(v,) for walk in walks for v in range(len(sites))
                 if (walk[-1], v) in edges and edges[walk[-1], v][:2] in ((1, 0), (0, -1))]
    candidates = [walk for walk in walks if walk[0] == walk[-1] and transport(walk, edges)[0] == (2, -2)]
    assert len(candidates) == 12 and all(transport(w, edges)[1] == (1, 0) for w in candidates)
    square = (0, 7, 2, 8, 0)
    assert square in candidates
    mesh = [(0, 7, 2, 0), (0, 2, 8, 0)]
    legs = [transport(w, edges) for w in mesh]
    assert legs == [((1, -1), (816, 23)), ((1, -1), (816, -23))]
    assert prod(norm(q) for _, q in legs) == norm((816, 23))**2
    return dict(vertices=len(sites), undirected_edges=len(edges)//2,
                squared_chord_and_parity_of_37_in_norm=[dict(chord=d, parity=e, edges=n)
                    for (d, e), n in sorted(counts.items())],
                shortest_pure_doubled_difference=4, walks=candidates,
                square_walk=square, square_coordinates=[sites[i] for i in square],
                triangle_walks=mesh, primitive_triangle_numerators=[q for _, q in legs],
                common_triangle_norm=norm(legs[0][1]))


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
