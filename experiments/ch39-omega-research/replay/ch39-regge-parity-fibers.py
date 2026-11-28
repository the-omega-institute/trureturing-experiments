"""Reproduce the independent edge selection and interpolation constants."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product


def selected(u, v):
    delta = [(b-a) % 4 for a, b in zip(u, v)]
    return all(d in (0, 1) for d in delta) and sum(delta) == 3 and sum(u) % 2 == 0


def verify_lattice():
    chosen = Counter()
    edges = set()
    for origin in product(range(4), repeat=4):
        for perm in permutations(range(4)):
            path = [origin]
            for axis in perm:
                nxt = list(path[-1])
                nxt[axis] = (nxt[axis] + 1) % 4
                path.append(tuple(nxt))
            picked = []
            for u, v in combinations(path, 2):
                edge = tuple(sorted((u, v)))
                edges.add(edge)
                if selected(u, v):
                    picked.append(edge)
            assert len(picked) == 1
            chosen.update(picked)
    assert len(edges) == 3840
    assert len(chosen) == 512 and set(chosen.values()) == {12}


def verify_constants():
    assert F(49, 32)**4 > F(16, 3)
    assert F(3, 16)*F(1, 3)*64/24 == F(1, 6)
    assert 2*F(45, 32)**2 < 4
    ratio = (1+F(4, 4096**2))**1920
    tv = F(115, 10**6)
    assert ratio < F(1000458, 10**6)
    assert ratio < ((1+tv)/(1-tv))**2


if __name__ == "__main__":
    verify_lattice()
    verify_constants()
    print("512 of 3840 edges cover all 6144 simplices once; each has 12 incidences.")
    print("At 4096 subdivisions the normalizer ratio is below 1.000458; TV below 0.000115.")
