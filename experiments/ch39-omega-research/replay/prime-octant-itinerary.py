"""Finite exact examples for Quantum Geometry 30.6–30.9. Python standard library."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd


def determinant_sign(perm):
    inversions = sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
    return (-1)**inversions


def cube_directions(seed):
    orbit = set()
    rotations = 0
    for perm in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            if determinant_sign(perm)*signs[0]*signs[1]*signs[2]==1:
                rotations += 1
                orbit.add(tuple(signs[i]*seed[perm[i]] for i in range(3)))
    assert rotations==24
    return orbit


def square_overlap(u,v):
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    return Fraction(dot(u,v)**2,dot(u,u)*dot(v,v))


def check_octahedral_returns():
    """Delete one undirected edge per coordinate circle and count signed returns."""
    vertices = tuple(tuple(sign if coord == axis else 0 for coord in range(3))
                     for axis in range(3) for sign in (-1, 1))

    def cross(a, b):
        return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])

    @lru_cache(maxsize=None)
    def lift(state, axis):
        # Left multiplication by (1, axis) up to positive normalization.
        scalar, *v = state
        perpendicular = cross(axis, v)
        numerator = (scalar - sum(x*y for x, y in zip(axis, v)),
                     *(v[j] + scalar*axis[j] + perpendicular[j] for j in range(3)))
        divisor = gcd(*numerator)
        return tuple(x // divisor for x in numerator)

    circles = [[(a, b) for a in (2*i, 2*i+1) for b in (2*j, 2*j+1)]
               for i, j in combinations(range(3), 2)]
    turns = {(v, w): cross(vertices[v], vertices[w]) for v in range(6)
             for w in range(6) if v//2 != w//2}
    unit = (1, 0, 0, 0)
    negative = (-1, 0, 0, 0)
    signatures = Counter()
    for deleted in product(*circles):
        allowed = [[(w, axis) for (v, w), axis in turns.items()
                    if v == start and tuple(sorted((v, w))) not in deleted]
                   for start in range(6)]
        touched = {v for edge in deleted for v in edge}
        split_axes = sum(2*i in touched and 2*i+1 in touched for i in range(3))
        signatures[split_axes] += 1
        expected_routes = 2 if split_axes < 2 else 6
        for start in range(6):
            frontier = {(start, unit): 1}
            for steps in range(1, 7):
                following = Counter()
                for (v, state), count in frontier.items():
                    for w, axis in allowed[v]:
                        following[w, lift(state, axis)] += count
                returns = following[start, negative]
                expected = expected_routes if steps == 6 else 0
                assert returns == expected, (deleted, start, steps, returns, expected)
                frontier = following
    assert signatures == {0: 8, 1: 24, 2: 24, 3: 8}
    print("64 three-edge deletions and six starting axes each: first signed return at six steps, with two or six routes.")


def check():
    origin = (1,1,1)
    orbit = cube_directions(origin)
    assert orbit==set(product((-1,1),repeat=3))
    # q = 1+2i fixes x and multiplies y+iz by (-3+4i)/5.
    later = (5,-7,1)
    assert max(square_overlap(later,v) for v in orbit)==Fraction(169,225)
    assert (1,-1,1) in orbit
    # Keep a common positive denominator implicit in the (y,z) recurrence.
    y,z = 1,1
    trajectory=[]
    for _ in range(4096):
        assert y*z!=0
        trajectory.append((y>0,z>0))
        y,z=-3*y-4*z,4*y-3*z
    for length in range(1,33):
        windows={tuple(trajectory[i:i+length]) for i in range(len(trajectory)-length+1)}
        assert len(windows)==4*length
    # Compare the substitution counts directly with the four-quarter source.
    spectre,mystic=1,0
    for _ in range(12):
        assert (spectre-3*mystic)**2-15*mystic**2==1
        spectre,mystic=7*spectre+6*mystic,spectre+mystic
    print("24 rotations; 8 body diagonals; largest squared overlap with (5,-7,1) = 169/225.")
    print("Exactly 4k observed blocks for k=1..32 in 4096 integer steps; Pell invariant = 1.")


if __name__=="__main__":
    check()
    check_octahedral_returns()
