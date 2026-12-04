"""Finite exact examples for Quantum Geometry 30.6–30.9. Python standard library."""
from fractions import Fraction
from itertools import permutations, product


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
