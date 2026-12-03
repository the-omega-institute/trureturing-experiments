"""Check chart composition and the cyclic integral obstruction for octant cells."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd

E = ((1,0,0), (0,1,0), (0,0,1))


def add(a, b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def child(columns, kind):
    a,b,c = columns
    ab,bc,ca = add(a,b),add(b,c),add(c,a)
    return ((a,ab,ca),(ab,b,bc),(ca,bc,c),(bc,ca,ab))[kind]


def chart(word):
    columns = E
    for digit in word:
        columns = child(columns, digit)
    return columns


def determinant(columns):
    a,b,c = columns
    return dot(a,cross(b,c))


def compose(left, right):
    rows = tuple(zip(*left,strict=True))
    return tuple(tuple(dot(row,v) for row in rows) for v in right)


def gram_determinant(columns):
    return Fraction(determinant(columns)**2, dot(columns[0],columns[0]) *
                    dot(columns[1],columns[1]) * dot(columns[2],columns[2]))


def check(word):
    b = chart(word)
    a1,a2,a3 = b
    det = determinant(b)
    adj = (cross(a2,a3),cross(a3,a1),cross(a1,a2))
    assert det == 2**word.count(3)
    assert gcd(*(entry for row in adj for entry in row)) == 1
    assert all(gcd(*v)==1 for v in b)
    assert b == compose(chart(word[:3]),chart(word[3:]))
    if det > 1:
        congruence = next(row for row in adj if any(c%2 for c in row))
        assert gcd(*congruence,det)==1
        assert all(dot(congruence,v)%det==0 for v in b)
    return det


if __name__ == "__main__":
    assert chart((0,3)) == ((2,1,1),(2,0,1),(2,1,0))
    assert chart((3,0)) == ((0,1,1),(1,1,2),(1,2,1))
    for depth in (3,6):
        counts = Counter(check(word) for word in product(range(4),repeat=depth))
        print(depth,sorted(counts.items()))
    for word in ((0,0,0),(0,0,1),(3,3,3)):
        b=chart(word)
        print(word,b,gram_determinant(b))
