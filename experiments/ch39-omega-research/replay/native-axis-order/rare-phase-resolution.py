"""Finite discrepancy bounds for rare-return histories at a fixed resolution."""
from fractions import Fraction as Q
from math import comb, isqrt
from itertools import product


def grid_ceiling(value):
    return -(-value.numerator // value.denominator)


def bounds(n, r, discrepancy, cutoff):
    """Separate words with at most cutoff returns, and count the unoccupied rarer words."""
    assert 0 < r <= Q(1, 2) and 0 < discrepancy <= 1 and 0 <= cutoff <= n
    mass = sum(comb(n,j) * r**j * (1-r)**(n-j) for j in range(cutoff+1))
    count = 6 * sum(comb(n,j) for j in range(cutoff+1))
    size = grid_ceiling(1/discrepancy)
    rare = 1-mass
    max_word = (r**(cutoff+1) * (1-r)**(n-cutoff-1) / 6 if cutoff < n else Q(0))
    return max(Q(0), rare - size*max_word), min(Q(1), rare + count*discrepancy)


def explicit_grid(n, r, discrepancy):
    """Place equal atoms at j/M in [0,1), including the left endpoint of each cell."""
    size = grid_ceiling(1/discrepancy)
    left = Q(0)
    deficit = Q(0)
    counts = 0
    for _ in range(6):
        for bits in product((1,0), repeat=n):
            j = sum(bits)
            width = r**j * (1-r)**(n-j) / 6
            right = left + width
            observed = grid_ceiling(size*right)-grid_ceiling(size*left)
            counts += observed
            deficit += max(Q(0),width-Q(observed,size))
            left = right
    assert counts == size and left == 1
    return deficit


if __name__ == "__main__":
    checks = 0
    for n in range(1,8):
        for r in (Q(1,2), Q(1,4), Q(1,8)):
            for d in (Q(1,17), Q(2,35), Q(1,128)):
                actual = explicit_grid(n,r,d)
                for cutoff in range(n+1):
                    lo,hi = bounds(n,r,d,cutoff)
                    assert lo <= actual <= hi
                    checks += 1
    print("finite cutoff/grid checks",checks)
    for r_inv in (64,256,1024):
        r=Q(1,r_inv)
        for twice_alpha in (1,3,5):
            d=Q(1, isqrt(r_inv)**twice_alpha)
            assert d**2 == r**twice_alpha
            lower,upper=bounds(r_inv,r,d,twice_alpha//2)
            print(r_inv,twice_alpha,float(lower),float(upper))
