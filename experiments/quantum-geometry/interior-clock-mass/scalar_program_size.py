"""Optimal number of deterministic clock histories for a fixed process tolerance."""
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, floor, log2, sqrt
import cmath
import math


def costs(n, s, epsilon):
    """Sort the eigenvalues by the number of nonzero phase kicks."""
    zero = (1+7*s)/8
    other = (1-s)/8
    count, mass = 0, F(0)
    largest, best_count = F(0), 0
    for k in range(n+1):
        block = comb(n,k)*7**k
        eigen = zero**(n-k)*other**k
        # Maximize 2m[tail(m)-epsilon] over integer m inside this block.
        vertex = (1-mass-epsilon-count*eigen)/(2*eigen)
        start = min(block,max(0,floor(vertex)))
        for offset in (start,min(start+1,block)):
            m = count+offset
            value = 2*m*(1-mass-offset*eigen-epsilon)
            if value > largest:
                largest,best_count = value,m
        if mass+block*eigen >= 1-epsilon:
            return count+ceil((1-mass-epsilon)/eigen), largest, best_count
        count += block
        mass += block*eigen
    raise ValueError("Unnormalized spectrum")


def main():
    s = F(3,8)
    weights = [(1+7*s)/8]+[(1-s)/8]*7
    for k in range(8):
        # The coherent probe maps the eight phase histories to orthogonal states.
        overlap = sum(cmath.exp(1j*math.tau*j*k/8) for j in range(8))/8
        assert abs(overlap-int(k==0)) < 1e-14
    epsilon = F(1,20)
    for n in (1,2,3):
        explicit = sorted((math.prod(row) for row in product(weights,repeat=n)), reverse=True)
        tail = 1
        largest, needed = F(0), None
        for m, p in enumerate(explicit,1):
            tail -= p
            largest = max(largest,2*m*(tail-epsilon))
            if needed is None and tail <= epsilon:
                needed = m
                norm = sum(explicit[:m])
                tv = (sum(abs(x-x/norm) for x in explicit[:m])+sum(explicit[m:]))/2
                assert tv == tail
        actual, gain, _ = costs(n,s,epsilon)
        assert (actual,gain) == (needed,largest)
    for n in (2,4,8,10,16,20):
        m,gain,k = costs(n,s,epsilon)
        print(f"{n:2d} bins: min histories {m:,}, sensitivity × width >= "
              f"{float(gain):.2f} (rank probe {k:,}), "
              f"phase slope × width >= {float(gain)/sqrt(21*n/4):.2f}")
    print("Exact entropy per bin", -sum(float(p)*log2(p) for p in weights), "bits")


if __name__ == "__main__":
    main()
