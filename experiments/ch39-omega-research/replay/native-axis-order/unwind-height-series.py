"""Count actual radial representatives passing repeated undo and enclose the two main coefficients."""
from collections import Counter
from math import gcd, isqrt
from flint import acb, arb, ctx, dirichlet_char


def primitive_counts(limit):
    multiplicities = Counter()
    for m in range(2,isqrt(2*limit)+1):
        for n in range(1,m):
            if gcd(m,n) == 1:
                g = gcd(m+n,m-n)
                d = (m*m+n*n)//g
                if d <= limit:
                    multiplicities[d,g] += 1
    return multiplicities


def split_multiplicity(d):
    residual = d
    count = 1
    for prime in range(2,isqrt(d)+1):
        if residual % prime == 0:
            if prime % 4 != 1:
                return 0
            count *= 2
            while residual % prime == 0:
                residual //= prime
    if residual == 1:
        return count
    return 2*count if residual % 4 == 1 else 0


def verify():
    ctx.prec = 128
    cutoff = 10**8
    counts = primitive_counts(isqrt(cutoff))
    for d,g in counts:
        assert counts[d,1] == counts[d,2]
    for k,r in [(1,2),(2,2),(2,3),(3,3),(3,4)]:
        h = k//2
        n = sum(count*(cutoff//(d**r*(2**h if g==1 else 1))) for (d,g),count in counts.items())
        at = acb(r)
        F = at.zeta()*at.dirichlet_l(dirichlet_char(4,3))/((1+acb(2)**(-at))*(2*at).zeta())
        leading = (1+arb(2)**(-h))*(F.real-1)/2
        small = arb(1)/r
        secondary = (1+arb(2)**(-h*small))*small.zeta()/(2*arb.pi())
        print(k,r,n,leading.str(10),secondary.str(10))
        if (k,r)==(1,2):
            assert n == sum(split_multiplicity(d)*(cutoff//(d*d))
                            for d in range(2,isqrt(cutoff)+1))
            assert leading > 0 and secondary < 0


if __name__ == "__main__":
    verify()
