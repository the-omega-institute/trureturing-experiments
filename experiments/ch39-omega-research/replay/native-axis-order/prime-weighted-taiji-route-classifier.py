"""Exact route collisions and bounded-error margins in the two arithmetic decoders."""

from fractions import Fraction
from itertools import combinations, product
from decimal import Decimal, localcontext

REGISTERS = (2, 3, 5, 7, 11, 13)
EXTENDED = (17, 3, 5, 7, 11, 13)
OUTER = (0, 1, 0, -1)
S_ARC = (1, 0, 1, 0)


def hamilton(a, b):
    w, x, y, z = a
    t, i, j, k = b
    return (w*t-x*i-y*j-z*k, w*i+x*t+y*k-z*j,
            w*j-x*k+y*t+z*i, w*k+x*j-y*i+z*t)


def ray(gate, source):
    left = (1, *gate[:3])
    conjugate_right = (1, *(-s for s in gate[3:]))
    q = hamilton(hamilton(left, source), conjugate_right)
    return min(q, tuple(-n for n in q))


def aliases(gates):
    return [(g,h) for g in gates for h in gates if ray(g,OUTER) == ray(h,S_ARC)]


def shortest_reads(pairs):
    for length in range(7):
        result = [inds for inds in combinations(range(6),length)
                  if all(any(g[i] != h[i] for i in inds) for g,h in pairs)]
        if result:
            return result
    raise AssertionError("a shared address gives a cross-route collision")


def margin(pairs, registers, cutoff):
    intervals = []
    with localcontext() as context:
        context.prec = 70
        for p in registers:
            coeff = Fraction(1,p) - Fraction(1,cutoff) if 2 < p < cutoff else 0
            value = Decimal(p).ln()
            intervals.append((coeff*Fraction(value.next_minus()),
                              coeff*Fraction(value.next_plus())))
    gaps = []
    for g,h in pairs:
        diff = [b-a for a,b in zip(g,h)]
        low = sum(d*w[0 if d>=0 else 1] for d,w in zip(diff,intervals))
        high = sum(d*w[1 if d>=0 else 0] for d,w in zip(diff,intervals))
        assert high < 0 or low > 0
        if high < 0:
            low,high = -high,-low
        gaps.append((low/2,high/2))
    return min(a for a,b in gaps), min(b for a,b in gaps)


def main():
    all_gates = list(product((-1,1),repeat=6))
    for registers, gates, expected, minimal, cutoff, missing, lower, upper in (
        (REGISTERS, [g for g in all_gates if g[0]==1], 96, [(1,2,3)], 8, 32,
         "0.03474839551884", "0.03474839551885"),
        (EXTENDED, all_gates, 384, [(0,1,2,3),(2,3,4,5)], 14, 8,
         "0.00261585012691", "0.00261585012692"),
    ):
        pairs = aliases(gates)
        assert len(pairs)==expected and shortest_reads(pairs)==minimal
        critical = cutoff - 1
        still_possible = [(g,h) for g,h in pairs
                          if all(g[i]==h[i] for i,p in enumerate(registers) if p<critical)]
        assert len(still_possible)==missing
        assert all(any(g[i]!=h[i] for i,p in enumerate(registers) if p<=critical)
                   for g,h in pairs)
        low,high = margin(pairs,registers,cutoff)
        assert Fraction(lower)<low<=high<Fraction(upper)
        print("gates",len(gates),"aliases",len(pairs),"sharp seam",critical,
              "aliases at seam",len(still_possible),"exposure",cutoff,
              "corrected error radius",lower,upper)


if __name__ == "__main__":
    main()
