# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify equal one- and two-update terminal rays under rigid phase shifts."""
from collections import Counter
from fractions import Fraction
from itertools import pairwise, permutations

from flint import acb, arb, ctx

PAIRS = tuple(permutations((1, 2, 3), 2))
LABELS = tuple(permutations((1, 2, 3)))
FIRST = tuple(a for a, _ in PAIRS)
SECOND = tuple(a ^ b for a, b in PAIRS)


def missing(row):
    return row[0] ^ row[1]


def haar_scores(pairs, orientation, relabeling):
    return [sum(a == relabeling[missing(pairs[(orientation*i+j) % 6])-1]
                for i, (a, _) in enumerate(pairs)) for j in range(6)]


def check_orderings():
    # The lexicographically first pair provides one representative of each cyclic order.
    census = Counter()
    counts = Counter()
    witness = {}
    for tail in permutations(PAIRS[1:]):
        rows = (PAIRS[0], *tail)
        rigid = [(sign, permutation, shift) for sign in (1, -1)
                 for permutation in LABELS
                 for shift, numerator in enumerate(haar_scores(rows, sign, permutation)) if numerator == 6]
        flags = tuple(any((sign, labels, j) in rigid for j in range(6) for labels in group)
                      for sign, group in ((1, LABELS[:1]),(-1, LABELS[:1]),(1,LABELS),(-1,LABELS)))
        census[flags] += 1
        for f, v in enumerate(flags):
            if v:
                counts[f]+=1
                witness.setdefault(f,(rows, next((s,p,j) for s,p,j in rigid if s==(1,-1,1,-1)[f] and (f>=2 or p==LABELS[0]))))
    print("cyclic-order counts [positive fixed, negative fixed, positive permuted, negative permuted]", list(counts[i] for i in range(4)))
    print("joint census", dict(census))
    print("examples", witness)
    assert list(counts[i] for i in range(4)) == [20, 24, 32, 32]
    assert sum(n for flags,n in census.items() if any(flags)) == 32
    assert sum(census.values()) == 120
    assert max(max(haar_scores(PAIRS,s,p)) for s in (1,-1) for p in LABELS) == 3


def sample():
    ctx.prec = 144
    scale = 6 * 2**64
    phases = []
    for i in range(1,385):
        x = acb.zeta_zero(i).imag*arb(2).log()/(2*arb.pi())
        ix = x.floor().unique_fmpz()
        assert ix is not None
        x = x - ix
        k = (x * scale).floor().unique_fmpz()
        assert k is not None
        phases.append((x,int(k)))
    first = [FIRST[(6*k)//scale] for _, k in phases]
    for sign in (1,-1):
        # Bracket each crossing by consecutive integer multiples of 1/scale.
        lower = [(j*(scale//6) - k - 1 if sign==1 else j*(scale//6) + k, i, j)
                 for i,(_,k) in enumerate(phases) for j in range(6)]
        bounds = sorted((lo%scale,i,j) for lo,i,j in lower)
        assert 0 < bounds[0][0] and bounds[-1][0]+1 < scale
        assert all(l+1<r for (l,*_), (r,*_) in pairwise(bounds))
        # Select the count vector at theta=0 and sweep in increasing theta.
        start = [(6*k//scale if sign==1 else 5-6*k//scale) for _,k in phases]
        initial = tuple(start)
        table=Counter(zip(first, (SECOND[j] for j in start)))
        best={False:(-1,None),True:(-1,None)}
        def observe(left,right):
            # Choose a short dyadic witness strictly inside the certified gap.
            for fixed in (False,True):
                for pi in LABELS[:1] if fixed else LABELS:
                    count=sum(table[pi[b-1],b] for b in (1,2,3))
                    if count > best[fixed][0]:
                        best[fixed]=(count, (left,right,pi))
        observe(0,bounds[0][0])
        for k,(lo,i,j) in enumerate(bounds):
            assert start[i]==(j-1)%6
            table[first[i],SECOND[start[i]]]-=1
            table[first[i],SECOND[j]]+=1
            start[i]=j
            right=bounds[k+1][0] if k+1<len(bounds) else scale
            observe(lo+1,right)
        assert tuple(start)==initial
        for fixed,(count,(lo,hi,pi)) in best.items():
            denom=1
            while True:
                num=(lo*denom)//scale+1
                if num*scale < hi*denom:break
                denom*=2
            theta=Fraction(num,denom)
            total=0
            for (x,_),a in zip(phases,first):
                index=((sign*x+arb(num)/denom)*6).floor().unique_fmpz()
                assert index is not None
                total+=a==pi[SECOND[int(index)%6]-1]
            assert count==total==220
            print(f"orientation {sign:+d}, fixed labels {fixed}, best {count}/384 at {theta}, labels {pi}, {len(bounds)} disjoint crossings")


if __name__ == "__main__":
    print("lexicographic cellwise agreement counts",haar_scores(PAIRS,1,LABELS[0]))
    check_orderings()
    sample()
