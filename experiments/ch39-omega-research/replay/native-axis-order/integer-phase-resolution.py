"""Check full cyclic run certificates in the integer rare-return band."""
from fractions import Fraction as F
from itertools import groupby
from math import comb


def cyclic_score(widths, chosen, budget):
    # Read a line starting after one omitted cell, preserving all circular runs.
    omitted = chosen.index(False)
    order = list(range(omitted+1,len(widths))) + list(range(omitted+1))
    return sum(min(budget, sum(widths[j] for j in run))
               for take,run in groupby(order, key=chosen.__getitem__) if take)


def certificate(n, k, rare, budget):
    cells = 2**n
    layers = [n - i.bit_count() for i in range(cells)]*6
    width = [rare**j*(1-rare)**(n-j)/6 for j in range(n+1)]
    widths = [width[j] for j in layers]
    assert sum(widths) == 1
    good = [j for j,v in enumerate(layers) if v==k and (j % cells) % 4 == 3]
    assert len(good) == 6*comb(n-2,k)
    omit = {i for i,v in enumerate(layers) if v<=k}
    for i in good:
        for j in (i-1,i+1):
            assert layers[j] >= k+1
            omit.add(j)
    chosen = [False]*len(widths)
    mass = F(0)
    for i,w in enumerate(widths):
        if i in omit or mass+w>budget:
            mass=F(0)
        else:
            chosen[i]=True
            mass+=w
    for i in good:
        chosen[i]=True
    assert chosen[-1] is False  # the no-return cell separates the two ends
    score = cyclic_score(widths,chosen,budget)
    tail = sum(w for j,w in zip(layers,widths) if j>k)
    tiny = width[k+1]
    lower = tail + len(good)*min(budget,width[k])-2*len(good)*tiny-tiny/(budget-tiny)
    upper = sum(min(w,budget) for w in widths)
    assert lower <= score <= upper
    return score,upper


def finite_bounds(n,k,r,budget):
    weights=[r**j*(1-r)**(n-j)/6 for j in range(k+2)]
    tail = 1 - sum(6*comb(n,j)*weights[j] for j in range(k+1))
    complete = 6*comb(n,k)
    good=6*comb(n-2,k)
    unit=min(weights[k],budget)
    tiny=weights[k+1]
    low=tail+good*unit-2*good*tiny-tiny/(budget-tiny)
    high=tail+complete*unit+6*sum(comb(n,j)*budget for j in range(k))
    return max(F(0),low),min(F(1),high)


if __name__ == "__main__":
    tests=0
    for n in range(3,10):
        for k in range(1,n-1):
            for r in (F(1,8),F(1,16)):
                for factor in (F(1,8),F(1,2),F(1)):
                    budget=factor*r**k
                    score,upper=certificate(n,k,r,budget)
                    lo,hi=finite_bounds(n,k,r,budget)
                    assert lo<=score<=upper<=hi
                    tests+=1
    print("finite cyclic witness comparisons",tests)
    for n in (64,256,1024):
        for k in (1,2):
            r=F(1,n)
            lo,hi=finite_bounds(n,k,r,r**k/32)
            print(n,k,float(lo),float(hi))
