from itertools import combinations
from fractions import Fraction
import random

def pop(x): return x.bit_count()

def verify(n, masks):
    allv=(1<<n)-1
    p=n%2
    families={}
    for z in range(1<<n):
        if pop(z)%2!=p: continue
        f=tuple(m for m in masks if m&z==m)
        u=0
        for m in f: u|=m
        families.setdefault(u,[]).append(z)
        assert tuple(m for m in masks if m&u==m)==f
    trace=Fraction(0)
    cuts=range(1<<(n-1))
    for u, zs in families.items():
        outside=allv^u
        residual=[m&outside for m in masks if m&u!=m]
        independent=[t for t in range(1<<n) if t&outside==t and all(m&t!=m for m in residual)]
        assert sorted(u|t for t in independent if pop(u|t)%2==p)==zs
        for a in cuts:
            sign=lambda x: (-1)**pop(x)
            direct=sum(sign(z&a) for z in zs)
            pa=sum(sign(t&a) for t in independent)
            pc=sum(sign(t&(allv^a)) for t in independent)
            predicted=sign(u&a)*(pa+(-1)**(p+pop(u))*pc)//2
            assert direct==predicted
            trace+=Fraction(direct*direct,len(zs)*(1<<(n-1)))
    assert trace==len(families)
    union=0
    for m in masks: union|=m
    counts=[]
    for m in masks:
        others=0
        for k in masks:
            if k!=m: others|=k
        counts.append(pop(m&~others))
    predicted=all(k>=(2 if union==allv else 1) for k in counts)
    assert predicted==(len(families)==2**len(masks))
    return len(families)

def main():
    exhaustive=0;randomized=0;profiles=0
    maxima={}
    for n in range(1,5):
        universe=[m for m in range(1,1<<n) if pop(m)>=2]
        best=0
        for f in range(1<<len(universe)):
            ms=[m for j,m in enumerate(universe) if f>>j&1]
            count=verify(n,ms)
            if count==2**len(ms): best=max(best,len(ms))
            exhaustive+=1
        maxima[n]=best
    rng=random.Random(281600)
    for n in range(3,9):
        universe=[m for m in range(1,1<<n) if pop(m)>=2]
        for _ in range(140):
            verify(n,rng.sample(universe,rng.randrange(min(10,len(universe))+1)))
            randomized+=1
        for q in range(max(n-2,n//2)+1):
            if q==0: ms=[]
            elif q<=n-2: ms=[1|(2<<j) for j in range(q)]
            else: ms=[3<<(2*j) for j in range(q)]
            assert verify(n,ms)==2**q
            profiles+=1
    print(dict(exhaustive=exhaustive,randomized=randomized,achieving_profiles=profiles,small_maxima=maxima))
if __name__=='__main__':main()
