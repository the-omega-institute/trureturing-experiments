from fractions import Fraction
from math import comb,factorial,prod
from collections import Counter

def v2(x):
    if x==0:return 10**9
    x=abs(x);return (x&-x).bit_length()-1
def vq(x):
    assert x
    return v2(x.numerator)-v2(x.denominator)
def vc(n,k):
    return k.bit_count()+(n-k).bit_count()-n.bit_count()

# Each tuple encodes a partition of any weight <= N; enumerate without repeats.
def partitions(N, j=1):
    if N==0 or j>N:
        yield ()
        return
    for u in range(N//j+1):
        for tail in partitions(N-j*u,j+1):
            yield (u,)+tail

def part_term(n,N,u):
    d=sum(u)
    w=sum((j+1)*x for j,x in enumerate(u))
    assert w<=N
    denom=prod(factorial(x)*(j+2)**x for j,x in enumerate(u))
    return Fraction((-1)**(N+d)*comb(n+d,d)*factorial(d),denom)

# exact rational coefficient identity, direct Stirling recurrence independently.
S=[[1]]
for n in range(1,43):
    r=S[-1]
    S.append([0]+[r[k-1]+k*r[k] for k in range(1,n)]+[1])
C=Counter()
for n in range(1,43):
    h=v2(n); c=n>>h; H=1<<h
    for k in range(max(1,n-22),n+1):
        N=n-k; t,B=divmod(N,H); T=t*H; V=vc(c+t,c)
        expected=V-N
        z=Fraction(0)
        terms=0
        for u in partitions(N):
            d=sum(u); w=sum((j+1)*x for j,x in enumerate(u))
            D=sum(x*v2(j+2) for j,x in enumerate(u))
            assert d<=w<=N and 2*(N-D)>=N-d
            q=part_term(n,N,u)
            z+=q;terms+=1
            leading=(N==0 or (len(u)>0 and u[0]==N))
            if B>=2*V:
                if leading: assert vq(q)==expected
                else: assert vq(q)>expected
                C['dominance_term_checks']+=1
        assert z*Fraction(factorial(n),factorial(k))==S[n][k]
        C['partition_identity_cases']+=1
        C['partition_terms']+=terms
# Larger exact modular recurrence, independent of partition expansion.
targets={}
for c in range(1,65):
    for h in range(0,13):
        n=c*(1<<h)
        if n<=4096:targets.setdefault(n,[]).append((c,h))
mask=(1<<64)-1
row=[1]
max_bound=0; max_err=0; max_v=0
for n in range(1,max(targets)+1):
    row=[0]+[(row[k-1]+k*row[k])&mask for k in range(1,n)]+[1]
    if n not in targets:continue
    for c,h in targets[n]:
        H=1<<h; bound=2*sum(vc(c+t,c) for t in range(c))
        actual_errors=0; unguaranteed=0
        for k in range(1,n+1):
            N=n-k; t,B=divmod(N,H); V=vc(c+t,c)
            pred=k.bit_count()-c.bit_count()+V
            assert V==vc(2*n-k,n)
            val=v2(row[k]);max_v=max(max_v,val)
            assert val<64 and pred<64
            if val!=pred:actual_errors+=1
            if B>=2*V:
                assert val==pred
                C['guaranteed_cells']+=1
                if B < H//2:C['beyond_old_half_cells']+=1
            else:
                unguaranteed+=1
            C['modular_cells']+=1
        assert actual_errors<=unguaranteed<=bound
        C['rows']+=1
        C['actual_errors']+=actual_errors
        C['unguaranteed_cells']+=unguaranteed
        max_bound=max(max_bound,bound);max_err=max(max_err,actual_errors)
print(dict(sorted(C.items())), 'max_bound',max_bound, 'max_actual_errors',max_err, 'max_v',max_v)
assert C['beyond_old_half_cells']>0
