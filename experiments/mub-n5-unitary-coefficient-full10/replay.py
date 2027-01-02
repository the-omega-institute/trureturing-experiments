"""Exact relative-profile frequency table and flat-support certificate.
All computations use rational integers/Fraction. No numerical ranks or solver.
"""
from itertools import permutations, product, combinations
from fractions import Fraction as F
from collections import Counter, defaultdict

profiles=[(0,)+p for p in permutations(range(1,5))]
exceptional={
    tuple((-a)%5 for a in range(5)),
    tuple((2*a)%5 for a in range(5)),
    tuple((-2*a)%5 for a in range(5)),
}

# coefficients in basis (I,C,iX,iCX) for the spin factor of
# K_{-x} K_{-y}^*, after extracting S^{2(x-y)}.
def coeff(x,y):
    cx=int(x in (2,3));cy=int(y in (2,3))
    if x==0 and y==0:return (1,0,0,0)
    if x==0:return (0,0,-1,0) if cy==0 else (0,0,0,-1)
    if y==0:return (0,0,1,0) if cx==0 else (0,0,0,1)
    dif=cx-cy
    return (1,0,0,0) if dif==0 else ((0,1,0,0) if dif==1 else (-1,-1,0,0))

def rows(h):
    R=defaultdict(set)
    for a,t in product(range(5),repeat=2):
        m=2*(a-h[t])%5;co=coeff(a,h[t])
        if a!=t:
            c=(a+h[a]-h[t])%5
            assert 2*(c-h[a])%5==m # transport preserves this frequency exactly
            d=coeff(c,h[a]);co=tuple(x+y for x,y in zip(co,d))
        if any(co):R[m].add(co)
    return R

def reduce(rows,order):
    A=[[F(x[j]) for j in order] for x in sorted(rows)]
    r=0
    for j in range(len(order)):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[r],A[k]=A[k],A[r];p=A[r][j];A[r]=[x/p for x in A[r]]
        for k in range(len(A)):
            if k!=r and A[k][j]:
                p=A[k][j];A[k]=[a-p*b for a,b in zip(A[k],A[r])]
        r+=1
    return A[:r]

def table(h):
    R=rows(h);phase=[];odd=[]
    for m in range(5):
        # Put off-diagonal columns first; trailing pivot rows span the
        # intersection with diagonal coordinate plane (u0,u1).
        A=reduce(R[m],(2,3,0,1))
        D=[row[2:] for row in A if not row[0] and not row[1]]
        assert len(D) in (1,2)
        if len(D)==2:phase.append(None) # both A_m,B_m zero
        else:
            x,y=D[0]
            assert x or y
            if y==0:s=0 # u0=0 => B=-A
            elif x==0:s=2 # u1=0 => B=-zeta^2 A
            else:
                assert x==y
                s=1 # u0+u1=0 => B=-zeta A
            phase.append(s)
        # A rowspace element with one nonzero odd coefficient exists
        # iff the projection to odd coordinates has dimension 2 or
        # dimension 1 spanned by a coordinate axis.
        O=reduce([row[0:2] for row in A if any(row[:2])],(0,1))
        if len(O)==2 or (len(O)==1 and (O[0][0]==0 or O[0][1]==0)):
            odd.append(m)
    assert phase[0]==0
    return phase,odd

def possible_supports(p):
    allowed=[m for m in range(5) if p[m] is not None]
    good=[]
    for n in range(1,len(allowed)+1):
        for S in combinations(allowed,n):
            fail=False
            for k in (1,2):
                # simultaneous vanishing autocorrelations of A and
                # B with B_m=-zeta^{p[m]} A_m.
                L=[(p[j]-p[(j+k)%5])%3 for j in S if (j+k)%5 in S]
                # A single nonzero term is impossible. Two distinct
                # phase classes must separately sum zero, so neither
                # class can be a singleton.
                if len(L)==1 or (len(set(L))==2 and 1 in Counter(L).values()):
                    fail=True
            if not fail:good.append(S)
    return good

hist=Counter()
print('profile  diagonal phase table    max support  single-odd frequencies')
for h in profiles:
    p,o=table(h)
    G=possible_supports(p)
    m=max(map(len,G))
    if h not in exceptional:
        assert m==1 and len(o)>=2
    else:
        assert m>1
    hist[m]+=1
    print(''.join(map(str,h)),p,m,o)
assert hist==Counter({1:21,5:3})
print('PASS all 24 relative profiles × five frequencies; 21 force singleton, 3 exceptional')
# Unit circle coordinate Fourier equations (x has 0,±1, y 0,±2).
# Expand x²+xy+y² at frequencies 1 and 2 in formal commutative monomials.
def tm(a,b):return tuple(sorted((a,b)))
x={0:'A',1:'B',4:'b'};y={0:'D',2:'E',3:'e'}
Fcoef=defaultdict(Counter)
for G,H in ((x,x),(x,y),(y,y)):
    for a,u in G.items():
        for b,v in H.items():
            Fcoef[(a+b)%5][tm(u,v)]+=1
assert Fcoef[1]==Counter({('A','B'):2,('B','D'):1,('E','b'):1,('e','e'):1})
assert Fcoef[2]==Counter({('B','B'):1,('A','E'):1,('D','E'):2,('b','e'):1})
print('PASS exact ellipse nonconstant harmonic coupling')
