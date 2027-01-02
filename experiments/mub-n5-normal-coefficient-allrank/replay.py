"""Exact all-rank unitary-coefficient obstruction via block product pruning.
All computations use rational/Fraction arithmetic or Q(zeta_3).
"""
from itertools import permutations, product
from fractions import Fraction as F
from collections import defaultdict

profiles=[(0,)+p for p in permutations(range(1,5))]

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
    R=rows(h);phase=[None] # m=0 intentionally unused
    for m in range(1,5):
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
    return phase

# Exact field Q(zeta_3) from rational pairs.
class E:
 def __init__(self,a=0,b=0):self.a=F(a);self.b=F(b)
 def __add__(self,y):return E(self.a+y.a,self.b+y.b)
 def __neg__(self):return E(-self.a,-self.b)
 def __sub__(self,y):return self+-y
 def __mul__(self,y):return E(self.a*y.a-self.b*y.b,self.a*y.b+self.b*y.a-self.b*y.b)
 def __truediv__(self,y):
  den=y.a*y.a-y.a*y.b+y.b*y.b
  v=self*E(y.a-y.b,-y.b);return E(v.a/den,v.b/den)
 def __bool__(self):return bool(self.a or self.b)
 def __eq__(self,y):return self.a==y.a and self.b==y.b
Z=[E(1),E(0,1),E(-1,-1)];one=Z[0]
P={h:table(h) for h in profiles}
I=tuple(range(5))
assert Z[1]*Z[1]==Z[2] and Z[1]*Z[2]==one and not (one+Z[1]+Z[2])
def comp(a,b):return tuple(a[b[i]] for i in range(5))
def inv(a):return tuple(a.index(i) for i in range(5))
def span_witness(rows,target):
    if not target:return [E(),E(),E()]
    A=[list(row) for row in rows]
    coeff=[[E(int(i==j)) for j in range(3)] for i in range(3)]
    r=0;pivots=[]
    for j in range(len(target)):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[r],A[k]=A[k],A[r];coeff[r],coeff[k]=coeff[k],coeff[r]
        p=A[r][j]
        A[r]=[x/p for x in A[r]]
        coeff[r]=[x/p for x in coeff[r]]
        for k in range(r+1,len(A)):
            if A[k][j]:
                p=A[k][j]
                A[k]=[x-p*y for x,y in zip(A[k],A[r])]
                coeff[k]=[x-p*y for x,y in zip(coeff[k],coeff[r])]
        pivots.append(j);r+=1
    v=list(target);w=[E(),E(),E()]
    for i,j in enumerate(pivots):
        p=v[j]
        v=[x-p*y for x,y in zip(v,A[i])]
        w=[x+p*y for x,y in zip(w,coeff[i])]
    if any(v):return None
    for j in range(len(target)):
        out=E()
        for i in range(3):out=out+w[i]*rows[i][j]
        assert out==target[j]
    return w

# Only nonzero frequencies are used, so the diagonal m=0 case never
# enters any pruning equation. Count unblocked entries by round.
assert sum(p[m] is not None for p in P.values() for m in range(1,5))==48
for roundn in range(2):
    cuts={}
    for m,n in product(range(1,5),repeat=2):
        k=(m+n)%5
        if k==0:continue
        for h in profiles:
            if P[h][k] is None:continue
            types=set()
            for g in profiles:
                j=comp(h,inv(g))
                assert comp(j,g)==h
                p,q=P[g][m],P[j][n]
                if p is not None and q is not None:types.add((p,q))
            # Sum of terms X_{pq} equals A_k. The two mixed products vanish,
            # while B_m B_n=B_k gives sum (zeta^{p+q}+zeta^{p_k})X_{pq}=0.
            L=[list(x) for x in zip(*[(Z[p],Z[q],Z[(p+q)%3]+Z[P[h][k]]) for p,q in sorted(types)])]
            R=[one]*len(types)
            w=span_witness(L,R)
            if w is not None:
                cuts.setdefault((k,h),(m,n,tuple(sorted(types)),w))
    assert len(cuts)==24
    print('round',roundn+1,'exactly',len(cuts),'new zero blocks')
    for (k,h),(m,n,types,w) in sorted(cuts.items()):
        print(' ',k,''.join(map(str,h)),'from',m,n,types,'witness',[(str(x.a),str(x.b)) for x in w])
        P[h][k]=None
    assert sum(p[m] is not None for p in P.values() for m in range(1,5))==24*(1-roundn)
assert all(p[m] is None for p in P.values() for m in range(1,5))
print('PASS all 48 nonzero-frequency block types vanish; A_1=B_1=0 contradicts chirality completeness.')
