from fractions import Fraction as F
from itertools import product

# Exact arithmetic in Q(j), j^2=-q. No floating factor tests.
def replay(q,shift):
    zero=(F(0),F(0)); one=(F(1),F(0))
    def z(a=0,b=0): return F(a),F(b)
    def add(x,y): return x[0]+y[0],x[1]+y[1]
    def conj(x): return x[0],-x[1]
    def mul(x,y): return x[0]*y[0]-q*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    def norm(x): return x[0]**2+q*x[1]**2
    def scale(x,c): return x[0]*c,x[1]*c
    def zs(xs):
        t=zero
        for x in xs: t=add(t,x)
        return t
    def proj(v):
        d=sum(map(norm,v))
        return [[scale(mul(x,conj(y)),1/d) for y in v] for x in v]
    I=[[one if i==j else zero for j in range(3)] for i in range(3)]
    def complement(P): return [[add(I[i][j],scale(P[i][j],-1)) for j in range(3)] for i in range(3)]
    def traceprod(P,Q): return zs(mul(P[i][j],Q[j][i]) for i,j in product(range(3),repeat=2))
    def tm(P):
        T=[[F(0)]*6 for _ in range(6)]
        for i,j in product(range(3),repeat=2):
            a,b=P[i][j]
            T[2*i][2*j]=a; T[2*i][2*j+1]=-q*b
            T[2*i+1][2*j]=b; T[2*i+1][2*j+1]=a
        return T
    def mm(A,B): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
    def tr(A): return sum(A[i][i] for i in range(len(A)))
    def tp(A): return list(map(list,zip(*A)))
    # Q(j) rational metric and rational Euclidean embedding for q integer.
    G=[[F(0)]*6 for _ in range(6)]
    Gi=[[F(0)]*6 for _ in range(6)]
    for i in range(6): G[i][i]=F(1 if i%2==0 else q); Gi[i][i]=1/G[i][i]
    R=[]
    for i in range(6):
        for _ in range(int(G[i][i])):
            R.append([F(int(j==i)) for j in range(6)])
    assert mm(tp(R),R)==G
    basis=[proj([one if i==j else zero for i in range(3)]) for j in range(3)]
    # Dense anchor, spanning-tree references (not phase-aligned with dense anchor),
    # two additional dense lines, and a literal missing-edge support.
    V=[[one,one,one],[one,z(1,1),zero],[zero,one,z(2,shift)],
       [one,z(0,1),z(1,-shift)],[z(2,1),one,z(shift,1)],[one,zero,z(0,-1)]]
    P=basis+[proj(v) for v in V]
    anchor=P[3]; ref=[P[4][0][1],P[5][1][2]]
    cnt=0
    for L in P:
        assert zs(L[i][i] for i in range(3))==one
        for (a,b),r in zip([(0,1),(1,2)],ref):
            x=L[a][b]; c=mul(conj(r),x)
            assert norm(r)*norm(x)-c[0]**2==q*c[1]**2
            assert scale(mul(c,r),1/norm(r))==x
            cnt+=1
        if L[1][1][0]>0:
            assert mul(L[0][1],L[1][2])==scale(L[0][2],L[1][1][0])
        if L[1][1]==zero and norm(L[0][2])>0:
            x=L[0][2]; r=anchor[0][2]; c=mul(conj(r),x)
            assert norm(r)*norm(x)-c[0]**2==q*c[1]**2
    # No dense label phase twisting check: rotate missing-edge line by j/sqrt(q)
    # instead use the exact unit -j only when q=1; in all panels use -1, and
    # compare every trace with other edge-supported lines (not dense labels).
    sparse=[P[i] for i in [0,1,2,4,5,8]]
    twisted=[[row[:] for row in L] for L in sparse]
    for L in twisted:
        L[0][2]=scale(L[0][2],-1); L[2][0]=scale(L[2][0],-1)
    for i,j in product(range(len(sparse)),repeat=2):
        assert traceprod(sparse[i],sparse[j])==traceprod(twisted[i],twisted[j])
    # Actual projections, complements and I. Rational 6x6 restriction uses
    # directly Q(j) instead of the larger uniform realification F(i) route.
    family=P+[complement(L) for L in P]+[I]
    Ts=[tm(L) for L in family]
    Bs=[mm(mm(mm(R,T),Gi),tp(R)) for T in Ts]
    for T,B in zip(Ts,Bs):
        assert mm(tp(T),G)==mm(G,T)
        assert mm(T,T)==T and B==tp(B) and mm(B,B)==B
    # B PSD exactly since symmetric idempotent; take two direct sum copies B/2.
    pairs=0
    for i,j in product(range(len(family)),repeat=2):
        g=traceprod(family[i],family[j]); assert g[1]==0 and g[0]>=0
        bg=sum(x*y for row1,row2 in zip(Bs[i],tp(Bs[j])) for x,y in zip(row1,row2))
        assert bg==2*g[0]
        assert 2*bg/4==g[0]
        pairs+=1
    # Recover third axis from orthogonal pair, no independently assumed probe.
    E= [[add(add(I[i][j],scale(P[0][i][j],-1)),scale(P[1][i][j],-1)) for j in range(3)] for i in range(3)]
    assert E==P[2]
    return cnt,pairs,len(family),len(sparse)**2

total=[0]*4
for q,shift in product([2,3,5,7,11,13],[1,2,3]):
    total=[x+y for x,y in zip(total,replay(q,shift))]
print('PASS tree phase identities, full exact projected/complement Gram, PSD idempotents, sparse gauge controls',total)
