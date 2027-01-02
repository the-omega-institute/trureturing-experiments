from fractions import Fraction as F
from itertools import product
from math import isqrt
from sympy import Matrix, SparseMatrix, eye, zeros, diag, Rational, sqrt, simplify

def squares(q):
    q=F(q)
    assert q>0
    n=q.numerator*q.denominator
    for a in range(isqrt(n)+1):
        for b in range(isqrt(n-a*a)+1):
            for c in range(isqrt(n-a*a-b*b)+1):
                d=isqrt(n-a*a-b*b-c*c)
                if a*a+b*b+c*c+d*d==n:
                    return [F(x,q.denominator) for x in (a,b,c,d)]
    assert False

def asQ(x): return Rational(F(x).numerator, F(x).denominator)
def sparse0(m,n):return SparseMatrix(m,n,{})
def diagonal(entries):return SparseMatrix(diag(*map(asQ,entries)))
def dot(x,y,g):
    return sum(a*b*q for a,b,q in zip(x,y,g))

def clifford(qs):
    qs=list(map(F,qs))
    d=len(qs); m=2**d
    H=[F(1) for _ in range(m)]
    for v in range(m):
        for j,q in enumerate(qs):
            if (v>>j)&1:H[v]*=q
    hm=diagonal(H); hinv=diagonal([1/q for q in H])
    R=SparseMatrix(4*m,m,{(4*j+k,j):asQ(s) for j,q in enumerate(H) for k,s in enumerate(squares(q)) if s})
    assert R.T*R==hm
    P=R*hinv*R.T
    assert P.T==P and P*P==P and P.trace()==m
    gs=[]; ls=[]
    for j,q in enumerate(qs):
        L=SparseMatrix(m,m,{(v^(1<<j),v):asQ((-1)**((v&((1<<j)-1)).bit_count())*(q if (v>>j)&1 else 1)) for v in range(m)})
        assert hm*L==L.T*hm and L*L==asQ(q)*eye(m)
        Q=R*L*hinv*R.T
        assert Q==Q.T and P*Q==Q*P==Q and Q*Q==asQ(q)*P and Q.trace()==0
        gs.append(Q); ls.append(L)
    checks=0
    for i,j in product(range(d),repeat=2):
        x,y=gs[i],gs[j]
        assert x*y+y*x==2*asQ(qs[i])*P if i==j else x*y+y*x==sparse0(4*m,4*m)
        assert (x*y).trace()==asQ(m*qs[i]) if i==j else (x*y).trace()==0
        assert x*y==R*ls[i]*ls[j]*hinv*R.T
        checks+=1
    return P,gs,m,checks

def gamma(P,gs,v):
    return sum((asQ(x)*g for x,g in zip(v,gs)),sparse0(P.rows,P.cols))

cliff_checks=0
for qs in [[],[F(7,3)],[F(2),F(5,3)],[F(2),F(3),F(5)],[F(2,3),F(3,5),F(5,7)]]:
    P,gs,m,c=clifford(qs); cliff_checks+=c
    z=[F(j+1,j+2) for j in range(len(qs))]
    A=gamma(P,gs,z)
    assert A*A==asQ(dot(z,z,qs))*P

# Rational direction, literal exact rational scaled copies with trace normalization.
axis_pairs=0
for g,xs in [
    ([F(3),F(5),F(7)],[(2,1,1),(2,-1,-1),(3,1,-1),(1,0,0),(3,0,1)]),
    # The familiar rational regular hexagon GL witness, all six active.
    ([F(1),F(1),F(3)],[(1,1,0),(1,F(1,2),F(1,2)),(1,F(-1,2),F(1,2)),(1,-1,0),(1,F(-1,2),F(-1,2)),(1,F(1,2),F(-1,2))])
]:
    q=g[0]; ps=[x/q for x in g[1:]]
    P,gs,m,c=clifford(ps); cliff_checks+=c
    weights=squares(q/m)
    factors=[]
    for x in xs:
        a=F(x[0]); y=list(map(F,x[1:]))
        d=dot(y,y,ps); assert a>=0 and a*a>=d
        Z=gamma(P,gs,y); assert Z*Z==asQ(d)*P
        A=asQ(a)*P+Z
        factors.append([asQ(w)*A for w in weights])
    for i,j in product(range(len(xs)),repeat=2):
        actual=sum((A*B).trace() for A,B in zip(factors[i],factors[j]))
        assert actual==asQ(dot(xs[i],xs[j],g))
        axis_pairs+=1

# Two genuinely distinct squareclasses at the active boundary.
# For each Gram, x1=(1,0,..) and x2=(0,1,..) are orthogonal of squared
# norms 1,2. They force unit axis (x1 + x2/sqrt(2))/sqrt(2), no rational direction.
assert simplify((sqrt(2)/2)**2 + 2*(F(1,2))**2)==1
assert not (sqrt(2)/2).is_Rational

def stereographic(p,d):
    p=list(map(F,p));d=list(map(F,d))
    k=-2*sum(x*y for x,y in zip(p,d))/sum(x*x for x in d)
    v=[x+k*y for x,y in zip(p,d)]
    assert sum(x*x for x in v)==sum(x*x for x in p)
    return v

two_pairs=0; strict_panels=0
for g,xs in [
    ([F(1),F(2),F(3)],[(1,0,0),(0,1,0),(1,2,1),(1,1,F(97,100)),(3,1,-1),(1,1,0)]),
    ([F(1),F(2),F(3),F(5)],[(1,0,0,0),(0,1,0,0),(1,2,1,0),(2,2,F(1,2),1),(2,1,-1,F(1,2)),(1,1,0,0)])
]:
    P,gs,m,c=clifford(g[2:]); cliff_checks+=c
    # Exact rational sphere normalization and positive coordinates. A pole
    # and rational line are used where the uniform radius would be irrational.
    if m==2:
        aa=stereographic([F(1,2),F(1,2),0,0],[-F(146447,10**6),-F(146447,10**6),F(353553,10**6),F(353553,10**6)])
        bb=[F(1,2)]*4; tt=[F(1,4)]*4
    else:
        assert m==4
        aa=[F(1,4)]*4
        bb=stereographic([F(1,2),F(1,2),0,0],[-F(146447,10**6),-F(146447,10**6),F(353553,10**6),F(353553,10**6)])
        tt=stereographic([F(1,4),F(1,4),0,0],[-F(73223,10**6),-F(73223,10**6),F(176777,10**6),F(176777,10**6)])
    for v,norm in [(aa,F(1,m)),(bb,F(2,m)),(tt,F(1,2*m))]:
        assert all(x>0 for x in v) and sum(x*x for x in v)==norm
    factors=[]
    for x in xs:
        c,d,*z=map(F,x); nn=dot(z,z,g[2:])
        assert c>=0 and d>=0
        # Exact original Lorentz criterion, no floating sqrt.
        assert nn==0 or 8*c*c*d*d>nn*nn
        Z=gamma(P,gs,z);assert Z*Z==asQ(nn)*P
        panels=[]
        for a,b,t in zip(aa,bb,tt):
            assert c*d*a*b>=t*t*nn
            if nn:strict_panels+=1
            top=(asQ(c*a)*P).row_join(asQ(t)*Z)
            bot=(asQ(t)*Z).row_join(asQ(d*b)*P)
            W=top.col_join(bot); assert W.T==W
            panels.append(W)
        factors.append(panels)
    for i,j in product(range(len(xs)),repeat=2):
        assert sum((A*B).trace() for A,B in zip(factors[i],factors[j]))==asQ(dot(xs[i],xs[j],g))
        two_pairs+=1
print('PASS',cliff_checks,'literal rational Clifford generator pairs;',axis_pairs,'rational-axis exact Gram entries;',two_pairs,'two-squareclass exact Gram entries;',strict_panels,'strict determinant panels')
