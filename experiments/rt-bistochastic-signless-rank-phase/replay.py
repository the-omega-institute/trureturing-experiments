from fractions import Fraction as F
from itertools import permutations, combinations_with_replacement, product
from collections import Counter

P=list(permutations(range(3)))
def odd(p):return sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
E=[p for p in P if not odd(p)];O=[p for p in P if odd(p)]
def matrix(e,o):
    W=[[F(0)]*3 for _ in range(3)]
    for p,w in zip(E+O,e+o):
        for i,j in enumerate(p):W[i][j]+=w
    return W
def add(X,Y):return [[x+y for x,y in zip(r,s)] for r,s in zip(X,Y)]
def mul(c,X):return [[c*x for x in r] for r in X]
def Q(W):
    z=[W[0][j]*W[1][j] for j in range(3)]
    return 2*(z[0]*z[1]+z[1]*z[2]+z[2]*z[0])-sum(x*x for x in z)
def h(W):return sum(W[0])
def check(W):
    k=h(W)
    assert k>=0 and all(x>=0 for r in W for x in r)
    assert all(sum(r)==k for r in W) and all(sum(r)==k for r in zip(*W))
def split(e,o):
    # Premise: one e is zero, all sorted, o[0]*o[1] <= e[1]*e[2], o[0]>0.
    assert e[0]==0 and o[0]>0 and o[0]*o[1]<=e[1]*e[2]
    x=F(o[0]*o[1],e[2])
    return matrix([0,x,e[2]],[o[0],o[1],0]),matrix([0,e[1]-x,0],[0,0,o[2]])
def uni_split(W):
    k=h(W); W=mul(1/k,W)
    if Q(W)==0: return W,mul(0,W)
    assert Q(W)>0
    a,b=W[0],W[1];L=[a[j]*b[j] for j in range(3)]
    assert min(L)>0
    c=(L[2]-L[0]-L[1])/2
    rx=[b[0],c*c/(L[0]*a[1]),(L[0]+c)**2/(L[0]*a[2])]
    ry=[b[j]-rx[j] for j in range(3)]
    la=sum(rx);lb=sum(ry);assert la>0 and lb>0 and la+lb==1
    X=mul(la,[a,[x/la for x in rx],[1-a[j]-rx[j]/la for j in range(3)]])
    Y=mul(lb,[a,[x/lb for x in ry],[1-a[j]-ry[j]/lb for j in range(3)]])
    return mul(k,X),mul(k,Y)
def quartic(a,b,c,d,f):
    return -(a*b)**2+2*a*b*(c*d+c*f+d*f)+4*(a+b)*c*d*f-(c*d)**2-(c*f)**2-(d*f)**2+2*c*d*f*(c+d+f)
hist=Counter();cases=Counter()
for a,b in combinations_with_replacement(range(13),2):
 for c,d,f in combinations_with_replacement(range(13),3):
    if a+b+c+d+f==0:continue
    e=[0,a,b];o=[c,d,f];W=matrix(e,o);r=Q(W)
    assert r==quartic(a,b,c,d,f);check(W);hist[(r>0)-(r<0)]+=1
    if c==0:
        X=matrix([0,a,0],[0,d,0]);Y=matrix([0,0,b],[0,0,f]);cases['facet']+=1
    elif a*b>=c*d:
        X,Y=split(e,o);cases['first']+=1
    elif (d-c)*(f-c)>=c*(a+c):
        # shifted and swapped even/odd roles: split while keeping actual labels
        x=F(c*(a+c),f-c)
        X=matrix([c,a+c,0],[0,x,f-c])
        Y=matrix([0,0,b+c],[0,d-c-x,0])
        cases['second']+=1
    else:
        # Both-fail analytic certificate and literal rational two-orthostochastic split
        assert r>=0
        aa,bb,dd,ff=map(lambda v:F(v,c),(a,b,d,f))
        u=dd*ff-dd-ff
        if u<=0:
            assert quartic(0,0,1,dd,ff)>=0
            cases['heron low']+=1
        else:
            assert u*u<aa*bb<dd
            assert quartic(u,u,1,dd,ff)==(u+1)**2*(4*dd*ff-u*u)>0
            cases['heron high']+=1
        X,Y=uni_split(W)
    check(X);check(Y)
    assert add(X,Y)==W and Q(X)==Q(Y)==0

# Independent exact facet permutation controls, all choices of omitted even and odd.
facets=0
for i,j in product(range(3),repeat=2):
    et=[k for k in range(3) if k!=i];ot=[k for k in range(3) if k!=j]
    for a,b,c,d in product(range(4),repeat=4):
        e=[0]*3;o=[0]*3;e[et[0]]=a;e[et[1]]=b;o[ot[0]]=c;o[ot[1]]=d
        assert (Q(matrix(e,o))==0)==(a*b==c*d)
        facets+=1
# All three literal positive W rank phases.
v=[1,2,3];W0=[[ (F(int(i==j))-F(2*v[i]*v[j],14))**2 for j in range(3)] for i in range(3)]
W1=[[F(1,3)]*3 for _ in range(3)];W2=mul(F(1,17),matrix([0,0,0],[1,8,8]))
assert all(min(x for r in W for x in r)>0 for W in [W0,W1,W2])
assert Q(W0)==0<Q(W1) and Q(W2)<0
print('PASS exact matrices',sum(hist.values()),dict(hist),'construction cases',dict(cases),'facet checks',facets,'literal phase controls',3)
