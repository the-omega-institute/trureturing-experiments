from fractions import Fraction as Q
from random import Random
from itertools import product
class C:
    def __init__(self,a=0,b=0):
        self.a,self.b=Q(a),Q(b)
    def __add__(x,y):
        if not isinstance(y,C): y=C(y)
        return C(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x): return C(-x.a,-x.b)
    def __sub__(x,y): return x+-y
    def __mul__(x,y):
        if not isinstance(y,C): y=C(y)
        return C(x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def bar(x): return C(x.a,-x.b)
    def norm(x): return x.a*x.a+x.b*x.b
    def __truediv__(x,y):
        if isinstance(y,C): return x*y.bar()/y.norm()
        return C(x.a/y,x.b/y)
    def __eq__(x,y):
        if not isinstance(y,C): y=C(y)
        return (x.a,x.b)==(y.a,y.b)
def unit(t): return C((1-t*t)/(1+t*t),2*t/(1+t*t))
def inner(x,y): return sum(a.bar()*b for a,b in zip(x,y))
def mat(v): return [[x*y.bar() for y in v] for x in v]
def aff(u,v,z,sign=1):
    return [[u[i]*u[j].bar()+v[i]*v[j].bar()+sign*(z*u[i]*v[j].bar()+z.bar()*v[i]*u[j].bar()) for j in range(3)] for i in range(3)]
def det3(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1])
def mul(H,g): return [sum(a*b for a,b in zip(row,g)) for row in H]
R=Random(20270102)
count=0
for k in range(1000):
    def sample():
        params=sorted(R.sample(range(1,30),3),reverse=True)
        a=[];b=[]
        for p in params:
            s=Q(p,31)
            av=(1-s*s)/(1+s*s);bv=2*s/(1+s*s)
            a.append(unit(Q(R.randint(1,19),23))*av)
            b.append(unit(Q(R.randint(1,19),23))*bv)
        assert all(a[i].norm()+b[i].norm()==1 for i in range(3))
        assert a[0].norm()<a[1].norm()<a[2].norm()
        return a,b
    a,b=sample();c,d=sample()
    u=[A.bar()*C0 for A,C0 in zip(a,c)]
    v=[B*D.bar() for B,D in zip(b,d)]
    w=[A.bar()*D for A,D in zip(a,d)]
    t=[B*C0.bar() for B,C0 in zip(b,c)]
    ratios=[U.norm()/V.norm() for U,V in zip(u,v)]
    assert ratios[0]<ratios[1]<ratios[2]
    delta=inner(u,u).a*inner(v,v).a-inner(u,v).norm()
    assert delta>0
    f=[(U*inner(v,v).a-V*inner(v,u))/delta for U,V in zip(u,v)]
    g=[(V*inner(u,u).a-U*inner(u,v))/delta for U,V in zip(u,v)]
    assert [inner(f,u),inner(f,v),inner(g,u),inner(g,v)]==[1,0,0,1]
    l=unit(Q(R.randint(1,19),23));z=l*l
    h=[l*U+l.bar()*V for U,V in zip(u,v)]
    j=[l*W-l.bar()*T for W,T in zip(w,t)]
    H=mat(h);J=mat(j)
    assert H==aff(u,v,z) and J==aff(w,t,z,-1)
    assert inner(f,mul(H,g))==z
    assert det3(u,v,h)==0
    assert inner(f,h).norm()==inner(g,h).norm()==1
    assert inner(f,h)*inner(g,h).bar()==z
    delta2=inner(w,w).a*inner(t,t).a-inner(w,t).norm()
    assert delta2>0
    F=[(W*inner(t,t).a-T*inner(t,w))/delta2 for W,T in zip(w,t)]
    G=[(T*inner(w,w).a-W*inner(w,t))/delta2 for W,T in zip(w,t)]
    assert [inner(F,w),inner(F,t),inner(G,w),inner(G,t)]==[1,0,0,1]
    assert det3(w,t,j)==0
    assert inner(F,j).norm()==inner(G,j).norm()==1
    assert -inner(F,j)*inner(G,j).bar()==z
    assert all(h[i].norm()+j[i].norm()==1 for i in range(3))
    z2=unit(Q(2,7))*z
    assert z2!=z and aff(u,v,z2)!=H
    # arbitrary complex nonunit recovered exactly, then unit-circle check rejects.
    bad=z*Q(3,2)
    assert inner(f,mul(aff(u,v,bad),g))==bad and bad.norm()!=1
    count+=1
# All cyclic-shift pairs yield exactly nine independent product-character pairs.
pairs={( (d-c)%3,(-d-c)%3 ) for c,d in product(range(3),repeat=2)}
assert len(pairs)==9
for c,d in product(range(3),repeat=2):
    r=(d-c)%3;s=(-d-c)%3
    assert ((r+s)*1+c*2)%3==0 and ((r-s)*1-d*2)%3==0
# Exact affine collinear profiles, including all identical-profile controls.
affine_n=equal_n=0
for a,b,c in product(range(1,10),repeat=3):
    if not a<b<c: continue
    x=[Q(i,10) for i in (a,b,c)]
    for m,n in product([Q(-1,10),Q(0),Q(1,10)], [Q(1,2),Q(1),Q(11,10)]):
        y=[m+n*X for X in x]
        if not all(0<Y<1 for Y in y):continue
        ratio=[(X/(1-X))/(Y/(1-Y)) for X,Y in zip(x,y)]
        eq=ratio[0]==ratio[1]==ratio[2]
        assert eq==(x==y)
        if eq: equal_n+=1
        affine_n+=1
# Three incident face equations have exactly two sign solutions for each RHS.
for A,B,C0 in product((-1,1),repeat=3):
    sol=[(ea,eb,ec,ed) for ea,eb,ec,ed in product((-1,1),repeat=4) if (ea*eb*ec,ea*eb*ed,ea*ec*ed)==(A,B,C0)]
    assert len(sol)==2 and all(ea==A*B*C0 for ea,_,_,_ in sol)
    assert set(sol)=={(A*B*C0,eb,A*(A*B*C0)*eb,B*(A*B*C0)*eb) for eb in (-1,1)}
print('PASS',count,'exact rational spinor panels:',count*18,'matrix entries; dual det/phase gates',count*7,'; 9 cyclic pairs;',affine_n,'affine profile controls,',equal_n,'equal-profile')
