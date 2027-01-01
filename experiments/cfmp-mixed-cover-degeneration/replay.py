import sympy as s
from itertools import combinations
I=range(4)
E=list(combinations(I,2))
def comp(i,j): return tuple(k for k in I if k not in (i,j))
q,r=s.symbols('q r', positive=True)
def gram(c):
    return s.Matrix(4,4,lambda i,j: 1 if i==j else -c[comp(i,j)])
def mat_eq(A,B):
    assert all(s.simplify(z)==0 for z in A-B)
def eq(a,b): assert s.simplify(a-b)==0
def signs(A,S):
    C=A.adjugate()
    assert A.det()<0
    for i in I:
        assert (C[i,i]==0 if i in S else C[i,i]<0)
    assert all(C[i,j]>0 for i,j in E)
def hessian(A, angles_sin, v,w,S):
    # Independently derive inverse and log-cofactor tangential response,
    # canceling the determinant contribution only after the actual contraction.
    N=A.inv()
    H=s.Matrix(4,4,lambda i,j: 0 if i==j else angles_sin[comp(i,j)]*v.get(comp(i,j),0))
    dN=-N*H*N
    dlogdet=s.trace(N*H)
    tot=0
    for e in E:
        i,j=e
        wij=w.get(e,0)
        if not wij: continue
        assert i in S or j in S # zero HH angles fixed in these Hessian modes
        dlam=dlogdet+dN[i,j]/N[i,j]
        for k in (i,j):
            if k not in S: dlam-=(dlogdet+dN[k,k]/N[k,k])/2
        tot+=wij*dlam
    return s.simplify(-tot/2)
# k=1 path
C1={e:s.Rational(1,2) if 0 in e else q for e in E}
A=gram(C1)
eq(A.det(),-27*q*q/4)
N=A.inv()
eq(N[1,1],s.Rational(4,9)-1/(9*q*q))
eq(N[1,2],-s.Rational(2,9)-1/(9*q*q))
ratio=s.cancel(-N[1,2]/N[1,1])
eq(ratio,(2*q*q+1)/(4*q*q-1))
eq((ratio-1)/(ratio+1),(1-q*q)/(3*q*q))
A=A.subs(q,1);signs(A,{0})
sn1={e:s.sqrt(3)/2 if 0 in e else 0 for e in E}
v1={(0,1):1,(0,2):-1};w1={(0,2):1,(0,3):-1}
eq(hessian(A,sn1,v1,v1,{0}),-2*s.sqrt(3)/3)
eq(hessian(A,sn1,w1,w1,{0}),-2*s.sqrt(3)/3)
eq(hessian(A,sn1,v1,w1,{0}),s.sqrt(3)/3)
# k=2 c=0 a path
C2={e:1-2*r*r if e==(0,1) else 1 if e==(2,3) else r for e in E}
A=gram(C2)
eq(A.det(),-16*r*r*(1-r*r))
N=A.inv()
eq(N[0,1],-s.Rational(1,2));eq(N[0,2],-1/(4*r));eq(N[2,2],1/(4*(1-r*r)))
# exp(lambda12-2lambda13) uses actual determinant and cofactors
C=A.adjugate()
eq(C[0,1]*(-C[2,2])/(2*C[0,2]**2),r*r/(1-r*r))
a=s.symbols('a',real=True)
eq(s.diff(-s.log(s.tan(a/2)),a).subs(a,s.pi/2),-1)
A=A.subs(r,s.sqrt(2)/2);signs(A,{0,1})
sn2={e:1 if e==(0,1) else 0 if e==(2,3) else s.sqrt(2)/2 for e in E}
v0={e:1 if e==(0,1) else -s.Rational(1,2) if e!=(2,3) else 0 for e in E}
vp={(0,2):1,(0,3):-1,(1,2):1,(1,3):-1}
vm={(0,2):1,(0,3):-1,(1,2):-1,(1,3):1}
mat_eq(s.Matrix(3,3,lambda i,j:hessian(A,sn2,[v0,vp,vm][i],[v0,vp,vm][j],{0,1})),s.diag(-1,-4,-2))
# k=2 a=pi/2, c path
C3={e:0 if e==(0,1) else q if e==(2,3) else s.sqrt(2)/2 for e in E}
A=gram(C3);N=A.inv()
eq(-N[2,3]/N[2,2],1/q)
# k=3 optimizer
C4={e:s.Rational(3,4) if 0 in e else s.sqrt(2)/4 for e in E}
signs(gram(C4),{1,2,3})
# independent exact enumeration of all 63 actual masks and minimal covers
from collections import Counter
cnt=Counter()
for mask in range(1,64):
    H=[e for i,e in enumerate(E) if mask>>i&1]
    covers=[S for k in range(1,5) for S in combinations(I,k) if all(set(S)&set(e) for e in H)]
    k=len(covers[0]);cnt[k]+=1
    assert k in (1,2,3)
    assert all(any(i in S for i in e) for S in covers if len(S)==k for e in H)
assert cnt=={1:22,2:40,3:1},cnt
print('PASS exact determinants, reduced lengths, all Hessian entries, 63 edge masks:',cnt)

