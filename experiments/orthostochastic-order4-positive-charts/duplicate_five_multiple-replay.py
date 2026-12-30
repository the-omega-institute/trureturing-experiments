from fractions import Fraction as F
from itertools import product
# Duplicate rows: three half-sum types, each actual constructed sign lift.
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def verify(w,u,groups):
    i,j,k,l=groups
    assert w[i]**2+w[j]**2==w[k]**2+w[l]**2==F(1,2)
    assert u[i]==u[j] and u[k]==u[l] and u[k]==u[i][::-1]
    c,s=u[i];p=[F(0)]*4;q=p.copy()
    p[i]=w[j];p[j]=-w[i];q[k]=w[l];q[l]=-w[k]
    a=[c*p[j]+s*q[j] for j in range(4)]
    b=[s*p[j]-c*q[j] for j in range(4)]
    wd=[w[t] if t in (i,j) else -w[t] for t in range(4)]
    U=[a,b,w,wd]
    assert all(dot(U[i],U[j])==(F(1,2) if i==j and i<2 else 1 if i==j else 0) for i in range(4) for j in range(4))
    # actual top rows are scaled sqrt2; square magnitudes exactly targets.
    assert all(2*a[j]**2==(1-2*w[j]**2)*u[j][0]**2 and 2*b[j]**2==(1-2*w[j]**2)*u[j][1]**2 for j in range(4))
a=(F(3,5),F(4,5));b=a[::-1]
verify((F(7,10),F(1,10),F(17,26),F(7,26)),(a,a,b,b),(0,1,2,3))
verify((F(7,10),F(1,10),F(7,10),F(1,10)),(a,b,b,a),(0,3,1,2))
verify((F(1,2),)*4,(a,b,a,b),(0,2,1,3))
# Five-pair axis support and duplicate/complement classification.
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def supp(x):return sum(v!=0 for v in x)
Vs=list(product(range(-1,2),repeat=3))
cnt=cases=[0,0,0,0]
for g in product(Vs,repeat=4):
    p={(i,j):add(g[i],g[j]) for i in range(4) for j in range(i+1,4)}
    if any(supp(w)>1 for ij,w in p.items() if ij!=(2,3)):continue
    S=tuple(sum(g[i][k] for i in range(4)) for k in range(3))
    assert supp(S)<=2
    if supp(S)==2:
        assert g[0]==g[1] or g[2]==g[3]
        cases[0]+=1
    elif supp(S)==0:
        assert supp(p[(2,3)])<=1
        cases[1]+=1
    else:
        axis=next(i for i,v in enumerate(S) if v)
        if all(v==0 for i,v in enumerate(p[(0,1)]) if i!=axis):
            assert supp(p[(2,3)])<=1
            cases[2]+=1
        else:
            C=next(i for i,v in enumerate(p[(0,1)]) if i!=axis and v)
            assert g[0][axis]+g[1][axis]==0
            assert g[0][C]==g[1][C]==-g[2][C]==-g[3][C]
            assert all(g[i][j]==0 for i in range(4) for j in range(3) if j not in (axis,C))
            cases[3]+=1
print("duplicate exact rational controls 3; five-pair finite log structure",cases)
