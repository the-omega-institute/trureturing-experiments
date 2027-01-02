#!/usr/bin/env python3
"""Exact rational complete flag Gram and majorization replay on regular checkerboard tori."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
def add(A,B):return tuple(tuple(a+b for a,b in zip(x,y))for x,y in zip(A,B))
def scale(a,M):return tuple(tuple(a*v for v in r)for r in M)
def mul(A,B):return tuple(tuple(sum(x*y for x,y in zip(r,c))for c in zip(*B))for r in A)
def tr(A):return sum(A[i][i] for i in range(len(A)))
def diag(a,b,c):return ((F(a),F(0),F(0)),(F(0),F(b),F(0)),(F(0),F(0),F(c)))
R=((F(3,5),F(-4,5),F(0)),(F(4,5),F(3,5),F(0)),(F(0),F(0),F(1)))
RT=tuple(zip(*R))
assert mul(R,RT)==diag(1,1,1)
A0=diag(2,0,0);B0=mul(mul(R,A0),RT)
A1=diag(3,1,2);B1=mul(mul(R,diag(3,1,1)),RT)
cases=[('singular',A0,B0,(F(2),F(0),F(0)),(F(2),F(0),F(0)),(F(16,5),F(4,5),F(0))),
       ('positive',A1,B1,(F(3),F(1),F(2)),(F(3),F(1),F(1)),(F(26,5),F(14,5),F(3))),
       ('zero',diag(0,0,0),diag(4,1,0),(F(0),F(0),F(0)),(F(4),F(1),F(0)),(F(4),F(1),F(0)))]
def check_eigenvalues(M,ev):
    a,b,c=ev
    assert tr(M)==a+b+c
    assert tr(mul(M,M))==a*a+b*b+c*c
    # Exact characteristic polynomial coefficient from elementary symmetric functions.
    assert tr(mul(M,mul(M,M)))==a**3+b**3+c**3
    assert min(ev)>=0
def majorized(x,y,D):
    x=sorted((v for v in x if v),reverse=True);y=sorted((v for v in y if v),reverse=True)
    assert max(len(x),len(y))<=D and sum(x)==sum(y)==1
    l=max(len(x),len(y));x+= [F(0)]*(l-len(x));y+=[F(0)]*(l-len(y))
    for i in range(l):assert sum(x[:i+1])<=sum(y[:i+1])
    return l

prefix_checks=matrix_checks=classes_checks=0
for m,n in [(4,4),(4,6),(6,8)]:
    N=m*n;Ddegree=6
    V=lambda i,j:(i%m)*n+j%n
    faces=[];C=[]
    for i,j in product(range(m),range(n)):
        a,b,c,d=V(i,j),V(i+1,j),V(i+1,j+1),V(i,j+1)
        faces.extend([(a,b,c),(a,c,d)]);C.extend([0,1])
    edges=sorted({tuple(sorted((a,b)))for f in faces for a,b in zip(f,f[1:]+f[:1])})
    full_dimension=N*len(edges)*len(faces)*3
    flags={}
    for s in (0,1):
        for j,f in enumerate(faces):
            for i,v in enumerate(f):
                e=tuple(sorted((v,f[(i+(1 if s==0 else -1))%3])))
                flags[v,e,j]=(s,3*C[j]+i)
    assert len(flags)==2*N*Ddegree
    classes=defaultdict(list);rows=defaultdict(list)
    for x,c in flags.items():
        classes[c].append(x)
        for j in range(3):rows[j,x[:j]+x[j+1:]].append(x)
    for X in classes.values():
        assert len(X)==N
        assert len({x[0] for x in X})==N
        for j in (1,2):assert len({x[j] for x in X})==len(X)
    assert len(classes)==2*Ddegree
    for X in rows.values():
        assert len(X)==2 and flags[X[0]][0]!=flags[X[1]][0]
    phases={}
    for X in classes.values():
        for q,x in enumerate(sorted(X)):phases[x]=1 if q<N//2 else -1
        ds=[phases[x]for x in X]
        assert sum(ds)==0 and sum(v*v for v in ds)==N
        # two exact eigenvectors of αJ+(1−α)ddᵀ on each color block.
        for a in [F(1),F(1,2),F(2,3),F(1,5)]:
            M=tuple(tuple(a+(1-a)*u*v for v in ds)for u in ds)
            for i,row in enumerate(M):
                assert sum(row)==a*N
                assert sum(z*d for z,d in zip(row,ds))==(1-a)*N*ds[i]
            classes_checks+=N*2
    for name,A0,B0,ea,eb,et in cases:
        T0=add(A0,B0)
        for M,ev in [(A0,ea),(B0,eb),(T0,et)]:check_eigenvalues(M,ev)
        if name!='zero':
            assert mul(A0,B0)!=mul(B0,A0)
            assert tr(mul(A0,B0))>0
        scale_factor=F(1,N*Ddegree*tr(T0))
        T=scale(scale_factor,T0);A=scale(scale_factor,A0);B=scale(scale_factor,B0)
        rho=[v/tr(T0) for v in ea+eb];sigma=[v/tr(T0) for v in et]
        fixed=tuple(v/Ddegree for v in rho for _ in range(Ddegree))
        global_=tuple(v/Ddegree for v in sigma for _ in range(Ddegree))
        prefix_checks+=majorized(fixed,global_,full_dimension)
        if name=='singular':
            assert len([v for v in fixed if v])==len([v for v in global_ if v])==2*Ddegree
            assert sorted(fixed,reverse=True)[:1]<sorted(global_,reverse=True)[:1]
        for mode in ('fixed','global'):
            side=(A,B) if mode=='fixed' else (T,diag(0,0,0))
            ev=(ea+eb) if mode=='fixed' else (et+(F(0),)*3)
            best=fixed if mode=='fixed' else global_
            for weight in (F(1),F(1,2),F(2,3),F(1,5)):
                # literal full density entries on all complete cells; invalid exactly zero
                def M(x,y,a,b):
                    if x not in flags or y not in flags or flags[x]!=flags[y]:return F(0)
                    s,c=flags[x]
                    return (weight+(1-weight)*phases[x]*phases[y])*side[s][a][b]
                assert sum(M(x,x,a,a) for x in flags for a in range(3))==1
                for j in range(3):
                    actual=defaultdict(F);groups=defaultdict(list)
                    for x in flags:groups[x[j]].append(x)
                    for X in groups.values():
                        for x,y in product(X,repeat=2):
                            for a,b in product(range(3),repeat=2):
                                q=M(x,y,a,b)
                                if q:actual[x[:j]+x[j+1:],a,y[:j]+y[j+1:],b]+=q
                                matrix_checks+=1
                    actual={k:v for k,v in actual.items() if v}
                    want={(u,a,u,b):T[a][b] for k,u in rows if k==j for a,b in product(range(3),repeat=2)if T[a][b]}
                    assert actual==want
                # Complete nonzero spectrum via the exact color block eigenvectors above and tensor-product side spec.
                lam=tuple(w*N*scale_factor*v for v in ev for _ in range(Ddegree)for w in (weight,1-weight))
                assert sum(lam)==1
                prefix_checks+=majorized(lam,best,full_dimension)
                if weight==1:assert sorted(v for v in lam if v)==sorted(v for v in best if v)
            # Exact power/rank/min-entropy identities for best, no floating logs.
            source=rho if mode=='fixed' else sigma
            assert len([v for v in best if v])==Ddegree*len([v for v in source if v])
            assert max(best)==max(source)/Ddegree
            for exponent in (2,3,4,5):
                assert sum(v**exponent for v in best)==F(Ddegree)**(1-exponent)*sum(v**exponent for v in source)
    print('torus',m,n,'N',N,'regular degree',Ddegree,'full dimension',full_dimension,'color saturation',N)
print('PASS',prefix_checks,'exact sorted prefix comparisons',matrix_checks,'actual complete side-register reduced entry summands',classes_checks,'exact color-block eigenvector entries')
