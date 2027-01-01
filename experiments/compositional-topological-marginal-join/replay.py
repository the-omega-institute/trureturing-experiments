from itertools import product,permutations
from collections import Counter
from math import gcd
from fractions import Fraction
from random import Random
from functools import reduce
from sympy import Matrix,zeros,eye,ZZ,kronecker_product,factorint
from sympy.matrices.normalforms import smith_normal_form

def flags(triangles):
    F=[]; c=[]
    for tri,sgn in triangles:
        for p in permutations(range(3)):
            a,b,c0=(tri[j] for j in p)
            F.append((frozenset([a]),frozenset([a,b]),frozenset([a,b,c0])))
            c.append(sgn*(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))
    assert len(F)==len(set(F))
    return F,c

def moore(m):
    T=[]
    for k in range(3*m):
        j=k%3
        a=('a',k); aa=('a',(k+1)%(3*m)); b=('b',j); bb=('b',(j+1)%3)
        T.extend([((a,aa,bb),-1),((a,bb,b),-1),((('z',0),a,aa),1)])
    return flags(T)

def facet(F):
    rows={}
    incid=[]
    for f in F:
        rr=[]
        for j in range(len(f)):
            key=(j,f[:j]+f[j+1:])
            if key not in rows: rows[key]=len(rows)
            rr.append(rows[key])
        incid.append(rr)
    A=zeros(len(rows),len(F))
    for k,rr in enumerate(incid):
        for r in rr:A[r,k]=1
    return A,rows,incid

def diag(A):
    S=smith_normal_form(A,domain=ZZ)
    return [abs(int(S[i,i])) if i<min(S.shape) else 0 for i in range(A.cols)]

def composite(AA):
    BB=[]
    for i in range(len(AA)):
        BB.append(kronecker_product(*(A if j==i else eye(A.cols) for j,A in enumerate(AA))))
    return Matrix.vstack(*BB)

def exp_profile(s,p):
    v=[]
    for a in s:
        if a==0:v.append(-1);continue
        e=0
        while a%p==0:e+=1;a//=p
        v.append(e)
    return sorted(v)

def check_diag(AA):
    ss=[diag(A) for A in AA]; S=diag(composite(AA))
    gs=[reduce(gcd,j) for j in product(*ss)]
    assert S.count(0)==gs.count(0)
    primes={2,3,5,7,11,13,17}
    for x in S+gs:
        if x>1: primes.update(factorint(x))
    for p in primes:
        assert exp_profile(S,p)==exp_profile(gs,p)
        # all finite p^a kernels: direct SNF vs multiplicative level counts
        for a in range(1,5):
            assert sum(a if j<0 else min(a,j) for j in exp_profile(S,p))==sum(
                reduce(lambda x,y:x*y,[sum(j==0 or j%(p**k)==0 for j in s) for s in ss],1)
                for k in range(1,a+1))
    # verify spectral Kronecker sum by direct Gram on actual random matrices
    A=composite(AA)
    G=sum((kronecker_product(*(B.T*B if j==i else eye(B.cols) for j,B in enumerate(AA)))
           for i in range(len(AA))),zeros(A.cols,A.cols))
    assert G==A.T*A

def literal_join_check(F1,F2):
    A1,R1,I1=facet(F1); A2,R2,I2=facet(F2)
    combined=Counter()
    for i,f in enumerate(F1):
        for j,g in enumerate(F2):
            # compare actual six literal deletion cells against expected disjoint row blocks
            z=f+g
            for k in range(6):
                if k<3:
                    literal=(k,z[:k]+z[k+1:]); expected=(0,R1[(k,f[:k]+f[k+1:])],j)
                else:
                    kk=k-3; literal=(k,z[:k]+z[k+1:]); expected=(1,i,R2[(kk,g[:kk]+g[kk+1:])])
                combined[(literal,expected)]+=1
    assert len({lit for lit,_ in combined})==len({ex for _,ex in combined})==len(combined)
    assert sum(combined.values())==6*len(F1)*len(F2)
    return sum(combined.values())

R=Random(20270102)
for k in range(50):
    AA=[]
    for _ in range(2+(k%5==0)):
        r=R.randrange(1,4); n=R.randrange(1,4)
        A=Matrix(r,n,[R.randrange(-8,9) for _ in range(r*n)])
        if k%7==0: A=2*A
        if k%11==0:A[:,n-1]=zeros(r,1)
        AA.append(A)
    check_diag(AA)
print('PASS 50 exact matrix composition SNF/Gram panels, at least 1400 finite-ring level comparisons')
F0,c0=flags([((('x',0),('x',1),('x',2)),1)])
A0,_,_=facet(F0)
check_diag([A0,A0])
literal=literal_join_check(F0,F0)
data={}
for m in (2,3,4):
    F,c=moore(m);A,_,_=facet(F)
    S=diag(A)
    assert len(S)==len(F) and S.count(m)==1 and S.count(1)==len(F)-1
    ac=A*Matrix(c)
    assert all(int(x)%m==0 for x in ac) and any(x!=0 for x in ac)
    data[m]=(F,c,A,ac)
print('PASS actual Moore Smith factors and integral boundary for m=2,3,4')
literal+=literal_join_check(data[2][0],data[3][0])
literal+=literal_join_check(data[2][0],data[2][0])
print('PASS literal joined deletion row incidences',literal)
count=0
for a,b in ((2,2),(2,3),(2,4),(3,3),(4,4)):
    F,c,A,ac=data[a];E,d,B,bd=data[b]
    g=gcd(a,b)
    for k in range(g):
        x=[Fraction(1)+Fraction(k,g)*u*v for u in c for v in d]
        assert min(x)>0
        # use actual supported row incidence and block identity to compute every margin exactly
        aa=A*Matrix([1]*len(F));bb=B*Matrix([1]*len(E))
        den=1
        for v in x:den=den*v.denominator//gcd(den,v.denominator)
        assert den==g//gcd(k,g)
        for r in range(A.rows):
            for v in d:
                M=Fraction(int(aa[r]))+Fraction(k,g)*int(ac[r])*v
                assert M.denominator==1 and M>=0
                count+=1
        for u in c:
            for r in range(B.rows):
                M=Fraction(int(bb[r]))+Fraction(k,g)*u*int(bd[r])
                assert M.denominator==1 and M>=0
                count+=1
print('PASS explicit positive composite Moore witnesses, exact integral margins',count)
