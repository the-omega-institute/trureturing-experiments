from fractions import Fraction as F
from itertools import combinations,product
from hashlib import sha256
from math import isqrt
from pathlib import Path

N=4
edges=list(combinations(range(1,5),2))
marked={(1,2),(3,4)}
cycles=[(1,2,3,4),(1,2,4,3),(1,3,2,4)]
def edge(i,j):return tuple(sorted((i,j)))
def cyc_edges(f):return [edge(f[i],f[(i+1)%4]) for i in range(4)]
assert [sum(e in marked for e in cyc_edges(f)) for f in cycles]==[2,2,0]
for f in cycles[:2]:
    ce=cyc_edges(f);assert ce[0] in marked and ce[2] in marked
    assert ce[1] not in marked and ce[3] not in marked
assert all(e not in marked for e in cyc_edges(cycles[2]))
assert sum(e in marked for e in combinations((1,2,3),2))==1
# Exact noncommutative holonomy words in the real star gauge.
nonstar={(2,3):1,(2,4):2,(3,4):3}
def oriented_word(i,j):
    if 1 in (i,j):return ()
    return (nonstar[edge(i,j)]*(1 if i<j else -1),)
def prod_words(ws):
    z=[]
    for w in ws:
        for x in w:
            if z and z[-1]==-x:z.pop()
            else:z.append(x)
    return tuple(z)
words=[prod_words(oriented_word(f[i],f[(i+1)%4]) for i in reversed(range(4))) for f in cycles]
assert words==[(3,1),(-3,2),(2,-1)]
subst={1:(1,),2:(-1,),3:(-1,)}
def inv(w):return tuple(-x for x in reversed(w))
def sub(w):return prod_words(subst[x] if x>0 else inv(subst[-x]) for x in w)
# First relation C=A^-1; second B=C=A^-1; third gives A^-2=I.
assert [sub(w) for w in words]==[(),(),(-1,-1)]
assert prod_words(oriented_word(i,j) for i,j in [(3,1),(2,3),(1,2)])==(1,)

def run(q):
    q=F(q);assert q>0
    assert isqrt(q.numerator)**2!=q.numerator or isqrt(q.denominator)**2!=q.denominator
    def K(a=0,b=0):return (F(a),F(b))
    zero=K();one=K(1)
    def add(x,y):return (x[0]+y[0],x[1]+y[1])
    def neg(x):return (-x[0],-x[1])
    def sub(x,y):return add(x,neg(y))
    def mul(x,y):return (x[0]*y[0]+q*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    def scale(c,x):return (c*x[0],c*x[1])
    def sumK(xs):
        r=zero
        for x in xs:r=add(r,x)
        return r
    def positive(x):
        a,b=x
        if b==0:return a>0
        if a==0:return b>0
        if a>0 and b>0:return True
        if a<0 and b<0:return False
        return a*a>q*b*b if a>0 else q*b*b>a*a
    def tensor0():return [[zero for _ in range(N)] for _ in range(N)]
    def msum(A,B):return [[add(A[i][j],B[i][j]) for j in range(N)] for i in range(N)]
    def mscale(c,A):return [[scale(F(c),x) for x in row] for row in A]
    def mdiff(A,B):return msum(A,mscale(-1,B))
    def mmul(A,B):return [[sumK(mul(A[i][k],B[k][j]) for k in range(N) if A[i][k]!=zero and B[k][j]!=zero) for j in range(N)] for i in range(N)]
    def tr(A):return sumK(A[i][i] for i in range(N))
    def traceprod(A,B):return sumK(mul(A[i][j],B[j][i]) for i in range(N) for j in range(N) if A[i][j]!=zero and B[j][i]!=zero)
    def symmetry(A):return all(A[i][j]==A[j][i] for i in range(N) for j in range(N))
    def E(v):
        A=tensor0();A[v-1][v-1]=one;return A
    def eentry(e,c):return K(0,c) if e in marked else K(c)
    def esum(vs):
        A=tensor0()
        for v in vs:A=msum(A,E(v))
        return A
    def det3(A):
        a,b,c=A[0];d,e,f=A[1];g,h,i=A[2]
        return add(sub(mul(a,sub(mul(e,i),mul(f,h))),mul(b,sub(mul(d,i),mul(f,g)))),mul(c,sub(mul(d,h),mul(e,g))))
    Fs=[];names=[];idx={};identity=[];zero_pairs=[];proj=0
    def put(name,A,isproj=True):
        nonlocal proj
        assert symmetry(A)
        if isproj:
            assert mmul(A,A)==A
            proj+=1
        idx[name]=len(Fs);names.append(name);Fs.append(A)
    def rel(items):
        v={}
        for name,c in items:
            n=idx[name];v[n]=v.get(n,F(0))+F(c)
        v={n:c for n,c in v.items() if c}
        A=tensor0()
        for n,c in v.items():A=msum(A,mscale(c,Fs[n]))
        assert A==tensor0()
        identity.append(v)
    def pair(a,b):
        i,j=idx[a],idx[b]
        assert mmul(Fs[i],Fs[j])==tensor0()
        zero_pairs.append((i,j))
    def ax(v):return ('P',v)
    def nm(e,s):return ('edge',e,s)
    bs={};sat=0
    for v in range(1,5):put(ax(v),E(v))
    for i,j in edges:pair(ax(i),ax(j))
    for e in edges:
        i,j=e
        qe=q if e in marked else F(1)
        ae,be=(1/(1+q),1/(1+q)) if e in marked else (F(1,5),F(2,5))
        bs[e]=be
        assert 0<ae<1 and ae!=F(1,2) and be*be*qe==ae*(1-ae)
        A=tensor0();A[i-1][i-1]=K(ae);A[j-1][j-1]=K(1-ae)
        A[i-1][j-1]=A[j-1][i-1]=eentry(e,be)
        put(nm(e,1),A);put(nm(e,2),mdiff(esum(e),A))
        rel([(nm(e,1),1),(nm(e,2),1),(ax(i),-1),(ax(j),-1)])
        pair(nm(e,1),nm(e,2))
        B=tensor0();B[i-1][i-1]=K(ae);B[j-1][j-1]=K(1-ae)
        B[i-1][j-1]=B[j-1][i-1]=eentry(e,-be);put(nm(e,-1),B)
        rel([(nm(e,1),1),(nm(e,-1),1),(ax(i),-2*ae),(ax(j),-2*(1-ae))])
        Linv=msum(mscale(1/(2*ae),E(i)),mscale(1/(2*(1-ae)),E(j)))
        assert mmul(mmul(A,Linv),A)==A
        assert mmul(mmul(A,E(i)),A)==mscale(ae,A)
        assert mmul(mmul(A,E(j)),A)==mscale(1-ae,A)
        assert traceprod(A,E(i))==K(ae) and traceprod(A,A)==K(1)
        sat+=1
    c=F(1)
    while c*c*q>=1:c/=2
    while c*c*q<F(1,4):c*=2
    assert F(1,4)<=c*c*q<1
    a=(1-q*c*c)/(1+q*c*c);b=2*c/(1+q*c*c)
    assert a>0 and b>0 and a*a+q*b*b==1
    quad=0
    for f in cycles:
        es=cyc_edges(f)
        dcoeff,ecoeff=(b,a) if f!=cycles[2] else (F(3,5),F(4,5))
        vals=[dcoeff/2,ecoeff/2,-dcoeff/2,ecoeff/2]
        A=tensor0()
        for i in f:A[i-1][i-1]=K(F(1,2))
        for e,z in zip(es,vals):
            i,j=e;A[i-1][j-1]=A[j-1][i-1]=eentry(e,z)
        put(('T',f),A)
        assert tr(A)==K(2)
        # Literal bipartite O blocks in model and exact orthogonality.
        O=[[scale(2,A[i-1][j-1]) for j in (f[0],f[2])] for i in (f[1],f[3])]
        for i,j in product(range(2),repeat=2):
            assert sumK(mul(O[k][i],O[k][j]) for k in range(2))==K(int(i==j))
        terms=[(('T',f),1)]+[(ax(i),-F(1,2)) for i in f]
        for e,z in zip(es,vals):
            w=z/(2*bs[e]);terms.extend([(nm(e,1),-w),(nm(e,-1),w)])
        rel(terms)
        quad+=1
    rho=K(0,c);assert positive(sub(rho,K(F(1,8)))) and positive(sub(one,rho))
    Z=tensor0(); inds=(1,2,3)
    for i in inds:Z[i-1][i-1]=one
    Z[0][1]=Z[1][0]=rho
    Z[0][2]=Z[2][0]=Z[1][2]=Z[2][1]=K(F(3,4))
    posdet=det3([[Z[i-1][j-1] for j in inds] for i in inds])
    assert posdet==mul(sub(one,rho),sub(rho,K(F(1,8)))) and positive(posdet)
    assert positive(sub(one,mul(rho,rho)))
    Zneg=msum(Z,tensor0());Zneg[1][2]=Zneg[2][1]=K(-F(3,4))
    negdet=det3([[Zneg[i-1][j-1] for j in inds] for i in inds])
    assert negdet==neg(mul(add(one,rho),add(rho,K(F(1,8))))) and positive(neg(negdet))
    v=[F(1),F(-1),F(-3,2),F(0)]
    test=sumK(scale(v[i]*v[j],Zneg[i][j]) for i,j in product(range(N),repeat=2))
    assert test==sub(K(-F(1,4)),scale(2,rho)) and positive(neg(test))
    put(('Z',),Z,isproj=False)
    terms=[(('Z',),1)]+[(ax(i),-1) for i in inds]
    for e,coeff in [((1,2),c),((1,3),F(3,4)),((2,3),F(3,4))]:
        z=coeff/(2*bs[e]);terms.extend([(nm(e,1),-z),(nm(e,-1),z)])
    rel(terms)
    assert len(Fs)==26 and len(identity)==16 and len(zero_pairs)==12 and proj==25 and sat==6 and quad==3
    diag_data=[];edge_data=[]
    for A in Fs:
        assert all(A[i][i][1]==0 for i in range(N))
        diag_data.append([A[i][i][0] for i in range(N)])
        h=[]
        for e in edges:
            i,j=e;u,v=A[i-1][j-1]
            assert u==0 if e in marked else v==0
            h.append(v if e in marked else u)
        edge_data.append(h)
    G=[[F(0) for _ in Fs] for _ in Fs]
    nonzero=0
    for i in range(len(Fs)):
        for j in range(i,len(Fs)):
            frac=sum(x*y for x,y in zip(diag_data[i],diag_data[j]))
            frac+=2*sum((q if e in marked else 1)*x*y for e,x,y in zip(edges,edge_data[i],edge_data[j]))
            assert traceprod(Fs[i],Fs[j])==K(frac) and frac>=0
            G[i][j]=G[j][i]=frac
            nonzero+=bool(frac)
    for v in identity:
        assert sum(a*b*G[i][j] for i,a in v.items() for j,b in v.items())==0
    for i,j in zero_pairs:assert G[i][j]==0
    for i,j in product(range(N),repeat=2):assert G[i][j]==int(i==j)
    if q==2:
        assert c==F(1,2) and a==F(1,3) and b==F(2,3)
        B=[[3600*x for x in row] for row in G]
        assert all(x.denominator==1 for row in B for x in row)
        raw=''.join(','.join(str(x.numerator) for x in row)+'\n' for row in B)
        Path('/tmp/jan02-rational-cpsd-width-four-26-integer.csv').write_text(raw)
        print('q=2 integer26x26 SHA256',sha256(raw.encode()).hexdigest(),'nonzero upper',nonzero,'max',max(x for row in B for x in row))
    return (proj,len(Fs)*(len(Fs)+1)//2,len(identity),len(zero_pairs),sat,quad)
tot=[0]*6
for q in [F(2),F(3),F(5),F(1,2),F(7,3),F(11),F(17,19),F(123,7)]:
    vals=run(q);tot=[a+b for a,b in zip(tot,vals)]
print('PASS',*tot,'actual projections, upper Gram entries, linear identities, zero contacts, edge saturation panels, quadrilateral contractions; exact selectors at eight nonsquares')
