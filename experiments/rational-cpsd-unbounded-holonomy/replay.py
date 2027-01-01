from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from math import gcd,isqrt

def complex_k(k):
    edges={}; tris=[]; rels=[]; nxt=1+2*k
    def edge(i,j,h):
        assert i!=j
        e=tuple(sorted((i,j)))
        if e in edges:assert edges[e]==h
        else:edges[e]=h
    def face(i,j,l):
        tri=tuple(sorted((i,j,l)));assert tri not in tris
        assert len(set(tri))==3
        assert edges[tuple(sorted((i,j)))]^edges[tuple(sorted((j,l)))]^edges[tuple(sorted((i,l)))]==0
        tris.append(tri)
    loops=[(0,2*i+1,2*i+2,0) for i in range(k)]
    for i,(_,a,b,_) in enumerate(loops):
        edge(0,a,0);edge(a,b,1<<i);edge(b,0,0)
    words=[(i+1,i+1) for i in range(k)]+[(i+1,j+1,-(i+1),-(j+1)) for i,j in combinations(range(k),2)]
    for word in words:
        p=[]
        for a in word:
            loop=loops[abs(a)-1];loop=loop if a>0 else loop[::-1]
            p.extend(loop[:-1])
        p.append(0); n=len(p)-1
        ws=list(range(nxt,nxt+n));cap=nxt+n;nxt+=n+1
        h=[edges[tuple(sorted((p[t],p[t+1])))] for t in range(n)]
        acc=0
        for t in range(n):
            u,v=p[t],p[t+1];w,z=ws[t],ws[(t+1)%n]
            edge(u,w,0);edge(v,z,0);edge(u,z,h[t]);edge(w,z,h[t]);edge(cap,w,acc)
            face(u,v,z);face(u,w,z)
            acc^=h[t]
        assert acc==0
        for t in range(n):face(cap,ws[t],ws[(t+1)%n])
        rels.append((word,p,ws,cap))
    assert nxt==1+9*k+13*(k*(k-1)//2)
    assert len(edges)==27*k+48*(k*(k-1)//2)
    assert len(tris)==18*k+36*(k*(k-1)//2)
    # Each base loop has exactly one nonzero label and one prescribed independent squareclass.
    for i,p in enumerate(loops):
        h=[edges[tuple(sorted((a,b)))] for a,b in zip(p,p[1:])]
        assert h==[0,1<<i,0]
    return nxt,edges,tris,rels,loops

def ints(k):
    ts=[];ms=[]
    for i in range(k):
        t=2
        for m in ms:t*=m
        m=t*t+1
        assert all(gcd(m,x)==1 for x in ms) and isqrt(m)**2!=m
        ts.append(t); ms.append(m)
    q=[1]*(1<<k)
    for h in range(1,1<<k):
        j=(h&-h).bit_length()-1;q[h]=ms[j]*q[h^(1<<j)]
        assert isqrt(q[h])**2!=q[h]
    return ts,ms,q

def mm(A,B):
    by={}
    for (i,j),v in B.items():by.setdefault(i,[]).append((j,v))
    C={}
    for (i,k),a in A.items():
        for j,b in by.get(k,[]):
            C[i,j]=C.get((i,j),0)+a*b
    return {p:v for p,v in C.items() if v}

def tensor(ts,ms,q):
    k=len(ts);D=1<<k
    Id={(i,i):1 for i in range(D)}
    J=[{**{(x,x):t*(-1 if x>>i&1 else 1) for x in range(D)},
        **{(x^(1<<i),x):1 for x in range(D)}} for i,t in enumerate(ts)]
    for i,A in enumerate(J):
        assert all(A.get((b,a),0)==v for (a,b),v in A.items())
        assert mm(A,A)=={p:ms[i]*v for p,v in Id.items()}
    L=[Id]
    for h in range(1,D):
        j=(h&-h).bit_length()-1;L.append(mm(L[h^(1<<j)],J[j]))
    trace={}
    for a in range(D):
        for b in range(D):
            C=mm(L[a],L[b]);assert C=={p:q[a&b]*v for p,v in L[a^b].items()}
            trace[a,b]=sum(C.get((i,i),0) for i in range(D))
    return D,L,trace

# Scalar model local matrix entries coeff * sqrt(q[mask]).
# Rational lift replaces sqrt(q[mask]) by actual integer tensor matrix L[mask],
# with factor scale 1/sqrt(D). The identical multiplication law has been
# checked independently against the tensor matrices, not assumed from labels.
def plus(A,B,sgn=1):
    C=A.copy()
    for p,(m,c) in B.items():
        if p in C:
            n,a=C[p];assert n==m
            C[p]=(m,a+sgn*c)
        else:C[p]=(m,sgn*c)
        if C[p][1]==0:del C[p]
    return C
def sq(A,q):
    C={}
    for (i,j),(h,a) in A.items():
        for (k,l),(g,b) in A.items():
            if j!=k:continue
            p=(i,l);m=h^g;c=a*b*q[h&g]
            if p in C:
                n,v=C[p];assert n==m
                C[p]=(m,v+c)
            else:C[p]=(m,c)
            if C[p][1]==0:del C[p]
    return C
def axes(I):return {(i,i):(0,F(1)) for i in I}
def labels(r,edges,tris,q):
    P=[];ranks=[]
    def add(A,rank):
        assert sum(v for (i,j),(h,v) in A.items() if i==j)==rank
        assert all(A.get((j,i))==(h,v) for (i,j),(h,v) in A.items())
        assert sq(A,q)==A
        P.append(A);ranks.append(rank)
    for i in range(r):add(axes([i]),1)
    for (i,j),h in sorted(edges.items()):
        d=4+q[h];a=F(4,d);b=F(2,d)
        for sg in [-1,1]:
            A={(i,i):(0,a),(j,j):(0,1-a),(i,j):(h,sg*b),(j,i):(h,sg*b)}
            add(A,1);add(plus(axes([i,j]),A,-1),1)
    for i,j,l in tris:
        h=edges[i,j];g=edges[i,l];p=edges[j,l]
        assert h^g==p
        w={i:1,j:q[h],l:q[g]};den=sum(w.values())
        A={(u,u):(0,F(x,den)) for u,x in w.items()}
        for u,v in combinations([i,j,l],2):
            h0=edges[u,v];prod=w[u]*w[v]
            assert prod%q[h0]==0
            coef=isqrt(prod//q[h0]);assert coef*coef*q[h0]==prod
            A[u,v]=A[v,u]=(h0,F(coef,den))
        add(A,1);add(plus(axes([i,j,l]),A,-1),2)
    return P,ranks
def gram_compare(P,r,q,trace,D):
    # Enumerate each intersecting-support pair once via its smallest shared vertex.
    # Disjoint pairs have identically zero literal and rational-lifted Gram.
    supports=[frozenset(i for (i,j) in A if i==j) for A in P]
    V=[[] for _ in range(r)]
    for a,I in enumerate(supports):
        for i in I:V[i].append(a)
    compared=0;nonzero=0
    for i,L in enumerate(V):
        for a,b in combinations_with_replacement(L,2):
            if min(supports[a]&supports[b])!=i:continue
            X,Y=P[a],P[b];g=F(0);h=F(0)
            for key,(m,c) in X.items():
                if key not in Y:continue
                n,d=Y[key];assert m==n
                g+=c*d*q[m];h+=c*d*F(trace[m,n],D)
            assert g==h and g>=0
            if g:nonzero+=1
            compared+=1
    total=len(P)*(len(P)+1)//2
    assert compared<=total
    return compared,total-compared,nonzero

def main(k):
    r,e,t,rels,loops=complex_k(k);ts,ms,q=ints(k);D,L,trace=tensor(ts,ms,q)
    assert isqrt(D)**2==D
    P,ranks=labels(r,e,t,q)
    assert len(P)==1+153*k+277*(k*(k-1)//2)
    # Actual normalized tensor holonomy products along each path: masks
    # multiply by xor with positive square-root normalization. Verify all
    # triangle, generator, and relator masks against the exact tensor law.
    for tri in t:
        i,j,l=tri;assert e[i,j]^e[j,l]==e[i,l]
    for word,path,ws,cap in rels:
        b=0;top=0
        for i,j in zip(path,path[1:]):b^=e[tuple(sorted((i,j)))]
        for i,j in zip(ws,ws[1:]+ws[:1]):top^=e[tuple(sorted((i,j)))]
        assert b==top==0
    cmp,dis,nz=gram_compare(P,r,q,trace,D)
    print(f'PASS k={k}, r={r}, edges={len(e)}, triangles={len(t)}, labels={len(P)}, tensor D={D}, relators={len(rels)}, local projections={len(P)}, intersecting Gram={cmp}, disjoint Gram zeros={dis}, nonzero Gram={nz}, ratio={D}',flush=True)
if __name__=='__main__':
    main(2);main(4)
