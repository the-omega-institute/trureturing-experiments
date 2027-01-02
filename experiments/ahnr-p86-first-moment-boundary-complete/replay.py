"""Exact finite controls for the analytic AHNR first-moment theorem.
Killed trace/real subgraph walks are actual finite kernels; the proof handles
the infinite stochastic kernels. Jordan separation and MTP remain analytic.
"""
from fractions import Fraction as F
from random import Random
from collections import deque
from itertools import combinations, product

R=Random(20270103)
def zeros(n,m): return [[F(0) for _ in range(m)] for _ in range(n)]
def ident(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def mul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0)) for col in zip(*B)] for row in A]
def add(A,B): return [[a+b for a,b in zip(ar,br)] for ar,br in zip(A,B)]
def sub(A,B): return [[a-b for a,b in zip(ar,br)] for ar,br in zip(A,B)]
def inv(A):
    n=len(A); X=[r[:] + q[:] for r,q in zip(A,ident(n))]
    for i in range(n):
        j=next(j for j in range(i,n) if X[j][i]); X[i],X[j]=X[j],X[i]
        a=X[i][i]; X[i]=[v/a for v in X[i]]
        for j in range(n):
            if j==i: continue
            a=X[j][i]
            if a: X[j]=[x-a*y for x,y in zip(X[j],X[i])]
    assert [r[:n] for r in X]==ident(n)
    B=[r[n:] for r in X]; assert mul(A,B)==ident(n); return B
def kernel(A,deg): return [[w/deg[i] for w in row] for i,row in enumerate(A)]
def powers(P,k):
    ans=[ident(len(P))]
    for _ in range(k): ans.append(mul(ans[-1],P))
    return ans

# Complete finite killed graph: W cycle, U outside excursion nodes, cemetery †.
# Every W,U has one true cemetery edge. No loops in original; trace may loop.
panels=rows=pairs=greens=0
for n in range(3,9):
    for trial in range(5):
        m=R.randrange(1,5); N=n+m; A=zeros(N,N); B=zeros(n,n)
        def edge(A,i,j): A[i][j]=A[j][i]=F(1)
        for i in range(n):
            edge(A,i,(i+1)%n); edge(B,i,(i+1)%n)
        for i in range(n):
            for j in range(n,N):
                if R.randrange(3): edge(A,i,j)
        # Every U has an actual edge to W and optional U-U links.
        for j in range(n,N):
            if not any(A[j][i] for i in range(n)): edge(A,j,R.randrange(n))
        for i,j in combinations(range(n,N),2):
            if R.randrange(2): edge(A,i,j)
        # The +1 is a genuine edge to one absorbing/forbidden vertex.
        d=[sum(row)+1 for row in A]
        e=[sum(row)+1 for row in B]
        H=kernel(A,d); Q=kernel(B,e)
        Hww=[r[:n] for r in H[:n]]
        Hwu=[r[n:] for r in H[:n]]
        Huw=[r[:n] for r in H[n:]]
        Huu=[r[n:] for r in H[n:]]
        P=add(Hww,mul(mul(Hwu,inv(sub(ident(m),Huu))),Huw))
        M=max(d[:n]+e); lam=max(map(sum,P)); mu=max(map(sum,Q))
        assert 0<lam<1 and 0<mu<1
        for i,j in product(range(n),repeat=2):
            assert P[i][j]>=0 and Q[i][j]>=0
            assert d[i]*P[i][j]==d[j]*P[j][i]
            assert e[i]*Q[i][j]==e[j]*Q[j][i]
            assert d[i]*P[i][j]>=B[i][j]
        assert any(P[i][i]>0 for i in range(n))
        PP=powers(P,5); QQ=powers(Q,5)
        for powerset,alpha,weights in ((PP,lam,d[:n]),(QQ,mu,e)):
            for k,Ak in enumerate(powerset):
                for i,row in enumerate(Ak):
                    assert all(weights[i]*Ak[i][j]==weights[j]*Ak[j][i] for j in range(n))
                    # Stronger density bound, then ordinary counting rows.
                    assert sum((row[j]**2/weights[j] for j in range(n)))<=alpha**(2*k)/weights[i]
                    assert sum((x*x for x in row))<=M*alpha**(2*k)
                    rows+=1
        for j,k in product(range(6),repeat=2):
            for u,w in product(range(n),repeat=2):
                overlap=sum(a*b for a,b in zip(PP[j][u],QQ[k][w]))
                assert overlap<=M*lam**j*mu**k; pairs+=1
        GP=inv(sub(ident(n),P)); GQ=inv(sub(ident(n),Q))
        for u,w in product(range(n),repeat=2):
            exact=sum(a*b for a,b in zip(GP[u],GQ[w]))
            assert exact<=M/((1-lam)*(1-mu)); greens+=1
        panels+=1
print('killed kernels:',panels,'reversible trace/subgraph panels;',rows,'exact density bounds;',pairs,'pair-time overlaps;',greens,'full Green overlaps')

# Exact Fermi coordinates in the Lorentz model diag(-,+,+).
def ch(x): return (x+1/x)/2
def sh(x): return (x-1/x)/2
def dot(x,y): return -x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
fermi=0
for _ in range(600):
    t=F(R.randrange(1,40),R.randrange(1,40))
    s=F(R.randrange(2,60),R.randrange(1,2))
    u=F(R.randrange(1,40),R.randrange(1,40))
    x=(ch(s)*ch(t),ch(s)*sh(t),sh(s))
    xt=(ch(s)*sh(t),ch(s)*ch(t),F(0))
    xs=(sh(s)*ch(t),sh(s)*sh(t),ch(s))
    assert dot(x,x)==-1 and dot(x,xt)==dot(x,xs)==0
    assert dot(xt,xt)==ch(s)**2 and dot(xs,xs)==1 and dot(xt,xs)==0
    geod=(ch(u),sh(u),F(0))
    coshd=-dot(x,geod)
    assert coshd==ch(s)*ch(t/u) and coshd>=ch(s)
    assert (coshd==ch(s))==(t==u)
    fermi+=1
for k in range(1,101):
    # exact area of unit-base outer strip up to s=log 2^k = sinh(log 2^k)
    a=sh(F(2**k)); assert a>=F(2**(k-1))-F(1,2)
    if k>1: assert a>sh(F(2**(k-1)))
print('Fermi:',fermi,'metric/projection panels; 100 exact strip-growth controls')

# Finite exact planar triangulated polygon crosscuts, rational coordinates.
def addpoint(a,b): return (a[0]+b[0],a[1]+b[1])
def scale(a,q): return (a[0]*q,a[1]*q)
def orient(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def pairs3(t): return [tuple(sorted(e)) for e in combinations(t,2)]
def graph(faces,N):
    g=[set() for _ in range(N)]
    for face in faces:
        for u,v in pairs3(face): g[u].add(v);g[v].add(u)
    return g
def shortest(g,a,b,allowed):
    prev={a:None}; q=deque([a])
    while q:
        u=q.popleft()
        if u==b:
            p=[]
            while u is not None: p.append(u);u=prev[u]
            return p[::-1]
        for v in sorted(g[u]):
            if v in allowed and v not in prev:prev[v]=u;q.append(v)
    return None
def connected(g,a,b,removed):
    if a in removed or b in removed:return False
    return shortest(g,a,b,set(range(len(g)))-removed) is not None
def strict_cross(a,b,c,d):
    return orient(a,b,c)*orient(a,b,d)<0 and orient(c,d,a)*orient(c,d,b)<0
tri=paths=seps=0
for n in range(5,13):
    for trial in range(4):
        # Parabola chain plus closing chord is a strictly convex n-gon.
        pts=[(F(i),F(i*i)) for i in range(n)]
        center=scale(tuple(map(sum,zip(*pts))),F(1,n))
        pts.append(center); faces=[(i,(i+1)%n,n) for i in range(n)]
        for _ in range(10):
            f=faces.pop(R.randrange(len(faces)));a,b,c=f; v=len(pts)
            pts.append(scale(addpoint(addpoint(pts[a],pts[b]),pts[c]),F(1,3)))
            faces.extend([(a,b,v),(b,c,v),(c,a,v)])
        assert all(orient(*(pts[i] for i in f))>0 for f in faces)
        g=graph(faces,len(pts))
        es=[(i,j) for i in range(len(g)) for j in g[i] if i<j]
        for (a,b),(c,d) in combinations(es,2):
            if len({a,b,c,d})==4: assert not strict_cross(pts[a],pts[b],pts[c],pts[d])
        for a,b in combinations(range(n),2):
            left=set(range(a+1,b)); right=set(range(n))-{a,b}-left
            if not left or not right: continue
            allowed={a,b}|set(range(n,len(pts)))
            p=shortest(g,a,b,allowed)
            assert p is not None and len(p)==len(set(p)) and all(i>=n for i in p[1:-1])
            for l,r in product(left,right):
                assert not connected(g,l,r,set(p)); seps+=1
            paths+=1
        tri+=1
print('planar crosscuts:',tri,'rational triangulated disk panels;',paths,'actual simple crosscuts;',seps,'opposite-arc disconnections')
