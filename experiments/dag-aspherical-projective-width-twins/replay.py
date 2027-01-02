from collections import Counter
from itertools import permutations

def sgn(xs):
    return (-1)**sum(a>b for i,a in enumerate(xs) for b in xs[i+1:])
def oriented(out,x,c=1):
    if len(set(x))==len(x): out[tuple(sorted(x))]+=c*sgn(x)
def clean(c): return {x:v for x,v in c.items() if v}
def bd(c):
    out=Counter()
    for x,v in c.items():
        for i in range(len(x)): out[x[:i]+x[i+1:]]+=(-1)**i*v
    return clean(out)
def mk(bad):
    ng=8 if bad else 2
    # x,y and six other Higman generators, plus two free loops in bad
    ng+=2 if bad else 0
    loops=[(0,2*i+1,2*i+2,0) for i in range(ng)]
    top=[]; cells=[]; paths=[]; nv=1+2*ng
    words=[[(0,1),(1,1),(0,-1),(1,-1)]]
    if bad:
        for g in [(0,2,3,4),(1,5,6,7)]:
            for i in range(4):
                a,b=g[i],g[(i+1)%4]
                words.append([(a,1),(b,1),(a,-1),(b,-1),(b,-1)])
    for word in words:
        p=[]
        for i,d in word:
            cyc=loops[i][::d];p.extend(cyc[:-1])
        l=len(p); q=list(range(nv,nv+l)); cap=nv+l;nv+=l+1
        c=Counter()
        for i in range(l):
            j=(i+1)%l
            for tri in [(q[i],p[i],p[j]),(q[i],p[j],q[j]),(cap,q[i],q[j])]:
                oriented(c,tri);top.append(tuple(sorted(tri)))
        assert len(c)==3*l
        target=Counter()
        for i in range(l): oriented(target,(p[i],p[(i+1)%l]))
        assert bd(c)==clean(target)
        cells.append(c); paths.append(p)
    if bad:
        for i in (8,9):
            for a,b in zip(loops[i],loops[i][1:]):top.append(tuple(sorted((a,b,nv))));nv+=1
    assert len(set(top))==len(top)
    torus=cells[0];assert not bd(torus)
    # choose one torus cap face with signed coefficient +/-1 as the cochain
    mark=max(torus); sign=torus[mark]
    assert sign in (-1,1)
    coc=[{},{}]
    if not bad:
        def put(k,a,b,d):
            assert a!=b
            key=tuple(sorted((a,b))); d*=1 if a<b else -1
            assert key not in coc[k] or coc[k][key]==d
            coc[k][key]=d
        for k in range(2):
            for i in range(2):
                for j,(a,b) in enumerate(zip(loops[i],loops[i][1:])): put(k,a,b,int(i==k and j==0))
            p=paths[0]; q=list(range(5,5+len(p)));cap=q[-1]+1;acc=0
            for i,a in enumerate(p):
                j=(i+1)%len(p);b=p[j];d=coc[k][tuple(sorted((a,b)))]*(1 if a<b else -1)
                put(k,q[i],a,0);put(k,q[i],b,d);put(k,q[i],q[j],d);put(k,cap,q[i],acc);acc+=d
            assert acc==0
    return top,torus,mark,sign,words,coc

def prism(top):
    return [tuple(2*v+t for v,t in [(a,0),(b,0),(c,0),(c,1)]) for a,b,c in top]+[tuple(2*v+t for v,t in [(a,0),(b,0),(b,1),(c,1)]) for a,b,c in top]+[tuple(2*v+t for v,t in [(a,0),(a,1),(b,1),(c,1)]) for a,b,c in top]
def main(bad):
    top,y,m,s,words,coc=mk(bad);P=prism(top); assert len(P)==len(set(P))
    # actual rank-colored chain vertices are face tuples; top simplices flags
    flags=[]
    for tet in P:
        for p in permutations(tet): flags.append(tuple(tuple(sorted(p[:i])) for i in range(1,5)))
    assert len(flags)==len(set(flags));panels=Counter()
    for f in flags:
        for j in range(4):panels[f[:j]+f[j+1:]]+=1
    def exp(tr):
        vs=tuple(max(face)//2 for face in tr)
        return s*sgn(vs) if len(set(vs))==3 and tuple(sorted(vs))==m else 0
    for f in flags:assert sum((-1)**j*exp(f[:j]+f[j+1:]) for j in range(4))==0
    sy=Counter()
    for tri,v in y.items():
        for p in permutations(tuple(2*a for a in tri)):
            sy[tuple(tuple(sorted(p[:i])) for i in range(1,4))]+=v*sgn(p)
    assert not bd(sy);assert sum(v*exp(tri) for tri,v in sy.items())==1
    if not bad:
        def bit(k,a,b):
            u,v=max(a)//2,max(b)//2
            return coc[k][(u,v)] if u!=v else 0
        def cup(tr):
            a,b,c=tr;return bit(0,a,b)*bit(1,b,c)
        assert sum(v*cup(tr) for tr,v in sy.items())==1
        checked=0
        for tr in panels:
            a,b,c=tr
            for k in range(2):assert bit(k,a,b)+bit(k,b,c)==bit(k,a,c)
            # monomial Weyl multiplication: shift and clock exponent addition,
            # third component records scalar; check modulo every test order.
            for d in range(2,13):
                h=(bit(1,a,b),bit(0,a,b));j=(bit(1,b,c),bit(0,b,c))
                actual=((h[0]+j[0])%d,(h[1]+j[1])%d,h[1]*j[0]%d)
                expect=(bit(1,a,c)%d,bit(0,a,c)%d,cup(tr)%d)
                assert actual==expect;checked+=1
        print('good Weyl face controls',checked)
    # signed integer row-sign marginal map
    signed=Counter()
    for f in flags:
        for j in range(4):signed[f[:j]+f[j+1:]]+=(-1)**j
    for triple,v in panels.items():
        j=next(iter({1,2,3,4}-{len(a) for a in triple}))-1
        assert signed[triple]==(-1)**j*v
    # Actual cellular abelianization H1 and H2: rows relators, columns generators
    A=[]
    for word in words:
        row=Counter()
        for a,d in word:row[a]+=d
        A.append(row)
    assert all(A[0][i]==0 for i in range(10))
    if bad:
        assert sorted((next(i for i in range(8) if row[i]),sum(row.values())) for row in A[1:])==[(i,-1) for i in range(8)]
    print('bad' if bad else 'good',len(top),len(P),len(flags),len(panels),len(sy),'phase=1; cellular ranks',len(words)-1)
for bad in (False,True):main(bad)
# finite-dimensional Higman order argument arithmetic certificates, not exhaustive theorem
checks=0
for p in range(3,300):
    if all(p%d for d in range(2,int(p**.5)+1)):
        order=next(i for i in range(1,p) if pow(2,i,p)==1)
        assert 1<order<p;checks+=1
print('prime order controls',checks)
