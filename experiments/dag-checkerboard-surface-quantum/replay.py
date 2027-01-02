#!/usr/bin/env python3
"""Exact literal checkerboard surface flag-color and quantum full reductions."""
from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as F

def edges_of_face(f):return [tuple(sorted((a,b))) for a,b in zip(f,f[1:]+f[:1])]
def surface(faces,colors):
    # finite oriented triangular simplicial surface, dual checkerboard
    es=defaultdict(list);vs=set()
    for j,f in enumerate(faces):
        assert len(f)==3 and len(set(f))==3
        vs.update(f)
        for a,b in zip(f,f[1:]+f[:1]):es[tuple(sorted((a,b)))].append((j,a,b))
    assert len({frozenset(f) for f in faces})==len(faces)
    assert all(len(l)==2 and l[0][1:]==l[1][1:][::-1] and colors[l[0][0]]!=colors[l[1][0]] for l in es.values())
    inc=defaultdict(list)
    for j,f in enumerate(faces):
        for v in f:inc[v].append(j)
    for v,I in inc.items():
        # actual vertex link connected degree-two graph.
        link=defaultdict(set)
        for j in I:
            a,b=[x for x in faces[j] if x!=v];link[a].add(b);link[b].add(a)
        assert all(len(N)==2 for N in link.values())
        seen=set();q=[next(iter(link))]
        while q:
            x=q.pop()
            if x in seen:continue
            seen.add(x);q.extend(link[x]-seen)
        assert len(seen)==len(link)==len(I)
        assert len(I)%2==0
        assert sum(colors[j] for j in I)==len(I)//2
    D=max(map(len,inc.values()));chi=len(vs)-len(es)+len(faces)
    return vs,es,inc,D,chi

def match_color(left,right,edges,d):
    # Complete to square d-regular bipartite multigraph by dummy vertices and deficits.
    L=dict(zip(sorted(left),range(len(left))));R=dict(zip(sorted(right),range(len(right))))
    N=max(len(L),len(R));M=[defaultdict(int) for _ in range(N)]
    for a,b in edges:M[L[a]][R[b]]+=1
    rd=[d-sum(m.values()) for m in M]
    cd=[d-sum(m.get(j,0)for m in M) for j in range(N)]
    assert min(rd+cd)>=0 and sum(rd)==sum(cd)
    j=0
    for i,x in enumerate(rd):
        while x:
            while not cd[j]:j+=1
            q=min(x,cd[j]);M[i][j]+=q;x-=q;cd[j]-=q
    result={}
    for c in range(d):
        used={}
        def augment(i,seen):
            for j,val in list(M[i].items()):
                if val<=0 or j in seen:continue
                seen.add(j)
                if j not in used or augment(used[j],seen):
                    used[j]=i;return True
            return False
        for i in range(N):assert augment(i,set())
        assert len(used)==N
        for j,i in used.items():
            M[i][j]-=1
            result.setdefault((i,j),[]).append(c)
    out={(a,b):result[L[a],R[b]][0] for a,b in edges}
    for a,b in edges:
        # Original pair may also contain padding copies; choose any one actual used color.
        assert (a,b) in out
    assert len({(a,c)for (a,b),c in out.items()})==len(edges)
    assert len({(b,c)for (a,b),c in out.items()})==len(edges)
    return out

def cube_polys():
    V=list(product((-1,1),repeat=3));faces=[]
    for i in range(3):
      j,k=[q for q in range(3)if q!=i]
      for s in (-1,1):
        F0=[]
        for a,b in [(-1,-1),(1,-1),(1,1),(-1,1)]:
          x=[0]*3;x[i]=s;x[j]=a;x[k]=b;F0.append(V.index(tuple(x)))
        if ((-1)**i)*s<0:F0=F0[::-1]
        faces.append(tuple(F0))
    return faces
def polygon_subdivision(polys):
    vs=sorted(set().union(*map(set,polys)))
    edges=sorted(set(e for f in polys for e in edges_of_face(f)))
    V={v:i for i,v in enumerate(vs)};E={e:len(vs)+i for i,e in enumerate(edges)}
    J={j:len(vs)+len(edges)+j for j in range(len(polys))}
    out=[];C=[]
    for j,f in enumerate(polys):
        for a,b in zip(f,f[1:]+f[:1]):
            e=E[tuple(sorted((a,b)))]
            out += [(V[a],e,J[j]),(e,V[b],J[j])]
            C += [0,1]
    original_degree=Counter(v for e in edges for v in e)
    D=2*max(max(original_degree.values()),max(map(len,polys)),2)
    return out,C,D

def torus(m,n,tri=True):
    V=lambda i,j:(i%m)*n+j%n
    Q=[];T=[];C=[]
    for i,j in product(range(m),range(n)):
        a,b,c,d=V(i,j),V(i+1,j),V(i+1,j+1),V(i,j+1)
        Q.append((a,b,c,d));T.extend([(a,b,c),(a,c,d)]);C.extend([0,1])
    return (T,C) if tri else Q

def sum_surface(f,c,g,d):
    # Glue along oppositely colored faces, reversing boundary orientation.
    i=next(i for i,k in enumerate(c) if k==0);j=next(j for j,k in enumerate(d) if k==1)
    a=f[i];b=g[j]
    o=max(set().union(*map(set,f)))+1;mp={x:o+x for x in set().union(*map(set,g))}
    for v,w in zip(b,a[::-1]):mp[v]=w
    return [x for k,x in enumerate(f) if k!=i]+[tuple(mp[v]for v in x)for k,x in enumerate(g)if k!=j], [x for k,x in enumerate(c) if k!=i]+[x for k,x in enumerate(d)if k!=j]
def bipyramid(m):
    out=[];C=[]
    for i in range(m):
        j=(i+1)%m;out.extend([(m,i,j),(m+1,j,i)]);C.extend([i%2,1-i%2])
    return out,C

checks=0;completions=0;gramchecks=0
def verify(name,faces,C,expected=None,quantum=False):
    global checks,completions,gramchecks
    vs,es,inc,D,chi=surface(faces,C)
    assert D>=6
    if expected is not None:assert D==expected
    # Fixed orientation: positive flags are (v, next edge, face); negative previous.
    flags={}
    for s in (0,1):
        for j,f in enumerate(faces):
            for i,v in enumerate(f):
                w=f[(i+(1 if s==0 else -1))%3]
                flags[v,tuple(sorted((v,w))),j]=s
    assert len(flags)==6*len(faces)
    cols={}
    for b in (0,1):
        F0={j for j,x in enumerate(C)if x==b}
        I=[(v,j)for j in F0 for v in faces[j]]
        k=match_color(vs,F0,I,D//2)
        for key,s in flags.items():
            v,e,j=key
            if C[j]==b:cols[key]=b*(D//2)+k[v,j]
    # Check all equal-color same-orientation actual shares by indexed cliques.
    used=set();rows=defaultdict(list)
    for x,s in flags.items():
        c=cols[x]
        for j in range(3):
            k=(s,c,j,x[j]);assert k not in used;used.add(k);checks+=1
            rows[j,x[:j]+x[j+1:]].append(x)
    assert set(map(len,rows.values()))=={2}
    assert all(flags[a]!=flags[b] for a,b in rows.values())
    completions+=len(rows)
    # Actual flag adjacency connected via all valid complement rows.
    adj=defaultdict(set)
    for a,b in rows.values():adj[a].add(b);adj[b].add(a)
    seen=set();q=[next(iter(flags))]
    while q:
        x=q.pop()
        if x in seen:continue
        seen.add(x);q.extend(adj[x]-seen)
    assert len(seen)==len(flags)
    vmax=max(inc,key=lambda v:len(inc[v]))
    for s in (0,1):
        xs=[x for x,t in flags.items() if x[0]==vmax and t==s]
        assert len(xs)==D and set(map(cols.get,xs))==set(range(D))
    if quantum:
        # full physical Gram entries (invalid cells zero); rank1 A and rank2 B noncommuting.
        A=((1,0),(0,0));B=((2,1),(1,1));T=tuple(tuple(A[a][b]+B[a][b] for b in range(2))for a in range(2))
        scale=F(1,3*len(faces)*(T[0][0]+T[1][1]))
        def M(x,y,a,b):
            if x not in flags or y not in flags or (flags[x],cols[x])!=(flags[y],cols[y]):return F(0)
            return scale*(A if flags[x]==0 else B)[a][b]
        # Actual nonzero partial matrix entries computed by all pairs of supported flags sharing the deleted index.
        for j in range(3):
            actual=defaultdict(F);groups=defaultdict(list)
            for x in flags:groups[x[j]].append(x)
            for X in groups.values():
                for x,y in product(X,repeat=2):
                    for a,b in product(range(2),repeat=2):
                        actual[(x[:j]+x[j+1:],a,y[:j]+y[j+1:],b)]+=M(x,y,a,b);gramchecks+=1
            actual={k:v for k,v in actual.items()if v}
            want={(u,a,u,b):scale*T[a][b] for k,u in rows if k==j for a,b in product(range(2),repeat=2)if T[a][b]}
            assert actual==want
        assert sum(M(x,x,a,a)for x in flags for a in range(2))==1
        # each palette row active via maximal vertex; block formula rank=3D (orthogonal color sums and side ranks).
        assert len({(flags[x],cols[x])for x in flags})==2*D
    print(name,'V/E/F',len(vs),len(es),len(faces),'genus',(2-chi)//2,'Delta',D,'flags',len(flags),'rank coefficient',D)

for m in (6,8,10,20):
    f,c=bipyramid(m);verify('bipyramid'+str(m),f,c,m,quantum=(m==6))
for m,n in [(3,3),(4,5),(8,9),(12,12)]:
    f,c=torus(m,n);verify('torus'+str((m,n)),f,c,6,quantum=(m==3))
f,c=torus(4,4)
for g in range(2,6):
    f,c=sum_surface(f,c,*torus(4,4));verify('connected genus'+str(g),f,c,quantum=(g==2))
for name,poly in [('tetra',[(0,2,1),(0,1,3),(0,3,2),(1,2,3)]),('cube',cube_polys()),('square torus',torus(4,4,False)),('square torus large',torus(8,9,False))]:
    f,c,D=polygon_subdivision(poly);verify('bary '+name,f,c,D,quantum=(name=='tetra'))
print('PASS',checks,'literal shared-label checks',completions,'two-completion rows',gramchecks,'actual full side-block sum entries')
