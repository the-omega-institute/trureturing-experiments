#!/usr/bin/env python3
"""Exact coupled apex robust potential and literal nine-cell escape from private infinity."""
from fractions import Fraction as F
from collections import defaultdict
from random import Random
EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
RECS=[(2,1,0,2,(3,2,0,1)),(1,1,2,0,(1,0,2,3)),
      (0,0,2,2,(2,3,1,0)),(1,0,2,3,(3,2,0,1)),
      (0,3,1,3,(0,2,1,3)),(1,2,0,1,(0,2,1,3))]
SH=[-1,2,2,2,0,1]
m={}
for k in range(3):
    for (t,f,u,g,P),h in zip(RECS,SH):
        a=3*k+t;b=3*((k+h)%3)+u
        assert (a,f) not in m and (b,g) not in m and P[f]==g
        assert sum(P[i]>P[j] for i in range(4) for j in range(i+1,4))%2==1
        inv=tuple(P.index(i) for i in range(4))
        m[a,f]=(b,g,P);m[b,g]=(a,f,inv)
assert len(m)==36
for (t,f),(u,g,P) in m.items():
    t2,f2,Q=m[u,g];assert (t,f)==(t2,f2) and all(Q[P[i]]==i for i in range(4))
def bfs(root,adj):
    q=[root];seen={root}
    for a in q:
        for b in adj(a):
            if b not in seen:seen.add(b);q.append(b)
    return seen
assert len(bfs(0,lambda t:[m[t,f][0] for f in range(4)]))==9
def eind(a,b):return EP.index(tuple(sorted((a,b))))
def code(t,f,j):return 12*t+3*f+FE[f].index(j)
def mate(t,f,j):
    u,g,P=m[t,f];a,b=EP[j];return u,g,eind(P[a],P[b])
def key(t,f,j):return min(code(t,f,j),code(*mate(t,f,j)))
keys=sorted({key(t,f,j) for t in range(9) for f in range(4) for j in FE[f]})
assert len(keys)==54
def sid(t,f,j):return keys.index(key(t,f,j))
def decode(s):
    a=keys[s];t=a//12;f=(a//3)%4;j=FE[f][a%3];return t,f,j
def others(s):
    t,f,j=decode(s);u,g,P=m[t,f]
    out=[sid(t,f,h) for h in FE[f] if h!=j]
    assert set(out)=={sid(u,g,eind(P[a],P[b])) for h,(a,b) in enumerate(EP) if h in FE[f] and h!=j}
    return out
pairs=[others(s) for s in range(54)]
rings=[];ringof={};sector={};rows=[[-1]*6 for _ in range(9)]
for t in range(9):
    for j in range(6):
        if (t,j) in sector:continue
        f,g=[r for r in range(4) if j in FE[r]]
        f0=f;g0=g;T=t;J=j;raw=EP[j];end=list(raw);ring=[];e=len(rings)
        while True:
            assert (T,J) not in sector
            s=sid(T,f,J);assert s not in ringof
            ringof[s]=(e,len(ring));sector[T,J]=(e,len(ring));rows[T][J]=e;ring.append(s)
            u,h,P=m[T,f];end=[P[v] for v in end]
            J=eind(P[EP[J][0]],P[EP[J][1]])
            T,f,g=u,P[g],h
            if (T,J)==(t,j):break
        assert (f,g)==(f0,g0) and tuple(end)==raw
        rings.append(ring)
assert len(ringof)==len(sector)==54
d=list(map(len,rings));assert d==[24,6,6,6,6,6]
assert rows==[[0,1,2,0,3,4],[1,0,4,0,0,4],[0,5,3,0,5,0],[0,1,4,0,3,5],[1,0,5,0,0,5],[0,2,3,0,2,0],[0,1,5,0,3,2],[1,0,2,0,0,2],[0,4,3,0,4,0]]
# Actual corner graph and vertex link: each unreversed edge circuit has two ends.
def corneradj(tv):
    t,v=tv
    return [(m[t,f][0],m[t,f][2][v]) for f in range(4) if f!=v]
assert len(bfs((0,0),corneradj))==36
assert 2*len(d)-54+36==-6
options=[]
for s in range(54):
    e,i=ringof[s];r=rings[e];D=len(r)
    bad={(i+h)%D for h in range(-2,3)}
    options.append([pairs[z] for j,z in enumerate(r) if j not in bad])
assert all(len(options[s])==d[ringof[s][0]]-5 for s in range(54))

# Current-two and current-three interval options, including both actual apices.
member=[[-1]*len(r) for r in rings]
for (t,j),(e,i) in sector.items():member[e][i]=(t,j)
def child3(z,mid):
    t0,j0=mid;out=[]
    t,f,j=decode(z)
    assert t0 in (t,m[t,f][0])
    for v in others(z):
        a,b,h=decode(v)
        assert (a,b)==(t,f)
        if a==t0:out.append(6*a+h)
        else:
            a0,b0,P=m[a,b];assert a0==t0
            x,y=EP[h];out.append(6*a0+eind(P[x],P[y]))
    return tuple(out)
opts=[]
for s in range(54):
    e,i=ringof[s];r=rings[e];D=len(r)
    ap=[((i-2)%D,member[e][(i-1)%D]),((i+2)%D,member[e][(i+2)%D])]
    opts.append([(1,1,tuple(x)) for x in options[s]]+[(3,2,tuple(54+x for x in child3(r[h],mid))) for h,mid in ap])
for t in range(9):
    for j in range(6):
        e,i=sector[t,j];r=rings[e];D=len(r)
        bad={(i+h)%D for h in range(-3,3)}
        inside=[pairs[z] for h,z in enumerate(r) if h not in bad]
        ap=[((i-3)%D,member[e][(i-2)%D]),((i+2)%D,member[e][(i+2)%D])]
        opts.append([(1,1,tuple(x)) for x in inside]+[(3,2,tuple(54+x for x in child3(r[h],mid))) for h,mid in ap])
assert len(opts)==108
# Face weights depend only on actual owner degree: eta24=1/10, eta6=1.
U=[F(z,100) for z in [14,116,98,14,98,116,116,98,14,98,116,14,14,14,90,14,90,14,14,98,116,14,90,14,14,116,98,98,116,14,14,90,14,116,98,14,98,116,14,14,98,116,14,90,14,98,116,14,14,90,14,98,116,14,15,244,206,15,244,206,240,15,201,14,15,201,15,201,240,15,201,14,15,244,206,15,244,206,240,15,201,14,15,201,15,201,240,15,201,14,15,244,206,15,244,206,240,15,201,14,15,201,15,201,240,15,201,14]]
def Wcoef(o):
    b,k,(a,c)=o
    if b==1:
        assert a<54 and c<54
        return F(1),F(1),F(1)
    assert b==3 and a>=54 and c>=54
    t,j=divmod(a-54,6);t2,j2=divmod(c-54,6);assert t==t2
    ap=next(v for v in EP[j] if v in EP[j2]);u=next(v for v in EP[j] if v!=ap);v=next(x for x in EP[j2] if x!=ap);w=next(x for x in range(4) if x not in (ap,u,v))
    eta=lambda j:F(1,10) if d[rows[t][j]]==24 else F(1)
    r1=eta(eind(u,w))/eta(eind(u,v));r2=eta(eind(v,w))/eta(eind(u,v))
    return 1+r1+r2,1+r1,1+r2
def weight(o):
    b,k,l=Wcoef(o)
    return b+k*U[o[2][0]]+l*U[o[2][1]]
def policy(o):
    w=[1/weight(z) for z in o];W=sum(w);pp=[x/W for x in w]
    high=[i for i,((b,k,z),p) in enumerate(zip(o,pp)) if b==3 and p>F(1,2)]
    assert len(high)<=1
    if high:
        i=high[0];pp=[F(1,2) if j==i else F(1,2)*x/(W-w[i]) for j,x in enumerate(w)]
    assert sum(pp)==1 and all(p>0 for p in pp)
    assert all(p<=F(1,2) for p,(b,k,z) in zip(pp,o) if b==3)
    return pp
marg=[]
for s,o in enumerate(opts):
    pp=policy(o);val=sum(p*p*weight(z) for p,z in zip(pp,o));marg.append(U[s]-val)
assert min(marg)==F(220783,35177825)>F(1,200) and max(U)==F(61,25)
print('weighted face diagonal exact all 108 states slack >1/200, max U=61/25')
# Actual lifted mesh and layer expansion for nonidentity face pairings. Verify
# all option indices and shared-apex child identity without trusting a summary.
from itertools import combinations
def pairface(t,f,x):
    u,g,P=m[t,f];y=[None]*4
    for v in range(4):
        if v!=f:y[P[v]]=x[v]
    return u,g,y
def face_slot(t,j,s):
    fs=[f for f in range(4) if j in FE[f] and sid(t,f,j)==s]
    assert len(fs)==1
    return fs[0]
def initial(e):
    r=rings[e];D=len(r);out=[];ends=list(EP[member[e][0][1]])
    for i,(t,j) in enumerate(member[e]):
        assert eind(*ends)==j
        f=face_slot(t,j,r[i]);g=next(v for v in range(4) if v not in [*ends,f])
        x=[None]*4;x[ends[0]]=0;x[ends[1]]=1;x[f]=2+i;x[g]=2+(i+1)%D
        out.append((t,tuple(x)))
        u,h,P=m[t,f];assert u==member[e][(i+1)%D][0]
        ends=[P[v] for v in ends]
    assert tuple(ends)==EP[member[e][0][1]]
    return out
def mesh(tets):
    faces=defaultdict(list);edges=defaultdict(list)
    assert len(tets)==len({tuple(sorted(x)) for _,x in tets})
    for i,(t,x) in enumerate(tets):
        assert len(set(x))==4
        for f in range(4):faces[tuple(sorted(x[v] for v in range(4) if v!=f))].append((i,f))
        for j,(a,b) in enumerate(EP):edges[tuple(sorted((x[a],x[b])))].append((i,j))
    boundary=[];be=defaultdict(list);bv=defaultdict(list)
    for z,inc in faces.items():
        assert len(inc) in (1,2)
        if len(inc)==1:boundary.append(z)
        else:
            (i,f),(j,g)=inc;t,x=tets[i];u,y=tets[j]
            u0,g0,P=m[t,f]
            assert (u,g)==(u0,g0) and all(x[v]==y[P[v]] for v in range(4) if v!=f)
    for z in boundary:
        for a,b in combinations(z,2):be[a,b].append(z)
        for a in z:bv[a].append(z)
    assert all(len(v)==2 for v in be.values())
    assert set(bv)=={v for _,x in tets for v in x}
    assert len(bv)-len(be)+len(boundary)==2
    adj=defaultdict(list)
    for a,b in be.values():adj[a].append(b);adj[b].append(a)
    assert len(bfs(boundary[0],lambda v:adj[v]))==len(boundary)
    for u,fs in bv.items():
        adj=defaultdict(list)
        for f in fs:
            a,b=[v for v in f if v!=u];adj[a].append(b);adj[b].append(a)
        assert all(len(v)==2 for v in adj.values()) and len(bfs(next(iter(adj)),lambda v:adj[v]))==len(adj)
    return faces,edges,be
def interval(tets,inc):
    info=[sector[tets[i][0],j] for i,j in inc]
    e=info[0][0];assert all(x==e for x,_ in info)
    ids={i for _,i in info};D=len(rings[e]);a=len(inc);assert len(ids)==a
    start=[i for i in ids if {(i+h)%D for h in range(a)}==ids]
    assert len(start)==1
    return e,start[0]
def state(tets,inc):
    a=len(inc);e,i=interval(tets,inc)
    if a==2:return rings[e][i]
    if a==3:
        t,j=member[e][(i+1)%len(rings[e])];return 54+6*t+j
    assert a==1
    t,j=member[e][i];return 108+6*t+j
def expand(tets):
    faces,edges,be=mesh(tets);new=list(tets);nxt=max(v for _,x in tets for v in x)+1;apex={}
    for z,inc in faces.items():
        if len(inc)!=1:continue
        i,f=inc[0];t,x=tets[i];u,g,y=pairface(t,f,x);y[g]=nxt
        apex[z]=(len(new),nxt);nxt+=1;new.append((u,tuple(y)))
    records={};flips=0
    for (u,v),fs in be.items():
        inc=edges[u,v];a=len(inc);assert 1<=a<=3;e,st=interval(tets,inc);D=len(rings[e]);ring=rings[e]
        li,z0=apex[fs[0]];ri,zr=apex[fs[1]];t,x=new[li];tr,xr=new[ri]
        i0=x.index(u);i1=x.index(v);j=eind(i0,i1);assert rows[t][j]==e
        p=x.index(z0);f=next(i for i in range(4) if i not in (i0,i1,p))
        path=[(sid(t,f,j),z0,li)]
        steps=D-a-2;assert steps>=1;flips+=steps==1
        for h in range(steps):
            T,g,y=pairface(t,f,x);z=zr if h==steps-1 else nxt
            if h<steps-1:nxt+=1
            y[g]=z;new.append((T,tuple(y)))
            i0=y.index(u);i1=y.index(v);j=eind(i0,i1)
            p=y.index(z);f=next(i for i in range(4) if i not in (i0,i1,p))
            t,x=T,tuple(y)
            path.append((sid(t,f,j),z,len(new)-1))
        T,g,y=pairface(t,f,x);assert T==tr and all(y[i]==xr[i] for i in range(4) if i!=g)
        expected={ring[i] for i in range(D) if i not in {(st+h)%D for h in range(-1,a)}}
        assert {s for s,*_ in path}==expected
        records[u,v]=(state(tets,inc),path,li,ri)
    faces2,edges2,be2=mesh(new)
    # Each old edge replaced by its path choices; compare state options and
    # count actual new vertex and child edge multiplicities.
    vc=defaultdict(int);ec=defaultdict(int);actual={}
    for (u,v),(st,path,li,ri) in records.items():
        choices=[]
        for i,(s,z,_) in enumerate(path):
            b,k=(3,2) if i in (0,len(path)-1) else (1,1)
            ee=[tuple(sorted((u,z))),tuple(sorted((v,z)))];assert all(x in be2 for x in ee)
            ch=tuple(state(new,edges2[x]) for x in ee)
            assert all(x<54 for x in ch) if b==1 else all(54<=x<108 for x in ch)
            choices.append((b,k,tuple(sorted(ch))))
            vc[z]+=1
            for x in ee:ec[x]+=1
            actual.setdefault((u,v),[]).append((z,ee,(b,k,ch)))
        if st<108:
            want=[(b,k,tuple(sorted(ch))) for b,k,ch in opts[st]]
            assert sorted(want)==sorted(choices)
    assert max(vc.values())<=3 and max(ec.values())<=2
    for z,cnt in vc.items():
        if z not in {v for _,v in apex.values()}:assert cnt==1
    return new,actual,max(vc.values()),max(ec.values()),flips
# Two actual expansions of one of the two previous radial-impossible owners.
b=initial(1);b,a,v1,e1,f1=expand(b);n1=len(b);b,a,v2,e2,f2=expand(b)
print('literal nonidentity actual low-star layers',n1,len(b),'max vertex collisions',v1,v2,'max edge collisions',e1,e2,'flips',f1+f2)

# Exact coupled prefix propagation for six real turns that private class
# could not even assign finite radial flow. Use the same capped policy
# for both colors; angular initial current-one options use exact same formula.
def push(vals,actual):
    verts=defaultdict(lambda:[F(0),F(0)])
    edges=defaultdict(lambda:[F(0),F(0)])
    for ed,vec in vals.items():
        choices=actual[ed];pp=policy([o for z,ee,o in choices])
        for p,(z,ee,o) in zip(pp,choices):
            for i,x in enumerate(vec):
                verts[z][i]+=p*x
                for ed2 in ee:edges[ed2][i]+=p*x
    return verts,edges
def kap(w):
    assert 0<=w<1
    return 1+w*w/(6*(1-w*w))
def hbar(w):return w*w*kap(w)/2
def atan_bounds(x,n=40):
    assert 0<=x<1 and n%2==0
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n))
    return s,s+x**(2*n+1)/F(2*n+1)
PiL=4*sum(atan_bounds(x)[0] for x in [F(1,2),F(1,3)])
PiU=4*sum(atan_bounds(x)[1] for x in [F(1,2),F(1,3)])
assert F(31,10)<PiL<PiU<F(22,7)
def atan_upper(x):
    if x<=F(1,2):return atan_bounds(x)[1]
    if x>=2:return PiU/2-atan_bounds(1/x)[0]
    y=(x-1)/(x+1)
    return PiU/4+(atan_bounds(y)[1] if y>=0 else -atan_bounds(-y)[0])
def log_lower(x,n=60):
    r=(x-1)/(x+1);assert 0<=r<1
    return 2*sum(r**(2*i+1)/F(2*i+1) for i in range(n))
def kup(x):return x*atan_upper(x)-log_lower(1+x*x)/2
# Full all-turn rational check, weighted capped tail. All mass vectors
# below follow literal ring index order. No numerical optimization in replay.
tab24={
0:[33,33,287,180,180,287],
1:[185,52,99,185,185,294],
2:[185,185,99,52,185,294],
3:[180,180,287,33,33,287],
4:[185,185,294,185,52,99],
5:[52,185,294,185,185,99]}
tab5={
0:[99,52,185,294,185,185],
1:[287,33,33,287,180,180],
2:[294,185,52,99,185,185],
3:[294,185,185,99,52,185],
4:[287,180,180,287,33,33],
5:[99,185,185,294,185,52]}
# phi endpoint upper, choose best from exact finite rational theta menu.
def mixupper(x,q):
    if x==0:return q*q/2
    cand=[]
    for hn in range(10,96,2):
        th=F(hn,100)
        if 2*x<1-th:
            cand.append((1-th)*hbar(2*x/(1-th))+th*kup(q/th))
    return min(cand)
def sumup(vals):
    D0=10**12
    return F(sum((D0*x.numerator+x.denominator-1)//x.denominator for x in vals),D0)
turns=0;byowner=[]
for owner in range(6):
    bb=initial(owner);b1,a1,*_=expand(bb);b2,a2,*_=expand(b1)
    _,edges2,be2=mesh(b2);D=len(rings[owner]);cnt=0
    for k in range(D):
        if owner==0:
            ms=[F(0) if j in (k,(k+1)%D) else F(1,D-2) for j in range(D)];q=F(1,3)
        elif owner in (1,3):
            ms=[F((64 if j in (k,(k+1)%D) else 218) if k%2==0 else (30 if j in (k,(k+1)%D) else 235),1000) for j in range(D)]
            q=F(610 if k%2==0 else 970,1000)
        else:
            tab=tab5 if owner==5 else tab24
            ms=[F(x,1000) for x in tab[k]];q=F(634 if (owner in (2,4) and k in (0,3)) or (owner==5 and k in (1,4)) else 604,1000)
        assert sum(ms)==1
        vals={tuple(sorted((i,2+j))):[ms[j],F(0)] for i in (0,1) for j in range(D)}
        vals[tuple(sorted((2+k,2+(k+1)%D)))]=[F(0),q]
        V1,E1=push(vals,a1);V2,E2=push(E1,a2)
        assert all(2*(r+a)<1 for vset in [V1,V2] for r,a in vset.values())
        prefix=sumup(hbar(2*(r+a)) for vset in [V1,V2] for r,a in vset.values())
        root=sumup(mixupper(x,q) if j in (k,(k+1)%D) else hbar(2*x) for j,x in enumerate(ms))
        assert max(r for r,a in E2.values())<F(1,20)
        PR=sumup(U[state(b2,edges2[ed])]*r*r for ed,(r,a) in E2.items())
        PA=sumup(U[state(b2,edges2[ed])]*a*a for ed,(r,a) in E2.items())
        # every tail radial vertex <=3/40; take 1/2 area each color
        assert kap(F(3,10))*4==F(370,91)
        bound=(root+prefix+F(370,91)*PR+4*PA)/q
        assert bound<F(31,10)<PiL,(owner,k,float(bound))
        cnt+=1;turns+=1
    byowner.append(cnt);print('exact owner',owner,'all',cnt,'turns <31/10',flush=True)
assert turns==54 and byowner==[24,6,6,6,6,6]
print('all genuine nine-cell 54 turns strict <31/10, complete coupled certificate')
