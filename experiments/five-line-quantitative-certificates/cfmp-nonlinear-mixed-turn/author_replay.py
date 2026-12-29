#!/usr/bin/env python3
"""Exact nonlinear mixed-endpoint turn certificate and strict separation on a genuine 18-cell carrier."""
from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import combinations

EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
OPP=[3,4,5,0,1,2]
P=[[0,1,2,3,4,5,6,7,8],[5,8,0,1,7,6,2,3,4],[4,7,5,0,1,8,3,6,2],[8,6,4,2,3,0,7,1,5]]
NUM=[782,375,2073,1107,202,597,408,194,643,3725,512,642,495,356,2391,573,200,567,386,203,946,1853,501,704,764,2020,2423,981,199,579,3666,203,681,1864,522,681,489,365,2212,567,212,976,411,202,632,1870,763,669,496,365,2442,568,212,903,395,213,832,3793,768,645,834,1882,2163,969,200,579,4197,202,809,3419,499,632,714,357,2432,962,199,982,396,198,845,1861,717,665,491,353,2214,543,207,976,384,199,924,2081,768,655,516,1894,2140,576,199,594,4007,202,670,2166,512,551]
k=len(P[0]);n=2*k;S=12*k
assert all(sorted(p)==list(range(k)) for p in P)
m=[[k+P[f][t] if t<k else P[f].index(t-k) for f in range(4)] for t in range(n)]
def bfs(start,adj):
    q=[start];seen={start}
    for t in q:
        for u in adj(t):
            if u not in seen: seen.add(u);q.append(u)
    return seen
assert len(bfs(0,lambda t:m[t]))==n
for t in range(n):
    for f in range(4):
        assert m[m[t][f]][f]==t and (t<k)!=(m[t][f]<k)
# State = actual paired-face slot, indexed on positive face copy.
def sid(t,f,j):
    assert j in FE[f]
    return ((t if t<k else m[t][f])*4+f)*3+FE[f].index(j)
def sface(s):return ((s//3)//4,(s//3)%4,FE[(s//3)%4][s%3])
def others(s):return [s-s%3+r for r in range(3) if r!=s%3]
rings=[];members=[];ringof={};sector={};labels=[[-1]*6 for _ in range(n)]
# Actual edge ring traversal, not a supplied partition.
for t in range(n):
    for j in range(6):
        if (t,j) in sector:continue
        f,g=[f for f in range(4) if j in FE[f]]
        cur=t;ring=[];cells=[];e=len(rings)
        while True:
            assert (cur,j) not in sector
            s=sid(cur,f,j);assert s not in ringof
            sector[cur,j]=(e,len(ring));labels[cur][j]=e
            ringof[s]=(e,len(ring));ring.append(s);cells.append((cur,j))
            face_map={v:v for v in range(4) if v!=f}
            assert tuple(face_map[v] for v in EP[j])==EP[j]
            cur=m[cur][f];f,g=g,f
            if cur==t:break
        rings.append(ring);members.append(cells)
assert len(sector)==6*n and len(ringof)==S
d=list(map(len,rings));assert d==[10,10,18,8,12,6,8,10,6,6,6,8] and sum(d)==6*n
# Face slot gives both child states in the same actual model face.
for s in range(S):
    t,f,j=sface(s);e,i=ringof[s]
    assert labels[t][j]==labels[m[t][f]][j]==e
    for s2 in others(s):
        u,g,b=sface(s2);assert (t,f)==(u,g) and b!=j
        assert labels[t][b]==labels[m[t][f]][b]==ringof[s2][0]
# Complete actual raw vertex-link reconstruction.
for v,genus in enumerate([3,2,2,3]):
    cc=bfs(0,lambda t:[m[t][f] for f in range(4) if f!=v]); assert len(cc)==n
    vv={labels[t][j] for t in cc for j,ab in enumerate(EP) if v in ab}
    assert len(vv)-3*n//2+n==2-2*genus
    for e in vv:
        assert all(v in EP[j] for t,j in members[e])
# Actual face-phase Bellman transitions: current-two interval occupies three
# old ring positions. Interior choices exclude five positions centered at s.
def allowed(r,i,lo,hi):
    bad={(i+j)%len(r) for j in range(lo,hi+1)}
    return [s for j,s in enumerate(r) if j not in bad]
options={}
for s,(e,i) in ringof.items():
    options[s]=[others(z) for z in allowed(rings[e],i,-2,2)]
    assert len(options[s])==d[e]-5
# Exact rational strict supersolution and optimal split weights.
U=[F(z,1000) for z in NUM];assert len(U)==S
weights={}
margins=[]
for s,opts in options.items():
    w=[1/(1+U[a]+U[b]) for a,b in opts];W=sum(w);p=[x/W for x in w]
    assert sum(p)==1 and all(x>0 for x in p)
    val=sum(x*x*(1+U[a]+U[b]) for x,(a,b) in zip(p,opts))
    assert val==1/W<=U[s]
    margins.append(U[s]*W-1);weights[s]=p
assert min(margins)>=F(1,500)
# Exact three-current costs: middle local tetra sector t,j; old interval
# contains it and the neighboring sectors. Six positions excluded.
Q={}
for (t,j),(e,i) in sector.items():
    zs=allowed(rings[e],i,-3,2)
    assert len(zs)==d[e]-6
    W=sum(1/(1+U[a]+U[b]) for z in zs for a,b in [others(z)])
    Q[t,j]=1/W if W else None
# Initial angular cost: current-one sector. Interior choices omit both
# old positions and two apices; apex children use the adjacent middle tetra.
A={};ap_count=0
for (t,j),(e,i) in sector.items():
    ring=rings[e];D=len(ring);opts=allowed(ring,i,-2,1)
    assert len(opts)==D-4
    W=sum(1/(1+U[a]+U[b]) for z in opts for a,b in [others(z)])
    for index,mid in [((i-2)%D,members[e][(i-1)%D][0]),((i+1)%D,members[e][(i+1)%D][0])]:
        z=ring[index];tf,f,j0=sface(z)
        assert j0==j and mid in (tf,m[tf][f])
        aa,bb=[Q[mid,sface(q)[2]] for q in others(z)]
        if aa is not None and bb is not None:
            W+=1/(1+aa+bb);ap_count+=1
    assert W>0
    A[t,j]=1/W

# The previous #1538 bound is impossible even after deleting all corrections:
# exact rounded-down iteration gives L <= E* and no U can improve below L.
L=[F(0)]*S
for _ in range(100):
    lower=[]
    for s in range(S):
        x=1/sum(1/(1+L[a]+L[b]) for a,b in options[s])
        lower.append(F((10000*x.numerator)//x.denominator,10000))
    assert all(a<=b for a,b in zip(L,lower))
    L=lower
def potentials(V):
    q={}
    for (t,j),(e,i) in sector.items():
        W=sum(1/(1+V[a]+V[b]) for z in allowed(rings[e],i,-3,2) for a,b in [others(z)])
        q[t,j]=1/W if W else None
    a={}
    for (t,j),(e,i) in sector.items():
        ring=rings[e];D=len(ring)
        W=sum(1/(1+V[u]+V[v]) for z in allowed(ring,i,-2,1) for u,v in [others(z)])
        for index,mid in [((i-2)%D,members[e][(i-1)%D][0]),((i+1)%D,members[e][(i+1)%D][0])]:
            aa,bb=[q[mid,sface(s)[2]] for s in others(ring[index])]
            if aa is not None and bb is not None:W+=1/(1+aa+bb)
        a[t,j]=1/W
    return a
LA=potentials(L)
t,j=divmod(70,6);e,i=sector[t,j];assert d[e]==6
W=sum(1/(1+L[a]+L[b]) for z in allowed(rings[e],i,-1,0) for a,b in [others(z)])
old_lower2=8*(1+2*LA[t,OPP[j]])/W
assert old_lower2>F(99,10)>F(22,7)**2
# Certified bounds for pi from Machin's addition identity.
def atan_bounds(x,n=40):
    assert 0<=x<1 and n%2==0
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n))
    return s,s+x**(2*n+1)/F(2*n+1)
PiL=4*sum(atan_bounds(x)[0] for x in [F(1,2),F(1,3)])
PiU=4*sum(atan_bounds(x)[1] for x in [F(1,2),F(1,3)])
assert F(31,10)<PiL<PiU<F(22,7)
def atan_upper(x):
    assert x>=0
    if x<=F(1,2):return atan_bounds(x)[1]
    if x>=2:return PiU/2-atan_bounds(1/x)[0]
    y=(x-1)/(x+1)
    return PiU/4+(atan_bounds(y)[1] if y>=0 else -atan_bounds(-y)[0])
def log_lower(x,n=60):
    assert x>=1
    r=(x-1)/(x+1)
    return 2*sum(r**(2*i+1)/F(2*i+1) for i in range(n))
def kup(x):
    return x*atan_upper(x)-log_lower(1+x*x)/2
def hbar(w):
    assert 0<=w<1
    return w*w/2*(1+w*w/(6*(1-w*w)))
def kap(w):
    assert 0<=w<1
    return 1+w*w/(6*(1-w*w))
def rad(m,s):
    return 2*m*m*U[s]*kap(2*m*max(weights[s]))
# Six sectors use common endpoint masses and split G upper bound.
# Entry is (physical sector index, q numerator /1000, masses /10000,
# theta /100 for mixed endpoints, zero elsewhere).
J=[[70,773,[508,1096,1515,2676,1394,2811],[84,68,0,0,0,0]],[52,821,[1361,1064,562,2727,1423,2863],[0,70,83,0,0,0]],[106,830,[1354,2866,546,968,1416,2850],[0,0,83,72,0,0]],[88,845,[1359,2874,1544,2724,491,1008],[0,0,0,0,85,71]],[16,840,[468,2863,1537,2712,1415,1005],[86,0,0,0,0,71]],[34,837,[1348,2853,1532,942,487,2838],[0,0,0,73,85,0]]]
J={row[0]:row[1:] for row in J}
old_good=0;new_good=0;max_old=F(0);max_new=F(0)
for (t,j),(e,i) in sector.items():
    s=6*t+j;ring=rings[e];D=len(ring)
    angle=A[t,OPP[j]]
    if s not in J:
        zs=allowed(ring,i,-1,0);pairs=[others(z) for z in zs]
        ww=[1/(1+U[a]+U[b]) for a,b in pairs];W=sum(ww);ms=[w/W for w in ww]
        assert max(ms)<F(1,2) and sum(ms)==1
        B=sum(hbar(2*x)+sum(rad(x,v) for v in pair) for x,pair in zip(ms,pairs))
        v=4*(1+2*angle)*B
        assert v<F(9);max_old=max(max_old,v);old_good+=1
    else:
        qn,mn,tn=J[s];q=F(qn,1000);ms=[F(x,10000) for x in mn]
        assert len(ms)==D and sum(ms)==1 and max(ms)<F(1,2)
        gap=2*angle*q*q
        for h,z in enumerate(ring):
            x=ms[h];th=F(tn[h],100)
            gap+=sum(rad(x,v) for v in others(z))
            if h in (i,(i-1)%D):
                assert 0<th<1 and 2*x<1-th
                gap+=(1-th)*hbar(2*x/(1-th))+th*kup(q/th)
            else:
                assert th==0
                gap+=hbar(2*x)
        v=gap/q
        assert v<F(31,10)<PiL;max_new=max(max_new,v);new_good+=1
assert (old_good,new_good)==(102,6)
print('actual 18-cell carrier degrees',d,'all four genuine vertex links genera 3,2,2,3')
print('actual 108 states',sum(map(len,options.values())),'options, strict U margin >=1/500')
print('sector70 old bound squared >99/10 > (22/7)^2, all possible prior U and masses excluded')
print('102 nonendpoint sectors squared <9; 6 endpoint sectors mixed bound <31/10 < pi')
# Replay actual layered balls, including all state incidences. Every boundary
# edge is tracked by its model interval, not an abstract supplied ring graph.
EI={tuple(sorted(a)):i for i,a in enumerate(EP)}
def is_connected(nodes,adj):
    nodes=set(nodes)
    return bool(nodes) and bfs(next(iter(nodes)),lambda x:adj[x])==nodes
def sphere(tets):
    faces=defaultdict(list);edges=defaultdict(list)
    assert len(tets)==len({tuple(sorted(c)) for _,c in tets})
    for i,(t,x) in enumerate(tets):
        assert len(set(x))==4
        for f in range(4):
            z=tuple(sorted(x[v] for v in range(4) if v!=f));faces[z].append((i,f))
        for j,(u,v) in enumerate(EP):edges[tuple(sorted((x[u],x[v])))].append((i,j))
    boundary=[]
    for z,inc in faces.items():
        assert len(inc) in (1,2)
        if len(inc)==1: boundary.append(z)
        else:
            (i,f),(j,g)=inc;t,x=tets[i];u,y=tets[j]
            assert f==g and m[t][f]==u and all(x[v]==y[v] for v in range(4) if v!=f)
    be=defaultdict(list);bv=defaultdict(list)
    for z in boundary:
        for a,b in combinations(z,2):be[a,b].append(z)
        for a in z:bv[a].append(z)
    assert all(len(v)==2 for v in be.values())
    assert set(bv)=={a for _,x in tets for a in x}
    assert len(bv)-len(be)+len(boundary)==2
    adj=defaultdict(list)
    for a,b in be.values():adj[a].append(b);adj[b].append(a)
    assert is_connected(boundary,adj)
    for u,fs in bv.items():
        adj=defaultdict(list)
        for f in fs:
            a,b=[v for v in f if v!=u];adj[a].append(b);adj[b].append(a)
        assert all(len(v)==2 for v in adj.values()) and is_connected(adj,adj)
    for e,inc in edges.items():
        assert len({labels[tets[i][0]][j] for i,j in inc})==1
        if e in be:assert 1<=len(inc)<=3
    return faces,edges,be
def old_interval(tets,inc):
    info=[sector[tets[i][0],j] for i,j in inc]
    e=info[0][0]; assert all(a==e for a,_ in info)
    ids={i for _,i in info};a=len(inc);assert len(ids)==a
    start=[i for i in ids if {(i+h)%d[e] for h in range(a)}==ids]
    assert len(start)==1
    return e,start[0]
def initial(e):
    a,b=EP[members[e][0][1]];D=d[e];tets=[]
    for i,(t,j) in enumerate(members[e]):
        f=sface(rings[e][i])[1]
        g=next(v for v in range(4) if v not in (a,b,f))
        x=[None]*4;x[a]=0;x[b]=1;x[f]=2+i;x[g]=2+(i+1)%D
        tets.append((t,tuple(x)))
    return tets
def expand(tets):
    faces,edges,be=sphere(tets)
    new=list(tets);nxt=1+max(v for _,x in tets for v in x);apex={}
    for f,inc in faces.items():
        if len(inc)!=1:continue
        i,j=inc[0];t,x=tets[i];y=list(x);y[j]=nxt;nxt+=1
        apex[f]=len(new);new.append((m[t][j],tuple(y)))
    records=[];flips=0
    for (u,v),fs in be.items():
        inc=edges[u,v];a=len(inc);e,st=old_interval(tets,inc);ring=rings[e];D=d[e]
        l,r=[apex[f] for f in fs];t,x=new[l];tr,xr=new[r]
        i0=x.index(u);i1=x.index(v);j=EI[tuple(sorted((i0,i1)))]
        assert labels[t][j]==e and xr[i0]==u and xr[i1]==v
        z0=next(v for v in x if v not in fs[0]);zr=next(v for v in xr if v not in fs[1])
        w=z0;pos=x.index(w);other=next(i for i in range(4) if i not in (i0,i1,pos))
        steps=D-a-2;assert steps>=1;flips+=steps==1
        path=[(sid(t,other,j),w,t,pos,l)]
        for h in range(steps):
            t=m[t][other];z=zr if h==steps-1 else nxt
            if h<steps-1:nxt+=1
            y=[None]*4;y[i0]=u;y[i1]=v;y[pos]=w;y[other]=z
            new.append((t,tuple(y)));w=z;pos,other=other,pos
            path.append((sid(t,other,j),w,t,pos,len(new)-1))
        assert m[t][other]==tr and xr[pos]==zr
        expected=set(allowed(ring,st,-1,a-1))
        assert {s for s,*_ in path}==expected
        interiors={s for s,*_ in path[1:-1]}
        assert interiors==set(allowed(ring,st,-2,a))
        if a==2:assert {tuple(sorted(others(s))) for s in interiors}=={tuple(sorted(x)) for x in options[ring[st]]}
        if a==3:assert interiors==set(allowed(ring,(st+1)%D,-3,2))
        records.append((u,v,e,a,st,path,l,r))
    faces2,edges2,be2=sphere(new);states_checked=0;apices_checked=0
    for u,v,e,a,st,path,l,r in records:
        assert (u,v) not in be2 and len(edges2[u,v])==d[e]
        for ix,(s,z,t,pos,idx) in enumerate(path):
            for old in (u,v):
                child=tuple(sorted((old,z)));inc=edges2[child]
                assert child in be2
                if 0<ix<len(path)-1:
                    assert len(inc)==2
                    ce,cs=old_interval(new,inc)
                    assert rings[ce][cs] in others(s)
                    states_checked+=1
                else:
                    assert len(inc)==3
                    mid=l if ix==0 else r
                    ce,cs=old_interval(new,inc);mt,mx=new[mid]
                    mj=EI[tuple(sorted((mx.index(old),mx.index(z))))]
                    assert (mt,mj)==members[ce][(cs+1)%d[ce]]
                    assert s in rings[e] and ringof[s][0]==e
                    apices_checked+=1
    return new,states_checked,apices_checked,flips
allcells=allstates=allapices=allflips=0
for e in range(len(d)):
    b=initial(e)
    b,x,y,z=expand(b);allcells+=len(b);allstates+=x;allapices+=y;allflips+=z
e=d.index(6);b=initial(e);b,x1,y1,z1=expand(b);b,x2,y2,z2=expand(b)
print('all owner first layers actual spheres',len(d),allcells,'child2',allstates,'child3',allapices,'flips',allflips)
print('one low-star two layers',len(b),'child2',x1+x2,'child3',y1+y2,'flips',z1+z2)
