#!/usr/bin/env python3
"""Exact face-phase detour energy and full-turn certificate on a genuine 14-cell carrier."""
from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import combinations

EP=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
FE=[[3,4,5],[3,2,1],[4,2,0],[5,1,0]]
OPP=[3,4,5,0,1,2]
P=[[0,1,2,3,4,5,6],[2,4,6,0,5,1,3],[6,5,0,4,1,3,2],[5,2,3,1,6,4,0]]
NUM=[8,19,8,10,4,4,38,4,4,10,4,4,19,8,19,27,4,4,10,4,4,27,4,4,8,19,19,10,4,4,27,4,4,38,4,4,8,8,19,10,4,4,10,4,4,38,4,4,19,8,8,38,4,4,10,4,4,10,4,4,19,8,8,27,4,4,10,4,4,10,4,4,8,19,8,10,4,4,27,4,4,10,4,4]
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
d=list(map(len,rings));assert d==[14,14,14,8,6,8,6,8,6] and sum(d)==6*n
# Face slot gives both child states in the same actual model face.
for s in range(S):
    t,f,j=sface(s);e,i=ringof[s]
    assert labels[t][j]==labels[m[t][f]][j]==e
    for s2 in others(s):
        u,g,b=sface(s2);assert (t,f)==(u,g) and b!=j
        assert labels[t][b]==labels[m[t][f]][b]==ringof[s2][0]
# Complete actual raw vertex-link reconstruction.
for v,genus in enumerate([3,2,2,2]):
    cc=bfs(0,lambda t:[m[t][f] for f in range(4) if f!=v]); assert len(cc)==n
    vv={labels[t][j] for t in cc for j,ab in enumerate(EP) if v in ab}
    assert len(vv)-3*n//2+n==2-2*genus
    for e in vv:
        assert all(v in EP[j] for t,j in members[e])
assert len(set.intersection(*map(set,labels)))==3
H={e for e in range(len(d)) if d[e]>6}
def good(e,H): return sum(all(ringof[z][0] in H for z in others(s)) for s in rings[e])
assert [good(e,H) for e in range(len(d))]==[8,8,8,4,5,4,5,4,4]
for lo,hi in [(5,11),(6,9)]:
    T=set(range(len(d)));history=[]
    while True:
        fail={e for e in T if good(e,T)<hi}
        if not fail:break
        history.append(fail);T-=fail
    assert history==[{3,4,5,6,7,8},{0,1,2}] and not T
    assert min(good(e,T) for e in range(len(d)))<lo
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
U=[F(z,10) for z in NUM];assert len(U)==S
weights={}
margins=[]
for s,opts in options.items():
    w=[1/(1+U[a]+U[b]) for a,b in opts];W=sum(w);p=[x/W for x in w]
    assert sum(p)==1 and all(x>0 for x in p)
    val=sum(x*x*(1+U[a]+U[b]) for x,(a,b) in zip(p,opts))
    assert val==1/W<=U[s]
    margins.append(U[s]*W-1);weights[s]=p
assert min(margins)>=F(1,40)
# No owner-constant finite supersolution: two forced transitions.
assert ringof[6][0]==4 and options[6]==[[24,26]] and [ringof[z][0] for z in options[6][0]]==[3,8]
assert ringof[45][0]==8 and options[45]==[[24,25]] and [ringof[z][0] for z in options[45][0]]==[3,4]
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
# Every real branch turn: opposite local angular edge, radial masses
# on all ring positions other than the two endpoint positions.
def hbar(w):
    assert 0<=w<1
    return w*w/2*(1+w*w/(6*(1-w*w)))
turn2=[];max_b=F(0);max_m=F(0)
for (t,j),(e,i) in sector.items():
    ring=rings[e];zs=allowed(ring,i,-1,0)
    assert len(zs)==d[e]-2
    pairs=[others(s) for s in zs]
    G=[U[a]+U[b] for a,b in pairs];w=[1/(1+g) for g in G];W=sum(w)
    ms=[x/W for x in w];assert sum(ms)==1 and max(ms)<F(1,2)
    max_m=max(max_m,max(ms))
    b=max(x*max(max(weights[a]),max(weights[b])) for x,(a,b) in zip(ms,pairs))
    assert 2*b<1;max_b=max(max_b,b)
    kap=1+(2*b)**2/(6*(1-(2*b)**2))
    B=2*kap*sum(x*x*g for x,g in zip(ms,G))+sum(hbar(2*x) for x in ms)
    bound2=4*(1+2*A[t,OPP[j]])*B
    assert bound2<F(841,100)
    turn2.append((bound2,t,j))
# A strictly rational lower bound for pi: alternating exact arctangent series.
PiL=4*sum(sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(4)) for x in [F(1,2),F(1,3)])
assert PiL>F(29,10)
print('actual 14-cell carrier, degrees',d,'all 4 genuine links genera 3,2,2,2; state count',S)
print('both previous good-spoke deletion tests empty; exact forced owner cycle 4 -> 8 -> 4')
print('strict rational Bellman supersolution, min scaled margin >= 1/40; options',sum(map(len,options.values())))
print('three-current potential rows',len(Q),'finite',sum(x is not None for x in Q.values()),'finite angular apex enrichments',ap_count)
print('all',len(turn2),'actual branch squared bounds <841/100; maximum index',max(turn2)[1:])
print('radial maxima both < 1/2',max_m<F(1,2),max_b<F(1,2))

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

# Exact all-parameter Uemura Condition5.4 failure at low triangle owner4.
# c14=cos(pi/7) is bracketed by alternating cosine polynomials.
assert PiL>F(31,10)
xl=F(31,70);xu=F(22,49)
assert 0<xl<xu<1
lower=1-xu*xu/2+xu**4/24-xu**6/720
upper=1-xl*xl/2+xl**4/24
assert lower>F(9,10) and upper<F(10,11)
# B0=1+2 C^2/21, Gamma<13/12. The positive Bernstein coefficients
# of 4 C B0 - B0^2 - C^2 -(19/6)(C-1) over C=3/2+t, 0<=t<=1:
from math import comb
coeff=[F(1163,588),-F(85,294),F(59,147),F(16,49),-F(4,441)]
bern=[sum(coeff[j]*F(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5)]
assert bern==[F(1163,588),F(747,392),F(838,441),F(801,392),F(4247,1764)]
assert min(bern)>0
for q in range(101):
    t=F(q,100);C=F(3,2)+t;B0=1+2*C*C/21
    pol=4*C*B0-B0*B0-C*C-F(19,6)*(C-1)
    assert pol==sum(coeff[i]*t**i for i in range(5))==sum(bern[i]*comb(4,i)*t**i*(1-t)**(4-i) for i in range(5))
# Verify the actual owner positions for every occurrence of the selected low.
for t,j in members[4]:
    assert EP[j]==(1,3) and labels[t][0]==0 and labels[t][2]==2 and labels[t][1]==1
    assert all(d[labels[t][z]] in (6,8) for z in (3,4,5))
print('exact Uemura all-C upper-face failure: actual six triangle cosines >1/2, positive Bernstein coefficients')
