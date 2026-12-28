#!/usr/bin/env python3
"""Good-spoke minimum-six criteria: exact literal quotient and first-layer checks."""
from fractions import Fraction as F
from collections import defaultdict, Counter, deque
from itertools import combinations

E = [(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
EI = {tuple(sorted(x)):i for i,x in enumerate(E)}
FE = [[j for j,(a,b) in enumerate(E) if f not in (a,b)] for f in range(4)]
CASES = [
 ([[0,1,2,3,4,5,6,7,8,9,10],[1,2,0,8,7,9,3,10,5,4,6],[4,8,7,0,3,1,9,6,10,5,2],[6,4,8,10,2,0,5,3,7,1,9]], [22,22,22,6,6,6,16,16,16], [16,16,16,5,5,5,12,12,12], [5,4,4,4], 5, 11),
 ([[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21],[11,21,13,5,17,20,7,3,19,15,4,10,8,9,12,18,6,1,0,2,16,14],[1,20,17,6,2,15,0,5,3,21,14,4,10,8,11,19,12,13,9,16,7,18],[5,7,19,2,0,10,20,11,12,6,1,14,13,3,15,16,18,8,21,17,4,9]], [38,24,38,32,38,30,6,6,20,14,12,6], [33,21,33,27,33,26,5,6,17,12,11,5], [9,9,9,9], 5, 11),
 ([[0,1,2,3,4,5,6,7,8,9,10,11],[6,7,11,0,2,4,8,10,1,5,3,9],[2,0,4,11,7,10,3,1,5,6,9,8],[9,10,3,4,0,6,1,8,2,11,7,5]], [24,24,18,14,10,24,10,14,6], [21,21,18,12,10,24,9,11,6], [5,5,5,4], 6, 9),
]

def connected(nodes, adj):
    nodes=set(nodes)
    if not nodes: return False
    q=[next(iter(nodes))]; seen=set(q)
    for x in q:
        for y in adj[x]:
            if y not in seen:
                assert y in nodes
                seen.add(y); q.append(y)
    return seen==nodes

def reconstruct(p, degrees, goods, genera, glo, ghi):
    k=len(p[0]); n=2*k
    assert all(sorted(v)==list(range(k)) for v in p)
    m=[[k+p[f][t] if t<k else p[f].index(t-k) for f in range(4)] for t in range(n)]
    assert connected(range(n),m)
    for t in range(n):
        for f in range(4):
            assert m[t][f]!=t and m[m[t][f]][f]==t and (t<k)!=(m[t][f]<k)
    labels=[[-1]*6 for _ in range(n)]; comps=[]
    for t in range(n):
        for j in range(6):
            if labels[t][j]>=0: continue
            q=[(t,j)]; labels[t][j]=len(comps)
            for a,b in q:
                for f in range(4):
                    if b not in FE[f]: continue
                    z=m[a][f]
                    if labels[z][b]<0:
                        labels[z][b]=len(comps); q.append((z,b))
                    assert labels[z][b]==len(comps)
            comps.append(q)
    assert list(map(len,comps))==degrees and sum(degrees)==6*n
    H={e for e,d in enumerate(degrees) if d>6}
    # Follow the actual alternating face circuit, with both oriented endpoints fixed.
    cycles=[]; gc=[]; gface=[]
    for e,occ in enumerate(comps):
        t,j=min(occ); f,g=[f for f in range(4) if j in FE[f]]
        a=t; seq=[]; gg=0
        while True:
            assert (a,j) not in [(x,j) for x,_ in seq]
            seq.append((a,f))
            # outgoing face f has third vertex g; paired sector has same labels
            sides=[z for z in FE[f] if z!=j]
            assert len(sides)==2
            adjgood=all(labels[a][z] in H for z in sides)
            gg+=adjgood
            b=m[a][f]
            assert all(labels[a][z]==labels[b][z] for z in FE[f])
            a=b; f,g=g,f
            if (a,f)==(t,seq[0][1]): break
        assert len(seq)==len(occ) and set((a,j) for a,_ in seq)==set(occ)
        cycles.append((j,seq)); gc.append(gg)
        total=sum(all(labels[a][z] in H for z in FE[f] if z!=j) for a,j in occ for f in range(4) if j in FE[f])
        assert total==2*gg; gface.append(total//2)
    assert gc==gface==goods
    assert all(g>=glo for g in gc) and all(gc[e]>=ghi for e in H)
    # Exact greatest-fixed-point deletion gives a passing subset.
    S=set(range(len(comps)))
    def gg(e,S):
        return sum(all(labels[a][z] in S for z in FE[f] if z!=j) for a,j in comps[e] for f in range(4) if j in FE[f])//2
    while True:
        fail={e for e in S if gg(e,S)<ghi}
        if not fail: break
        S-=fail
    assert H<=S and all(gg(e,S)>=glo for e in range(len(comps)))
    if n==24:
        S=set(range(len(comps)));deleted=[]
        while True:
            fail={e for e in S if gg(e,S)<11}
            if not fail:break
            deleted.append(fail);S-=fail
        assert deleted==[{4,6,8},{2,3,7}] and S=={0,1,5}
        assert [gg(e,S) for e in range(len(comps))]==[12,12,0,0,0,12,0,0,0]
    else:
        assert any(g<6 for g in gc) and all(degrees[e]==6 for e in range(len(comps)) if e not in H)
    # Physical vertex links: abstract corner triangles, actual edge-end vertices.
    for v,genus in enumerate(genera):
        adj={t:[m[t][f] for f in range(4) if f!=v] for t in range(n)}
        assert connected(range(n),adj)
        corners=[(t,j) for t in range(n) for j,ab in enumerate(E) if v in ab]
        V=len({labels[t][j] for t,j in corners}); Sides=3*n//2
        # Link of each surface vertex is the same verified owner ring.
        for e in {labels[t][j] for t,j in corners}:
            ring=[x for x in corners if labels[x[0]][x[1]]==e]
            assert set(ring)==set(comps[e])
        assert V-Sides+n==2-2*genus
    histogram=Counter(sum(e not in H for e in row) for row in labels)
    if n==22:
        assert histogram=={0:8,1:12,3:2}
        for t in (0,11): assert set(j for j,e in enumerate(labels[t]) if e not in H)=={3,4,5}
    elif n==44:
        assert histogram=={0:28,1:14,2:2}
        for t in (9,43): assert set(j for j,e in enumerate(labels[t]) if e not in H)=={2,4}
    else:
        assert histogram=={0:18,1:6}
    return m,labels,comps,cycles,H

def sphere_checks(tets,m,labels):
    faces=defaultdict(list); edges=defaultdict(list)
    for i,(t,c) in enumerate(tets):
        assert len(set(c))==4
        for f in range(4):
            z=tuple(sorted(c[v] for v in range(4) if v!=f)); faces[z].append((i,f))
        for j,(u,v) in enumerate(E):
            z=tuple(sorted((c[u],c[v]))); edges[z].append((i,j))
    assert len(tets)==len({tuple(sorted(c)) for _,c in tets})
    boundary=[]
    for z,inc in faces.items():
        assert len(inc) in (1,2)
        if len(inc)==1: boundary.append(z)
        else:
            (i,f),(j,g)=inc
            t,c=tets[i]; u,d=tets[j]
            assert f==g and m[t][f]==u and tuple(c[v] for v in range(4) if v!=f)==tuple(d[v] for v in range(4) if v!=g)
    be=defaultdict(list); bv=defaultdict(list)
    for z in boundary:
        for a,b in combinations(z,2): be[(a,b)].append(z)
        for a in z: bv[a].append(z)
    assert all(len(t)==2 for t in be.values())
    assert set(bv)=={x for _,c in tets for x in c}
    assert len(bv)-len(be)+len(boundary)==2
    fadj=defaultdict(list)
    for v in be.values():
        a,b=v;fadj[a].append(b);fadj[b].append(a)
    assert connected(boundary,fadj)
    # Every boundary-vertex link is a connected degree-2 cycle.
    for u,fs in bv.items():
        adj=defaultdict(list)
        for f in fs:
            a,b=[x for x in f if x!=u];adj[a].append(b);adj[b].append(a)
        assert all(len(v)==2 for v in adj.values()) and connected(adj,adj)
    for e,inc in edges.items():
        d={labels[tets[i][0]][j] for i,j in inc};assert len(d)==1
        if e in be: assert 1<=len(inc)<=3
    return faces,edges,be

def initial_ring(cycle):
    j,seq=cycle; a,b=E[j]; d=len(seq)
    tets=[]
    for i,(t,f) in enumerate(seq):
        g=next(v for v in range(4) if v not in (a,b,f))
        x=[None]*4; x[a]=0;x[b]=1;x[f]=2+i;x[g]=2+(i+1)%d
        tets.append((t,tuple(x)))
    return tets

def expansion(tets,m,labels,degrees,H,glo,ghi):
    faces,edges,be=sphere_checks(tets,m,labels)
    old_n=len(tets); new=list(tets); nxt=1+max(v for _,x in tets for v in x)
    apex={}
    for f,inc in faces.items():
        if len(inc)!=1:continue
        i,j=inc[0];t,c=tets[i]; y=list(c);y[j]=nxt;nxt+=1
        apex[f]=len(new);new.append((m[t][j],tuple(y)))
    # Each old edge has exactly two adjacent boundary faces. Complete the actual cycle.
    r1=0; detours=0
    for (u,v),fs in be.items():
        inc=edges[u,v];a=len(inc);i,j=inc[0];owner=labels[tets[i][0]][j];D=degrees[owner]
        assert 1<=a<=3 and D>=6
        l,r=[apex[f] for f in fs]
        t,c=new[l];tr,cr=new[r]
        i0=c.index(u);i1=c.index(v);j=EI[tuple(sorted((i0,i1)))]
        assert cr[i0]==u and cr[i1]==v
        z0=next(x for x in c if x not in fs[0]);zr=next(x for x in cr if x not in fs[1])
        w=z0; pos=c.index(w); other=next(i for i in range(4) if i not in (i0,i1,pos))
        steps=D-a-2; assert steps>=1
        r1+=steps==1
        path=[(t,pos,w)]
        for h in range(steps):
            t=m[t][other];z=zr if h==steps-1 else nxt
            if h<steps-1:nxt+=1
            y=[None]*4;y[i0]=u;y[i1]=v;y[pos]=w;y[other]=z
            new.append((t,tuple(y)));path.append((t,other,z));w=z;pos,other=other,pos
        assert m[t][other]==tr and cr[pos]==zr
        good=[all(labels[t][EI[tuple(sorted((i,x)))]] in H for i in (i0,i1)) for t,x,z in path]
        assert len(path)==D-a-1
        if owner in H:
            assert sum(good[1:-1])>=ghi-a-3
        if a==1:
            assert sum(good)>=glo-2
        detours+=sum(good)
    faces2,edges2,be2=sphere_checks(new,m,labels)
    for e in be:
        assert e not in be2 and len(edges2[e])==degrees[labels[tets[edges[e][0][0]][0]][edges[e][0][1]]]
    return new,r1,detours

def flow_bound(s,k):
    A=F(1,s)+F(2,s*(k-1))+F(4,s*(k-1)*(k-2));R=F(1,s*(k-2))
    w=F(2,s*k);kap=1+w*w/(6*(1-w*w));q=F(3,4)
    H=lambda x:x*x/2*(1+x*x/(6*(1-x*x)))
    O=((1+2*A)*q*q+4*kap*R+s*H(F(2,s)))/q
    # Finite recurrence and exact geometric tail.
    am=F(2,s);av=F(1,s);av+=am/(k-1);am*=F(2,k-1)
    rm=F(1,s);rv=F(0)
    for i in range(20):
        av+=am/k;am*=F(2,k);rv+=rm/k;rm*=F(2,k)
    assert av+am/(k-2)==A and rv+rm/(k-2)==R
    assert O<F(31,10)
    return A,R,kap,O
assert flow_bound(3,6)==(F(8,15),F(1,12),F(481,480),F(1081,360))
assert flow_bound(4,4)==(F(7,12),F(1,8),F(379,378),F(13595,4536))
# A classical exact alternating-atan lower bound for pi.
pi_lower=4*sum(sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(4)) for x in [F(1,2),F(1,3)])
assert pi_lower>F(31,10)
print("exact two flow-energy and turn bounds", flow_bound(3,6), flow_bound(4,4))
for p,d,g,genus,glo,ghi in CASES:
    m,lab,comp,cycles,H=reconstruct(p,d,g,genus,glo,ghi)
    total_cells=flips=good=0
    for e,cycle in enumerate(cycles):
        b=initial_ring(cycle)
        sphere_checks(b,m,lab)
        b,r1,gd=expansion(b,m,lab,d,H,glo,ghi);total_cells+=len(b);flips+=r1;good+=gd
    # A second full expansion from a degree-six initial edge checks actual a=3,
    # D=6 flips, good-spoke path counts, and all completed edge circuits.
    e=d.index(6);b=initial_ring(cycles[e]);b,r1,gd=expansion(b,m,lab,d,H,glo,ghi)
    b,r2,gd2=expansion(b,m,lab,d,H,glo,ghi)
    print("literal",len(m),"cells",len(d),"owners",d,g,"link genera",genus,
          "first-layer spheres",len(cycles),"cells",total_cells,"flips",flips,
          "good-detour count",good,"two-layer low-star cells",len(b),"flips",r1+r2,"good",gd+gd2)
