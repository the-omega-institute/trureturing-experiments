from itertools import combinations
from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import comb
def sphere(F):
    if F==4:return [(0,2,1),(0,1,3),(1,2,3),(2,0,3)]
    m=F//2
    return [(m,i,(i+1)%m) for i in range(m)]+[(m+1,(i+1)%m,i) for i in range(m)]
def panel(F):
    faces=sphere(F); assert len(faces)==F
    V=sorted({v for f in faces for v in f})
    rows=defaultdict(list)
    flags={}
    for j,f in enumerate(faces):
        for i in range(3):
            a,b=f[i],f[(i+1)%3]
            e=tuple(sorted((a,b)))
            for v,s in [(a,1),(b,-1)]:
                h=(v,e,j)
                flags[h]=s
                for typ,pair in [(0,(v,e)),(1,(v,j)),(2,(e,j))]:
                    rows[typ,pair].append(h)
    assert len(flags)==6*F and len(rows)==9*F
    assert Counter(flags.values())=={1:3*F,-1:3*F}
    for hlist in rows.values():
        assert len(hlist)==2 and sum(flags[h] for h in hlist)==0
    edges=sorted({h[1] for h in flags})
    assert len(edges)==3*F//2
    # Full ambient table zero mask closure, not merely an abstract incidence.
    active=set()
    for v in V:
        for e in edges:
            if (0,(v,e)) not in rows:continue
            for j in range(F):
                if (1,(v,j)) in rows and (2,(e,j)) in rows:
                    active.add((v,e,j))
    assert active==set(flags)
    adj=defaultdict(set)
    for a,b in rows.values():
        adj[a].add(b);adj[b].add(a)
    reached={next(iter(flags))};todo=list(reached)
    while todo:
        for h in adj[todo.pop()]:
            if h not in reached:reached.add(h);todo.append(h)
    assert reached==set(flags)
    assert all(len(a)==3 for a in adj.values())
    special=next(h for h,s in flags.items() if s==-1)
    base={h:(1 if s==1 else (4 if h==special else 2)) for h,s in flags.items()}
    target={r:sum(base[h] for h in hs) for r,hs in rows.items()}
    assert Counter(target.values())=={3:9*F-3,5:3}
    N=3*F; T=3*N+2; assert sum(base.values())==T
    # All row margins exactly preserved; all edge conditional determinants.
    for a in [Q(0),Q(1),Q(3,2),Q(12,7),Q(15,8),Q(2),Q(3)]:
        b=3-a;t=a-1
        x={h:base[h]+s*t for h,s in flags.items()}
        assert min(x.values())>=0 and sum(x.values())==T
        assert all(sum(x[h] for h in hs)==target[r] for r,hs in rows.items())
        for e in edges:
            ef=sorted({h[2] for h in flags if h[1]==e})
            assert len(ef)==2
            m=[[x[v,e,j] for j in ef] for v in e]
            det=m[0][0]*m[1][1]-m[0][1]*m[1][0]
            assert abs(det)==abs(8*a-15 if e==special[1] else 6*a-9)
            assert sum(map(sum,m))==(8 if e==special[1] else 6)
        assert max(abs(6*a-9),abs(8*a-15))>=Q(9,7)
    # g ascending coefficients; (y+1)g(y)=3y^N-2y-5.
    g=[-5]+[3*(-1)**(j+1) for j in range(1,N)]
    prod=[0]*(N+1)
    for j,c in enumerate(g):prod[j]+=c;prod[j+1]+=c
    assert prod==[-5,-2]+[0]*(N-2)+[3]
    rev=g[::-1]
    assert rev[0]==3 and rev[-1]==-5 and rev[0]%9 and all(c%3==0 for c in rev[:-1]) and rev[-1]%3
    def ev(y):return sum(c*y**j for j,c in enumerate(g))
    assert ev(Q(1))==-2 and ev(Q(2))>0
    # Scalar product equality in the literal cells is exactly the entropy stationarity equation.
    for y in [Q(1,2),Q(1),Q(5,4),Q(2)]:
        a=3*y/(1+y);b=3/(1+y)
        assert a+b==3
        assert (a**N-b**(N-1)*(b+2))*(1+y)**N/3**(N-1)==(1+y)*ev(y)
    print(F,len(V),len(edges),len(flags),len(rows),N-1)
for F in [4,6,8,10,12,16,24,32,64,128,256]:panel(F)
print("PASS: actual sphere flags and literal rows, signs and zero mask, seven rational fibre slices, all conditional determinants, exact reciprocal Eisenstein and four product identities per sphere.")
