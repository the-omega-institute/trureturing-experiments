# Exact supplementary replay for the all-p sharp upper/lower atlas families.
from itertools import combinations, permutations

def interval(S, order):
    idx=[i for i,a in enumerate(order) if a in S]
    return not idx or idx[-1]-idx[0]+1==len(idx)

def has_bottom_order(B, S):
    restricted=[b & S for b in B]
    return any(all(interval(C, order) for C in restricted)
               for order in permutations(sorted(S)))

def map_points(n, B, order):
    m=len(B); L=m+2
    positions={a:i+1 for i,a in enumerate(order)}
    rest=[a for a in range(n) if a not in positions]
    pts={a:(L*i,-L*i) for a,i in positions.items()}
    for h,a in enumerate(rest):
        pts[a]=(-L*(n+m+2)+h,-L*(n+m+2)-h)
    C=[b & positions.keys() for b in B]
    bounds={j:(min(positions[a] for a in c),max(positions[a] for a in c))
            for j,c in enumerate(C) if c}
    assert all(interval(c,order) for c in C)
    xr={j:r+1 for r,j in enumerate(sorted(bounds,key=lambda j:(bounds[j][1],bounds[j][0],j)))}
    yr={j:r+1 for r,j in enumerate(sorted(bounds,key=lambda j:(-bounds[j][0],-bounds[j][1],-j)))}
    empty=[j for j,c in enumerate(C) if not c]
    for j,(l,r) in bounds.items():
        pts[n+j]=(L*r+xr[j],-L*l+yr[j])
    for h,j in enumerate(empty):
        pts[n+j]=(-L*(m+1)+h,L*(len(order)+m+1)-h)
    assert len(set(pts.values()))==n+m
    want=[{i}|({n+j for j,b in enumerate(B) if i in b} if i<n else set()) for i in range(n+m)]
    actual=[{j for j in pts if all(x<=y for x,y in zip(pts[i],pts[j]))} for i in range(n+m)]
    assert all(want[i] <= actual[i] for i in range(n+m))
    tight={i for i in pts if want[i]==actual[i]}
    # Use independent set subtraction rather than endpoint ranks for eligible tops.
    eligible={n+j for j,c in enumerate(C) if not c or
              all(not c<=d or interval(d-c,order) for d in C)}
    assert set(order)<=tight and eligible==tight & set(range(n,n+m))
    return tight,eligible,n+m

def strict_family(p):
    groups=[frozenset((3*i,3*i+1,3*i+2)) for i in range(p)]
    B=[]
    for a,b,c in map(sorted,groups):
        B.extend(map(frozenset,((a,b),(b,c),(a,b,c))))
    B.extend(frozenset((a,b)) for a,b in combinations(range(3*p),2) if a//3!=b//3)
    B.append(frozenset(3*i+1 for i in range(p)))
    return groups,B

triples=fours=charts=points=0
for p in range(1,9):
    groups,B=strict_family(p); n=3*p; special=n+len(B)-1
    for T in combinations(range(n),3):
        T=set(T); own=len({x//3 for x in T})==1
        assert has_bottom_order(B,T)==own
        triples+=1
    if p<=4:
        for T in combinations(range(n),4):
            assert not has_bottom_order(B,set(T))
            fours+=1
    uncovered=set(range(n+len(B)))
    for S in groups:
        for order in permutations(sorted(S)):
            if not all(interval(b&S,order) for b in B): continue
            tight,eligible,count=map_points(n,B,order)
            assert special not in tight
            uncovered-=tight
            charts+=1;points+=count
    assert special in uncovered
    tight,_,count=map_points(n,B,())
    assert uncovered<=tight
    charts+=1;points+=count
    # Equality case: K_(2p) admits pair groups and all top elements.
    n2=2*p; E=[frozenset(x) for x in combinations(range(n2),2)]
    for T in combinations(range(n2),3):
        assert not has_bottom_order(E,set(T))
        triples+=1
    uncovered=set(range(n2+len(E)))
    for i in range(p):
        tight,_,count=map_points(n2,E,(2*i,2*i+1))
        uncovered-=tight
        charts+=1;points+=count
    assert not uncovered
print("ALL EXACT PASS",triples,"three-element restrictions,",fours,"four-element exclusions,",charts,"literal integer chart certificates,",points,"point checks")
