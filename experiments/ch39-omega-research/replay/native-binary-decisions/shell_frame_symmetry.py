"""Station permutations and gauge-invariant triangles for the 19-site magnetic shell."""
from collections import Counter
from functools import cache
from itertools import combinations,permutations,product
from math import gcd

R=867
pole=(17,17,17)
outer=sorted(set(permutations((1,5,29))))
inner=sorted(set(permutations((13,13,23))))
sites=outer+inner+sorted(x for x in product(range(30),repeat=3)
                         if sum(a*a for a in x)==R and x not in outer+inner)
P=sites.index(pole)
N=len(sites)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))
def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
def d(i,j):
    return 2*(R-dot(sites[i],sites[j]))
spokes={(1,5,29),(5,29,1),(29,1,5)}
def softened(i,j):
    return i==P and sites[j] in spokes or j==P and sites[i] in spokes
def graph(marked=True,soft=False,full=False):
    def label(i,j):
        D=d(i,j)
        if i==j: return -1
        if D>804: return 0
        if full: return D
        if soft and softened(i,j): return 2
        if marked and D in (724,804): return D
        return 1
    return [[label(i,j) for j in range(N)] for i in range(N)]
def automorphisms(G):
    colors=[0]*N
    while True:
        profiles=[(colors[i],tuple(sorted((G[i][j],colors[j]) for j in range(N)))) for i in range(N)]
        palette={a:t for t,a in enumerate(sorted(set(profiles)))}
        new=[palette[a] for a in profiles]
        if len(set(colors))==len(set(new)): break
        colors=new
    groups=[{j for j in range(N) if new[i]==new[j]} for i in range(N)]
    assignment={};used=set()
    def extend():
        if len(assignment)==N:
            yield tuple(assignment[i] for i in range(N))
            return
        options={i:[j for j in groups[i]-used if all(G[i][k]==G[j][v] for k,v in assignment.items())]
                 for i in range(N) if i not in assignment}
        i=min(options,key=lambda v:len(options[v]))
        for j in options[i]:
            assignment[i]=j;used.add(j)
            yield from extend()
            used.remove(j);del assignment[i]
    return set(extend())
def norm(z):
    a,b=z;g=gcd(a,b)
    return (a//g,b//g)
def mul(z,w):
    a,b=z;c,e=w
    return norm((a*c-R*b*e,a*e+b*c))
def link(i,j):
    a,b=sites[i],sites[j]
    z=norm((R*(R+dot(pole,a)+dot(a,b)+dot(b,pole)),-det(pole,a,b)))
    return tuple(-k for k in z) if d(i,j)==200 else z
def hol(i,j):
    return mul(mul(link(P,i),link(i,j)),link(j,P))
def coordinate(p):
    return tuple(sites.index(tuple(x[i] for i in p)) for x in sites)

@cache
def clock_free(i,j,k):
    return all(0<d(u,v)<=804 and d(u,v) not in (724,804) for u,v in ((i,j),(j,k),(k,i)))

@cache
def triangle12(i,j,k):
    z=mul(mul(link(i,j),link(j,k)),link(k,i))
    square=mul(z,z)
    fourth=mul(square,square)
    return mul(mul(fourth,fourth),fourth)

if __name__=='__main__':
    base=automorphisms(graph())
    soft=automorphisms(graph(soft=True))
    full=automorphisms(graph(full=True))
    print('station permutations: marked, marked/spokes, all lengths',len(base),len(soft),len(full))
    assert all(a[P]==P for a in base)
    assert full=={coordinate(p) for p in permutations(range(3))}
    free=[(i,j) for i,j in combinations(range(N),2) if P not in (i,j)
          and 0<d(i,j)<=804 and all(d(a,b) not in (724,804) for a,b in ((P,i),(i,j),(j,P)))]
    cyc={coordinate(p) for p in ((0,1,2),(1,2,0),(2,0,1))}
    for label,group in [('coarse',base),('soft',soft)]:
        keep={p for p in group if all(hol(i,j)==hol(p[i],p[j]) for i,j in free)}
        print(label,'clock-free triangles',len(free),'oriented holonomy survivors',len(keep))
        assert keep==cyc
    print('retained edges',sum(0<d(i,j)<=804 for i,j in combinations(range(N),2)))
    assert len(base)==48 and len(soft)==24
    twins=[tuple(outer_i for outer_i in range(N) if sites[outer_i][axis]==7 and
                 sorted(sites[outer_i])==[7,17,23]) for axis in range(3)]
    assert all(len(pair)==2 for pair in twins)
    identity=tuple(range(N))
    all_flips=[]
    for mask in product((0,1),repeat=3):
        image=list(identity)
        for flip,(a,b) in zip(mask,twins,strict=True):
            if flip: image[a],image[b]=image[b],image[a]
        image=tuple(image)
        assert image in base and image in soft
        all_flips.append(image)
    assert all(tuple(p[i] for i in f) in base for f in all_flips for p in full)
    assert {tuple(p[i] for i in f) for f in all_flips for p in full}==base
    assert {tuple(p[i] for i in f) for f in all_flips for p in cyc}==soft

    checks=[(6,9,13),(6,7,8),(1,3,15),(0,2,6),(4,5,8)]
    assert sum(clock_free(*t) for t in combinations(range(N),3))==433
    candidates=automorphisms(graph(marked=False))
    counts=[len(candidates)]
    for tri in checks:
        assert clock_free(*tri)
        keep=set()
        for p in candidates:
            image=tuple(p[i] for i in tri)
            if not clock_free(*image) or triangle12(*tri)==triangle12(*image):
                keep.add(p)
        candidates=keep; counts.append(len(keep))
    assert counts==[9216,288,48,12,6,3] and candidates==cyc
    print('all unmarked permutations; filters by 12th-power loop phases',counts)
    def signature(i,j):
        D=d(i,j)
        return D,softened(i,j),link(i,j),((1 if i<j else -1) if D in (724,804) else 0)
    for p in cyc:
        assert all(signature(i,j)==signature(p[i],p[j]) for i,j in permutations(range(N),2)
                   if d(i,j)<=804)
    for i,j in combinations(range(N),2):
        if set((sites[i],sites[j]))=={(7,17,23),(7,23,17)}:
            twin=(i,j)
    i,j=twin
    for u,v in free:
        if i not in (u,v) or j in (u,v):continue
        pu=j if u==i else u;pv=j if v==i else v
        if hol(u,v)!=hol(pu,pv):
            print('one disallowed flip',sites[u],sites[v],hol(u,v),'->',sites[pu],sites[pv],hol(pu,pv));break
