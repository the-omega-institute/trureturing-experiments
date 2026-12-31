from itertools import combinations, product, permutations
from collections import Counter, defaultdict
from functools import lru_cache
P = tuple(combinations(range(4),2)); I = {p:i for i,p in enumerate(P)}
M = ((0,5),(1,4),(2,3)); TRI = ((0,1,3),(0,2,4),(1,2,5))
OPP = (5,4,3,2,1,0)
mask_choices = (0,6,9,7,11,13,14,15)
def synd(k):
    r,c=divmod(k,6)
    return sum(1<<(3*i+j) for i,T in enumerate(TRI) for j,U in enumerate(TRI) if r in T and c in U)
blocks=[]
for R,C in product(M,repeat=2):
    cell=[6*r+c for r in R for c in C]
    b=[]
    for m in mask_choices:
        keys=tuple(k for j,k in enumerate(cell) if m>>j&1)
        h=0
        for k in keys:h^=synd(k)
        b.append((h,keys))
    blocks.append(b)
def combine(bs):
    for q in product(*bs):
        h=0;keys=[]
        for s,k in q:h^=s;keys+=k
        yield h,tuple(keys)
left=defaultdict(list)
for h,k in combine(blocks[:4]):left[h].append(k)
supports=set();nall=Counter()
vertexmask=tuple(sum(1<<j for j in p) for p in P)
for h,b in combine(blocks[4:]):
    for a in left[h]:
        keys=a+b
        nall[len(keys)]+=1
        if not keys:continue
        R=[0]*6;C=[0]*6
        for k in keys:
            i,j=divmod(k,6);R[i]|=vertexmask[j];C[j]|=vertexmask[i]
        if any(R[i]!=R[OPP[i]] or C[i]!=C[OPP[i]] for i in range(6)):continue
        # Each vertex has at least two active matchings; otherwise a clean or near-clean anchor exists.
        if any(sum(bool(V[i]>>j&1) for i in (0,1,2))<2 for V in (R,C) for j in range(4)):continue
        supports.add(tuple(sorted(keys)))
assert nall[12]==696 and nall[13]==1728
assert Counter(map(len,supports))=={8:18,16:126,18:48,21:576,22:2520,23:2448,24:6108,25:5184,26:5328,27:7936,28:7560,29:3744,30:1320,31:144,32:9}
perms=[tuple(I[tuple(sorted((p[i],p[j])))] for i,j in P) for p in permutations(range(4))]
orbits=[]
while supports:
    x=min(supports)
    orb={tuple(sorted(6*a[k//6]+b[k%6] for k in x)) for a,b in product(perms,repeat=2)}
    assert orb <= supports
    orbits.append((x,len(orb)));supports-=orb
assert len(orbits)==125
@lru_cache(None)
def dominance(signs,E,edge,transpose):
    nbr=[[] for _ in range(4)]
    for k,(u,v) in enumerate(P):
        if E[k]:nbr[u].append(v);nbr[v].append(u)
    a,b=edge
    def vec(k,l):
        v=[0]*16
        if transpose:
            v[4*k+a]=v[4*k+b]=1;v[4*l+a]=v[4*l+b]=-1
        else:
            v[4*a+k]=v[4*b+k]=1;v[4*a+l]=v[4*b+l]=-1
        return tuple(v)
    ds=set()
    for order in permutations(range(4)):
        rank={x:k for k,x in enumerate(order)}
        if signs.count(1) in (1,3):
            singleton=1 if signs.count(1)==1 else -1
            if signs[order[-1]]!=singleton:continue
        else:
            if signs[order[0]]!=signs[order[-1]]:continue
        S=[]
        for j,N in enumerate(nbr):
            if not N:S.append(0);continue
            if len(N)==3:ss=-signs[j]
            elif len(N)==1:ss=signs[N[0]]
            elif signs[N[0]]==signs[N[1]]:ss=signs[N[0]]
            else:ss=signs[max(N,key=lambda k:rank[k])]
            S.append(-signs[j]*ss)
        inequalities=[]
        for k,l in combinations(range(4),2):
            if signs[k]!=signs[l]:
                inequalities.append(vec(k,l) if rank[k]>rank[l] else vec(l,k))
        ds.add((tuple(S),frozenset(inequalities)))
    return ds
def domains(S,E,transpose):
    return [dominance(tuple(S[i]),tuple(E[i]),P[i],transpose) for i in range(6)]
def admissible_signs(D):
    choices=[{a[0] for a in D[i]}&{a[0] for a in D[j]} for i,j in M]
    return any(all(min(s)<0<max(s) or min(s)==max(s)==0 for s in zip(a,b,c)) for a,b,c in product(*choices))
def full_orders(D):
    # Used only on the two genuinely mixed survivor charts; all other charts are ruled out analytically.
    choices=[[(a[0],a[1]|b[1]) for a in D[i] for b in D[j] if a[0]==b[0]] for i,j in M]
    return {a[1]|b[1]|c[1] for a,b,c in product(*choices) if all(min(s)<0<max(s) or min(s)==max(s)==0 for s in zip(a[0],b[0],c[0]))}
def vec(pos,neg):return tuple(int(i in pos)-int(i in neg) for i in range(16))
forced={
 (24,421): [((12,15),(0,3)),((3,7),(2,6)),((6,14),(4,12)),((4,6),(12,14)),((2,3),(6,7)),((0,12),(3,15))],
 (22,181): [((8,11),(0,3)),((3,7),(2,6)),((6,10),(4,8)),((4,6),(8,10)),((2,3),(6,7)),((0,8),(3,11))]
}
counts=Counter();survive=Counter();exception=set();regular=0;eight=0
for x,n in orbits:
    E=[[int(6*i+j in x) for j in range(6)] for i in range(6)]
    for g in range(512):
        ar=[[0]*4 for _ in range(6)]
        for l in range(1,4):
            for i in range(1,4):ar[I[0,i]][l]=(g>>(3*(i-1)+(l-1)))&1
            for i,j in P[3:]:
                p,q,r,t=I[i,j],I[0,i],I[0,j],I[0,l]
                ar[p][l]=ar[q][l]^ar[r][l]^E[p][t]^E[q][t]^E[r][t]
        if any(not any(a) for a in ar):continue
        R=[[a[k]^a[l] for k,l in P] for a in ar]
        C=[[R[i][j]^E[i][j] for j in range(6)] for i in range(6)]
        ac=[[0]+[C[I[0,i]][j] for i in range(1,4)] for j in range(6)]
        if any(not any(a) for a in ac):continue
        assert all(C[i][j]==(ac[j][P[i][0]]^ac[j][P[i][1]]) for i in range(6) for j in range(6))
        counts[len(x)]+=1
        rowD=domains([[1-2*b for b in a] for a in ar],E,False)
        colD=domains([[1-2*b for b in a] for a in ac],list(zip(*E)),True)
        if not(admissible_signs(rowD) and admissible_signs(colD)):continue
        survive[len(x)]+=1
        if len(x)==8:
            # Earlier independently audited eight-defect projection obstruction.
            assert x==(0,5,7,10,25,28,30,35) and n==18
            eight+=1;continue
        H=[[sum(E[i][j] for i in A for j in B) for B in M] for A in M]
        if all(sum(a)==2 for a in ar+ac) and all(h in (0,4) for row in H for h in row):
            assert any(sum(row)==4 for row in H) or any(sum(col)==4 for col in zip(*H))
            regular+=1;continue
        key=len(x),g
        assert key in forced
        L=full_orders(rowD);K=full_orders(colD)
        assert L and K
        common=set.intersection(*(set(a) for a in L))|set.intersection(*(set(a) for a in K))
        certificate=[vec(*term) for term in forced[key]]
        assert all(v in common for v in certificate)
        assert all(sum(v[i] for v in certificate)==0 for i in range(16))
        exception.add(key)
        print('exact mixed certificate',key,'row order charts',len(L),'column order charts',len(K))
assert survive=={8:4,16:15,22:1,24:3}
assert eight==4 and regular==17 and exception==set(forced)
print('PASS all unique-witness positive charts',len(orbits),'nontrivial sign charts',sum(counts.values()),'survivors after dominance',sum(survive.values()),'regular degree-one contradictions',regular,'mixed exact strict-sum contradictions',len(exception))
