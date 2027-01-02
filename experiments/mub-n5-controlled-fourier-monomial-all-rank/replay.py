"""Exact support checks for all-rank monomial n=5 no-go.
Finite checks only; degree-four gain classification and toral tail are analytic.
"""
from itertools import combinations
from collections import Counter

def toral(m):
    return [set(2*((v//2+d)%m)+s for d in (-1,1) for s in range(2))
            for v in range(2*m)]

def cube(d):
    return [{v^(1<<i) for i in range(d)} for v in range(1<<d)]

def incidence(n,S):
    return ([{n+(i+x)%n for x in S} for i in range(n)] +
            [{(i-x)%n for x in S} for i in range(n)])

def double(G):
    n=len(G)
    return [set(G[i])|{n+i} for i in range(n)]+[{i}|{n+j for j in G[i]} for i in range(n)]

def complete(n):
    return [set(range(n))-{i} for i in range(n)]

def closed(G):
    return [N|{i} for i,N in enumerate(G)]

def square_matrix(G):
    L=closed(G)
    return [[len(L[i]&L[j]) for j in range(len(G))] for i in range(len(G))]

def basic(G):
    n=len(G)
    assert all(len(G[i])==4 and i not in G[i] for i in range(n))
    assert all((j in G[i])==(i in G[j]) for i in range(n) for j in range(n))
    seen={0}
    while True:
        new=seen | set.union(*(G[i] for i in seen))
        if new==seen:break
        seen=new
    assert len(seen)==n

def gf5_rank(rows,n):
    A=[[x%5 for x in row] for row in rows];r=0
    for j in range(n):
        k=next((i for i in range(r,len(A)) if A[i][j]),None)
        if k is None:continue
        A[r],A[k]=A[k],A[r]
        c=pow(A[r][j],-1,5)
        A[r]=[c*x%5 for x in A[r]]
        for i in range(r+1,len(A)):
            c=A[i][j]
            if c:A[i]=[(x-c*y)%5 for x,y in zip(A[i],A[r])]
        r+=1
    return r

def gradient_certificate(G):
    # Every used square has an opposite pair of cardinality 2 or 3.
    n=len(G)
    E=[(i,j) for i in range(n) for j in sorted(G[i]) if i<j]
    lookup={e:k for k,e in enumerate(E)}
    squares=set()
    for i,j in combinations(range(n),2):
        C=sorted(G[i]&G[j])
        if len(C) not in (2,3):continue
        for h,k in combinations(C,2):
            cyc=(i,h,j,k)
            assert len(set(cyc))==4
            row=[0]*len(E)
            for x,y in zip(cyc,cyc[1:]+cyc[:1]):
                row[lookup[min(x,y),max(x,y)]]+=(1 if x<y else -1)
            # choose one orientation to deduplicate
            rows=tuple(x%5 for x in row)
            squares.add(min(rows,tuple((-x)%5 for x in rows)))
    rank=gf5_rank(squares,len(E))
    assert rank==len(E)-n+1 and n%5!=0
    return (n,len(E),len(squares),rank)

def admissible(G):
    # Exhausts fixed-point-free neighbor permutations satisfying (1).
    n=len(G);L=closed(G);L2=square_matrix(G);p=[None]*n;out=[]
    def rec(used):
        if len(used)==n:
            out.append(tuple(p));return
        dom=[]
        for i in range(n):
            if p[i] is not None:continue
            choices=[x for x in sorted(G[i]-used)
                     if all((y in L[i])==(x in L[j]) and L2[i][j]==L2[x][y]
                            for j,y in enumerate(p) if y is not None)]
            if not choices:return
            dom.append((len(choices),i,choices))
        _,i,choices=min(dom)
        for x in choices:
            p[i]=x;rec(used|{x});p[i]=None
    rec(set())
    for p in out:
        assert sorted(p)==list(range(n))
        assert all(p[i] in G[i] for i in range(n))
        assert all((p[j] in L[i])==(p[i] in L[j]) for i in range(n) for j in range(n))
        assert all(L2[i][j]==L2[p[i]][p[j]] for i in range(n) for j in range(n))
    return out

def transformed_graph(G,p):
    # actual L Pi^T minus I
    n=len(G);L=closed(G);inv=[None]*n
    for i,x in enumerate(p):inv[x]=i
    return [{j for j in range(n) if j!=i and inv[j] in L[i]} for i in range(n)]

# Prime diagonal transport: 20 ordered unequal pairs, exactly four 5-cycles.
remaining={(x,y) for x in range(5) for y in range(5) if x!=y}
lengths=[]
while remaining:
    first=min(remaining);p=first;length=0
    while True:
        remaining.remove(p);length+=1
        x,y=p;p=((2*x-y)%5,x)
        if p==first:break
    lengths.append(length)
assert sorted(lengths)==[5]*4

# Literal cited support models.
G6=toral(3);G8=double(complete(4));G10=incidence(5,[1,2,3,4])
G12=double(incidence(3,[0,1,2]));G14=incidence(7,[0,1,2,4]);G16=cube(4)
T8=toral(4)
for G in [G6,G8,G10,G12,G14,G16,T8]:basic(G)

# Twin exponent difference transport: common neighbors across the two other parts.
twinchecks=0
for i in range(3):
    x=2*i;xp=x+1
    others=[a for a in range(3) if a!=i]
    for y in (2*others[0],2*others[0]+1):
        for z in (2*others[1],2*others[1]+1):
            assert G6[y]&G6[z]=={x,xp};twinchecks+=1
assert [d for d in range(5) if {(x+d)%5 for x in range(1,5)}==set(range(1,5))]==[0]

# W5 and W7 incidence supports, and exact neighbor-permutation control.
assert all(len(G10[i]&G10[j])==3 for i,j in combinations(range(5),2))
differences=Counter((x-y)%7 for x in [0,1,2,4] for y in [0,1,2,4] if x!=y)
assert differences==Counter({i:2 for i in range(1,7)})
assert all(len(G14[i]&G14[j])==2 for i,j in combinations(range(7),2))
assert admissible(G10)==[] and admissible(G14)==[]

certs=[gradient_certificate(G) for G in [G8,G12,G16]]

# T8: each actual admissible nonzero anchor becomes ND(K4).
P=admissible(T8);assert len(P)==24
for p in P:
    H=transformed_graph(T8,p);basic(H)
    assert gradient_certificate(H)[-1]==9
    # Two exhaustive existing bipartition classes become cliques.
    # Here parity of group (floor(i/2)) gives the bipartition of the 4-cycle.
    sides=[{i for i in range(8) if (i//2)%2==s} for s in range(2)]
    for S in sides:
        assert all(S-{i}<=H[i] and len(H[i]-S)==1 for i in S)

# Toral finite controls; universal proof is analytic.
toralchecks=0
for m in range(5,17):
    G=toral(m);basic(G);L2=square_matrix(G)
    for i,j in combinations(range(2*m),2):
        assert (L2[i][j]==4)==(i//2==j//2)
    assert admissible(G)==[]
    toralchecks+=1

print('PASS: prime transport cycles',len(lengths),'K2,2,2 twin controls',twinchecks,
      'W7 difference counts',dict(sorted(differences.items())))
print('PASS: exact square-cycle rank certificates',certs,
      'T8 transformed anchors',len(P),'toral finite controls',toralchecks)
print('Universal graph cases and all-rank conclusion are analytic, not a finite search.')
