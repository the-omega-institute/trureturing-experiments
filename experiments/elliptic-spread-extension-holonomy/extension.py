from itertools import combinations
from random import Random
from collections import defaultdict
import sys

def dot(x,y):return (x&y).bit_count()%2
def Q(v,n):
    a=v&((1<<n)-1);b=v>>n;return dot(a,b)^(a&1)^(b&1)
def B(v,w,n):
    a=v&((1<<n)-1);b=v>>n;c=w&((1<<n)-1);d=w>>n
    return dot(a,d)^dot(b,c)
def candidates(U,n):
    sets=set()
    for v in range(1,1<<(2*n)):
        if v not in U and all(B(v,u,n)==0 for u in U):
            sets.add(frozenset(U|{v^u for u in U}))
    assert len(sets)==3
    return sorted(sets,key=lambda s:tuple(sorted(s)))
def sat(allowed,cs):
    N=len(allowed); adj=[[] for _ in range(2*N)];rev=[[] for _ in adj]
    def edge(a,b):adj[a].append(b);rev[b].append(a)
    for i,j in combinations(range(N),2):
        for a in (0,1):
            for b in (0,1):
                if len(cs[i][allowed[i][a]]&cs[j][allowed[j][b]])>1:
                    edge(2*i+a,2*j+(1-b));edge(2*j+b,2*i+(1-a))
    seen=set();order=[]
    def dfs(v):
        if v in seen:return
        seen.add(v)
        for w in adj[v]:dfs(w)
        order.append(v)
    for v in range(2*N):dfs(v)
    comp={}
    def dfs2(v,c):
        if v in comp:return
        comp[v]=c
        for w in rev[v]:dfs2(w,c)
    for c,v in enumerate(reversed(order)):dfs2(v,c)
    if any(comp[2*i]==comp[2*i+1] for i in range(N)):return None
    ans=[int(comp[2*i+1]>comp[2*i]) for i in range(N)]
    assert all(len(cs[i][allowed[i][ans[i]]]&cs[j][allowed[j][ans[j]]])==1 for i,j in combinations(range(N),2))
    return ans
def extend(Us,n):
    C=[candidates(set(U),n) for U in Us]
    for i,j in combinations(range(len(C)),2):
        M=[[len(A&D)>1 for D in C[j]] for A in C[i]]
        assert all(sum(row)==1 for row in M) and all(sum(row[k] for row in M)==1 for k in range(3))
    for a in range(3):
        allowed=[[a,a]]+[[j for j,D in enumerate(C[i]) if len(D&C[0][a])==1] for i in range(1,len(C))]
        assert all(len(x)==2 for x in allowed)
        b=sat(allowed,C)
        if b is not None:return [C[i][allowed[i][b[i]]] for i in range(len(C))]
    return None
def allUs(n):
    S={v for v in range(1,1<<(2*n)) if not Q(v,n)}
    U={frozenset((0,))}
    for k in range(n-1):
        V=set()
        for A in U:
            for v in S-A:
                if all(not B(v,w,n) for w in A):
                    V.add(A|frozenset(v^w for w in A))
        U=V;print('rank',k+1,'count',len(U),flush=True)
    return sorted(U,key=lambda s:tuple(sorted(s))),S
if __name__=='__main__':
    n=int(sys.argv[1]);N=int(sys.argv[2]);rng=Random(1234)
    U,S=allUs(n);ind={v:i for i,v in enumerate(sorted(S))}
    M=[sum(1<<ind[v] for v in A if v) for A in U]
    ids=defaultdict(list)
    for i,A in enumerate(U):
        for v in A-{0}:ids[ind[v]].append(i)
    full=(1<<len(ind))-1;seen=set();counter=[0]
    def solve(rem,chosen):
        if not rem:return chosen
        best=None
        z=rem
        while z:
            b=z&-z;z-=b;v=b.bit_length()-1
            opts=[i for i in ids[v] if M[i]&rem==M[i]]
            if not opts:return
            if best is None or len(opts)<len(best):
                best=opts
                if len(best)==1:break
        rng.shuffle(best)
        for i in best:
            s=solve(rem^M[i],chosen+[i])
            if s:return s
    for t in range(N):
        chosen=solve(full,[])
        if chosen is None:raise RuntimeError
        k=tuple(sorted(chosen))
        if k in seen:continue
        seen.add(k)
        S0=[U[i] for i in chosen]
        out=extend(S0,n)
        if out is None:
            print('NONEXTENDIBLE',n,[sorted(A) for A in S0],flush=True)
            break
        if t%10==0:print('tested',t+1,len(seen),flush=True)
