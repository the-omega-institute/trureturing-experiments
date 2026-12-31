from extension import *
from itertools import permutations,product
def direct(C):
    n=len(C)
    def go(ch):
        i=len(ch)
        if i==n:return ch
        for A in C[i]:
            if all(len(A&D)==1 for D in ch):
                out=go(ch+[A])
                if out is not None:return out
        return None
    return go([])
def check(n,all_cases,limit):
    U,S=allUs(n);ind={v:i for i,v in enumerate(sorted(S))}
    M=[sum(1<<ind[v] for v in A if v) for A in U]
    ids=defaultdict(list)
    for i,A in enumerate(U):
        for v in A-{0}:ids[ind[v]].append(i)
    full=(1<<len(ind))-1;seen=set(); rng=Random(318)
    def solve(rem,ch):
        if not rem:
            yield ch;return
        best=None;z=rem
        while z:
            b=z&-z;z-=b;v=b.bit_length()-1
            opts=[i for i in ids[v] if M[i]&rem==M[i]]
            if not opts:return
            if best is None or len(opts)<len(best):
                best=opts
                if len(best)==1:break
        if not all_cases:rng.shuffle(best)
        for i in best:yield from solve(rem^M[i],ch+[i])
    success=fail=0
    gen=solve(full,[]) if all_cases else (next(solve(full,[])) for _ in range(limit))
    for chosen in gen:
        k=tuple(sorted(chosen))
        if k in seen:continue
        seen.add(k)
        spread=[U[i] for i in chosen]
        ans=extend(spread,n);ref=direct([candidates(set(X),n) for X in spread])
        assert (ans is None)==(ref is None)
        if ans is None:fail+=1
        else:
            success+=1
            assert all(A<=D and len(D)==1<<n and all(B(v,w,n)==0 for v,w in combinations(D,2)) for A,D in zip(spread,ans))
            assert set.union(*(set(D) for D in ans))==set(range(1<<(2*n)))
    print('actual geometry',n,'unique',len(seen),'extendible',success,'nonextendible',fail,'all cases',all_cases,flush=True)
check(2,True,0)
check(3,True,0)
check(4,False,100)
