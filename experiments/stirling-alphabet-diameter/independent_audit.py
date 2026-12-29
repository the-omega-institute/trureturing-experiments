from itertools import permutations
from collections import Counter
def dis(w):
    occupied=set(); ans=[]
    for x in w:
        y=x
        while y in occupied: y+=1
        occupied.add(y);ans.append(y-x)
    return tuple(ans)
def stirling(w,n):
    if len(w)!=2*n or Counter(w)!=Counter({i:2 for i in range(1,n+1)}): return False
    for i in range(1,n+1):
        a=w.index(i);b=w.index(i,a+1)
        if any(x<=i for x in w[a+1:b]):return False
    return True
def family(n):
    tail=tuple(range(4,n))+tuple(range(n-1,3,-1))+(3,1)
    return (1,2,2,3,n,n)+tail,(2,n,n,2,1,3)+tail,(0,0,1,1,0)+(1,)*(n-4)+(3,)+tuple(range(4,2*n-3,2))+(2*n-1,)
def words(n):
    if n==0:
        yield ()
        return
    for w in words(n-1):
        for i in range(len(w)+1): yield w[:i]+(n,n)+w[i:]
def moves(w,n):
    intervals=[(w.index(x), len(w)-w[::-1].index(x)) for x in range(1,n+1)]
    for i in range(1,n):
        for j in range(i+1,n+1):
            yield tuple(j if a==i else i if a==j else a for a in w)
    for a,b in intervals:
        cut=w[a:b];other=w[:a]+w[b:]
        for i in range(len(other)+1):yield other[:i]+cut+other[i:]
    for a,b in intervals:
        for c,d in intervals:
            if b<=c:yield w[:a]+w[c:d]+w[b:c]+w[a:b]+w[d:]
full=prefix=movechecks=windows=0
for n in range(5,8):
    A,B,D=family(n);hits=[]
    for w in words(n):
        full+=1
        if dis(w)==D:hits.append(w)
    assert set(hits)=={A,B}
# Independent reconstruct candidates by insertion of both wholly closed blocks into an ordered chain,
# all possible placements including same gap and nested. No parking-pattern assumptions here.
for n in range(5,51):
    A,B,D=family(n);assert len(D)==2*n and A!=B
    assert stirling(A,n) and stirling(B,n) and dis(A)==dis(B)==D
    chain=(1,)+tuple(range(3,n-1))
    candidates=set()
    for i in range(len(chain)+1):
        candidates.add(chain[:i]+(2,n,n,2)+chain[i:])
        for o in ((2,2,n,n),(n,n,2,2)):
            candidates.add(chain[:i]+o+chain[i:])
        for j in range(i+1,len(chain)+1):
            for x,y in ((2,n),(n,2)):
                candidates.add(chain[:i]+(x,x)+chain[i:j]+(y,y)+chain[j:])
    tail=(n-1,n-1)+tuple(range(n-2,3,-1))+(3,1)
    hits=[]
    for p in candidates:
        w=p+tail; prefix+=1
        if stirling(w,n) and dis(w)==D:hits.append(w)
    assert set(hits)=={A,B},(n,hits)
    for x,y in ((A,B),(B,A)):
        for z in moves(x,n): assert z!=y;movechecks+=1
        for i in range(2*n):
            for j in range(i+1,2*n+1):
                if x[:i]==y[:i] and x[j:]==y[j:] and Counter(x[i:j])==Counter(y[i:j]):
                    assert max(x[i:j])-min(x[i:j])==n-1;windows+=1
print(dict(full_word_checks=full,ordered_prefix_insertion_checks=prefix,natural_move_checks=movechecks,valid_replacement_windows=windows,max_order=50))
