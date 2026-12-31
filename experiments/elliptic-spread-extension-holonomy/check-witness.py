from extension import *
from itertools import product
from collections import Counter
W=[[0,2,4,6],[0,16,32,48],[0,19,46,61],[0,20,34,54],[0,23,44,59],[0,26,47,53],[0,27,39,60],[0,30,45,51],[0,31,37,58]]
assert all(len(A)==4 and all(not Q(v,3) for v in A) and all(v^w in A for v in A for w in A) for A in W)
assert sorted(v for A in W for v in A if v)==[v for v in range(1,64) if not Q(v,3)]
C=[candidates(set(A),3) for A in W]; p={}
for i,j in combinations(range(5),2):p[i,j]=[next(b for b in range(3) if len(C[i][a]&C[j][b])>1) for a in range(3)]
for e,v in p.items():assert v==([2,0,1] if e in [(1,2),(2,3),(3,4)] else [1,2,0] if e==(1,4) else [0,1,2])
assert not any(all(a[j]!=v[a[i]] for (i,j),v in p.items()) for a in product(range(3),repeat=5))
print('literal five-member conflict table verified; all 243 tuples fail')
U,S=allUs(3); C={A:candidates(set(A),3) for A in U}
def sols(rem,ch):
 if not rem:yield ch;return
 x=min(rem)
 for A in U:
  if x in A and A-{0}<=rem:yield from sols(rem-(A-{0}),ch+[A])
def count(C):
 def go(ch):
  if len(ch)==len(C):return 1
  return sum(go(ch+[A]) for A in C[len(ch)] if all(len(A&D)==1 for D in ch))
 return go([])
cts=Counter()
for U0 in sols(S,[]):
 c=count([C[A] for A in U0]);cts[c]+=1
 assert (extend(U0,3) is not None)==(c>0)
assert cts=={6:160,0:40}
print('all 200 rank-three spreads: exact extension count histogram',dict(sorted(cts.items())))
