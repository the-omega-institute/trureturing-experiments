from extension import Q,B
from itertools import combinations,product
S=[v for v in range(1,16) if Q(v,2)==0]
assert len(S)==5
assert all(B(u,v,2)==1 for u,v in combinations(S,2))
for G in combinations(S,4):
 span={0}
 for v in G:span|={v^w for w in span}
 assert span==set(range(16))
chars={tuple(sign*(-1)**((a&x).bit_count()%2) for x in range(4)) for a in range(1,4) for sign in (-1,1)}
balanced={c for c in product((-1,1),repeat=4) if not sum(c)}
assert balanced==chars and len(chars)==6
print('d=2: five singular labels, all five four-label spanning tests, all six balanced diagonals exactly signed nontrivial Pauli characters')
