from collections import deque
from math import gcd,isqrt

def good_core(a,b,p):
    A=a-b; D={A*S-b*R for S in range(p) for R in range(p-S)}
    G={0}; q=deque(G)
    while q:
        x=q.popleft()
        for d in D:
            y=p*x+d
            if -A<=y<=b and y not in G:G.add(y);q.append(y)
    return G
P=[p for p in range(2,32) if all(p%d for d in range(2,isqrt(p)+1))]
count=0; extended=0
for a in range(3,100):
  for p in P:
    if gcd(a,p)!=1:continue
    for b in {1,2,p,a-1,a-2,a-p}:
      if not 1<=b<a or gcd(a,b)!=1:continue
      if min(b,a-b) not in (1,p) and not (min(b,a-b)==2 and (p>a or gcd(a,p-1)==1)):continue
      G=good_core(a,b,p); expected=set(range(b-a,b+1))
      if (a-b)%p==0:expected.remove(b)
      if b%p==0:expected.remove(b-a)
      assert G==expected,(a,b,p,G,expected)
      count+=1
      if min(b,a-b)==2 and a>p and any(a%d==0 for d in range(2,isqrt(a)+1)):extended+=1
for m in range(2,14):
    a=2**m-1;b=2**(m-1)-1
    G=good_core(a,b,2)
    expected={b-z for z in range(a+1) if z.bit_count()>=m-1}
    assert G==expected,(m,G,expected)
print('PASS',count,'small slope cores including',extended,'composite b2, and 12 Mersenne cores')
