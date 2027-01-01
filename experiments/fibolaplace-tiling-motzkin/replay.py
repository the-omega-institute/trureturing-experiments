from itertools import permutations
from collections import Counter
from math import comb,factorial
def encode(p):
 n=len(p);inv=[None]*n
 for i,j in enumerate(p):inv[j]=i
 O=[];I=[];steps=[]
 for i,j in enumerate(p):
  k=inv[i]
  if j==i:assert k==i;steps.append(('F',))
  elif j>i and k>i:O.append(i);I.append(i);steps.append(('U',))
  elif j<i and k<i:
   x,y=O.index(k),I.index(j);O.pop(x);I.pop(y);steps.append(('D',x,y))
  elif j>i and k<i:
   x=O.index(k);O.pop(x);O.append(i);steps.append(('S',x))
  else:
   assert j<i and k>i
   y=I.index(j);I.pop(y);I.append(i);steps.append(('T',y))
  assert len(O)==len(I)
 assert not O and not I
 return tuple(steps)
def decode(steps):
 p=[None]*len(steps);O=[];I=[]
 def edge(i,j):
  assert p[i] is None and j not in p
  p[i]=j
 for i,step in enumerate(steps):
  typ,*lab=step
  if typ=='F':edge(i,i)
  elif typ=='U':O.append(i);I.append(i)
  elif typ=='D':x,y=lab;edge(O.pop(x),i);edge(i,I.pop(y))
  elif typ=='S':edge(O.pop(lab[0]),i);O.append(i)
  else:assert typ=='T';edge(i,I.pop(lab[0]));I.append(i)
  assert len(O)==len(I)
 assert not O and not I and sorted(p)==list(range(len(steps)))
 return tuple(p)
def tilingwords(n):
 if not n:yield ();return
 for x in ('A','B','C'):
  l=2 if x=='C' else 1
  if n>=l:
   for w in tilingwords(n-l):yield (x,)+w
def tilings(n):
 for w in tilingwords(n):
  for p in permutations(range(w.count('A'))):yield (w,p)
def path(t):
 w,p=t;es=iter(encode(p))
 return tuple(next(es) if x=='A' else (x,) if x=='B' else ('H2',) for x in w)
def untiling(s):
 w=tuple('B' if x[0]=='B' else 'C' if x[0]=='H2' else 'A' for x in s)
 p=decode(tuple(x for x in s if x[0] not in ('B','H2')))
 return w,p
def histories(n,h=0):
 if not n:
  if not h:yield ()
  return
 for u in [('F',),('B',)]+[('S',i) for i in range(h)]+[('T',i) for i in range(h)]+[('D',i,j) for i in range(h) for j in range(h)]+[('U',),('H2',)]:
  l=2 if u[0]=='H2' else 1
  nh=h+(u[0]=='U')-(u[0]=='D')
  if n>=l and 0<=nh<=n-l:
   for v in histories(n-l,nh):yield (u,)+v
def mon_t(t):
 w,p=t
 return (len(p),w.count('B'),w.count('C'))
def mon_s(s):
 c=Counter(x[0] for x in s)
 assert c['U']==c['D']
 return (2*c['D']+c['F']+c['S']+c['T'],c['B'],c['H2'])
N=0;M=0
for n in range(9):
 A=Counter();B=Counter();ka=kb=0
 for t in tilings(n):
  s=path(t);assert untiling(s)==t and mon_t(t)==mon_s(s);A[mon_t(t)]+=1;ka+=1
 for s in histories(n):
  t=untiling(s);assert path(t)==s and mon_t(t)==mon_s(s);B[mon_s(s)]+=1;kb+=1
 assert A==B and ka==kb
 for k in range(n//2+1):
  for r in range(n-2*k+1):
   assert A[r,n-2*k-r,k]==comb(n-k,k)*comb(n-2*k,r)*factorial(r)
 N+=ka;M+=len(A)
 print(n,ka,len(A))
print('PASS',N,'each-direction decorated object matches,',M,'monomial coefficients')
