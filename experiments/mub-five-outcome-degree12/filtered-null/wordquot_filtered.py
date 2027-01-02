"""Exact operator word quotient by direct defining polynomial transports.
No cyclic reduction of operator words; all relations pre-degree<=6."""
from itertools import product,combinations,permutations
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import gcd
import json,sys
ROOT=str(__import__('pathlib').Path(__file__).resolve().parent)+'/'
MAX=int(sys.argv[1]); LET=tuple((s,a) for s in range(4) for a in range(1,5))
def red(w):
 z=[]
 for s,a in w:
  if z and z[-1][0]==s:a=(a+z.pop()[1])%5
  if a:z.append((s,a))
 return tuple(z)
def charge(w):return tuple(sum(a for s,a in w if s==j)%5 for j in range(4))
def add(a,b):return tuple((x+y)%5 for x,y in zip(a,b))
def sub(a,b):return tuple((x-y)%5 for x,y in zip(a,b))
def ws(L,ch=None):
 out=[]
 def rec(w,q):
  if ch is None or tuple(q)==ch:out.append(w)
  if len(w)==L:return
  if ch is not None and sum(a!=b for a,b in zip(q,ch))>L-len(w):return
  for s,a in LET:
   if w and w[-1][0]==s:continue
   c=q.copy();c[s]=(c[s]+a)%5;rec(w+((s,a),),c)
 rec((),[0]*4);return out
@lru_cache(None)
def contexts(budget,delta):
 out=[]
 # exact pre-degree bound on both sides
 for l in range(budget+1):
  for left in bylength[l]:
   for rr in range(budget-l+1):
    for right in bycharge[rr].get(sub(delta,charge(left)),[]):
     out.append((left,right))
 return out
bylength=defaultdict(list);bycharge=defaultdict(lambda:defaultdict(list))
for w in ws(3):
 bylength[len(w)].append(w);bycharge[len(w)][charge(w)].append(w)
def sources():
 for m in [1,2,3]:
  for s in range(4):
   for ts in combinations([j for j in range(4) if j!=s],m):
    for aa in product(range(1,5),repeat=m):
     others=tuple(zip(ts,aa))
     for q in range(5):
      terms=defaultdict(int)
      for p in permutations(others):
       for a in range(5):
        b=(q-a)%5
        w=(((s,a),) if a else ())+p+(((s,b),) if b else ())
        terms[red(w)]+=1
      yield MAX-m-2,charge(next(iter(terms))),tuple(terms.items())
SRC=[x for x in sources() if x[0]>=0]
print('sources',len(SRC),flush=True)
for B in range(5):
 ch=tuple(1 if j<B else 0 for j in range(4))
 W=sorted(ws(MAX,ch),key=lambda w:(len(w),w));keys={w:i for i,w in enumerate(W)}
 print('block',B,'words',len(W),flush=True)
 rows=set()
 for budget,sc,terms in SRC:
  for left,right in contexts(budget,sub(ch,sc)):
   r=defaultdict(int)
   for w,c in terms:r[keys[red(left+w+right)]]+=c
   r={j:c for j,c in r.items() if c}
   if r:
    g=gcd(*r.values());sign=1 if r[min(r)]>0 else -1
    rows.add(tuple(sorted((j,c//g*sign) for j,c in r.items())))
 print('relations',len(rows),flush=True)
 piv={}
 for k,row in enumerate(sorted(rows,key=lambda r:(len(r),r))):
  r={i:F(c) for i,c in row}
  while r:
   p=max(r);c=r[p]
   if p not in piv:piv[p]={j:a/c for j,a in r.items()};break
   for j,a in piv[p].items():
    v=r.get(j,0)-c*a
    if v:r[j]=v
    else:r.pop(j,None)
  if k%20000==0:print('eliminate',k,len(piv),flush=True)
 free=[w for i,w in enumerate(W) if i not in piv]
 print('quotient',B,'rank',len(piv),'free',len(free),flush=True)
 json.dump({'wordcount':len(W),'rowcount':len(rows),'rank':len(piv),'basis':free,'words':W,'piv':{str(i):{str(j):str(c) for j,c in r.items()} for i,r in piv.items()}},open(ROOT+f'wordquot{2*MAX}_{B}.json','w'))
