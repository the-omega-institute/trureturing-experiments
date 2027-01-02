from functools import lru_cache
from itertools import product,permutations
from collections import defaultdict
from random import Random
from fractions import Fraction
import sys,json,trace5 as t
D=int(sys.argv[1]);rng=Random(20270102);root=str(__import__('pathlib').Path(__file__).resolve().parent)+'/'
@lru_cache(None)
def partitions(k):
 out=[]
 def rec(a,n):
  if len(a)==k:
   if all(a.count(i)>=2 for i in range(n)):out.append(a)
   return
  for i in range(n+1):rec(a+(i,),max(n,i+1))
 rec((),0);return out
@lru_cache(maxsize=None)
def compatible(a):
 return [p for p in partitions(len(a)) if all(sum(x for x,b in zip(a,p) if b==j)%5==0 for j in set(p))]
def norm2(w):
 sd={};bd={};o=[]
 for s,b in w:
  if s not in sd:sd[s]=len(sd);bd[s]={}
  o.append((sd[s],bd[s].setdefault(b,len(bd[s]))))
 return tuple(o)
@lru_cache(maxsize=400000)
def can2(w):
 if not w:return ()
 z=w[::-1]
 return min(norm2(v[i:]+v[:i]) for v in (w,z) for i in range(len(v)))
keys={():0}
def key(w):
 z=can2(w)
 if z not in keys:keys[z]=len(keys)
 return keys[z]
@lru_cache(maxsize=200000)
def coeff(w):
 w=t.canonical(w)
 if not w:return ((0,1),)
 ix=[[i for i,z in enumerate(w) if z[0]==s] for s in range(max(z[0] for z in w)+1)]
 opts=[compatible(tuple(w[i][1] for i in ii)) for ii in ix]
 row=defaultdict(int)
 for pp in product(*opts):
  z=[None]*len(w)
  for s,ii in enumerate(ix):
   for i,b in zip(ii,pp[s]):z[i]=(s,b)
  row[key(tuple(z))]+=1
 return tuple(sorted(row.items()))
def patwords(L,ch,m,q):
 out=[]
 def rec(w,counts):
  if len(w)<=L and all(counts[s]>=1 if ch[s] else counts[s]!=1 for s in range(4)):out.append(w)
  if len(w)==L:return
  for s in range(4):
   if w and w[-1]==s:continue
   if counts[s]==0:
    if 1<=s<=m and any(counts[j]==0 for j in range(1,s)):continue
    if s>m and any(counts[j]==0 for j in range(m+1,s)):continue
   c=counts.copy();c[s]+=1;rec(w+(s,),c)
 rec((),[0]*4);return out
def contexts(p,ch,m,q,budget):
 ix=[[i for i,z in enumerate(p) if z==s] for s in range(4)]
 opts=[]
 for s,ii in enumerate(ix):
  k=len(ii)
  if not k:opts.append([()]);continue
  aa=[]
  for a in product(range(1,5),repeat=k-1):
   z=(ch[s]-sum(a))%5
   if z==0:continue
   v=a+(z,)
   if (s>m or (s==0 and q==0)) and v[0]!=1:continue
   aa.append(v)
  opts.append(aa)
 if any(not o for o in opts):return []
 n=__import__('math').prod(map(len,opts))
 if n<=budget:vv=list(product(*opts))
 else:
  vv=set(tuple(rng.choice(o) for o in opts) for _ in range(budget*2));vv=list(vv)[:budget]
 out=[]
 for pp in vv:
  w=[None]*len(p)
  for s,ii in enumerate(ix):
   for i,a in zip(ii,pp[s]):w[i]=(s,a)
  out.append(tuple(w))
 return out
def srcrow(v,m,q):
 row=defaultdict(int)
 for pp in permutations(tuple((s,1) for s in range(1,m+1))):
  for a in range(5):
   b=(q-a)%5
   w=(((0,a),) if a else ())+pp+(((0,b),) if b else ())+v
   for k,c in coeff(w):row[k]+=c
 return {k:c for k,c in row.items() if c}
def main():
 rows=set()
 for m in [1,2,3]:
  for q in [0,1]:
   ch=tuple(-q%5 if i==0 else 4 if 1<=i<=m else 0 for i in range(4))
   ps=patwords(D-m-2,ch,m,q);print('patterns',m,q,len(ps),flush=True)
   for p in ps:
    for v in contexts(p,ch,m,q,10000 if D<=10 else 5):
     r=t.primitive(srcrow(v,m,q))
     if r:rows.add(r)
   print('rows',len(rows),'keys',len(keys),flush=True)
 # exact row elimination; variables are spanning coeff slots (not moments)
 piv=t.eliminate(keys,rows)
 json.dump({'keys':[list(k) for k,i in sorted(keys.items(),key=lambda z:z[1])],'rows':list(rows),'piv':{p:{j:str(c) for j,c in r.items()} for p,r in piv.items()}},open(root+f'compressed{D}.json','w'))
if __name__=='__main__':main()
