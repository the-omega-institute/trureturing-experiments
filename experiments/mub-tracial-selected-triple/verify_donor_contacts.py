import json,itertools as it
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import gzip,hashlib
raw=gzip.decompress((Path(__file__).resolve().parent.parent / 'designolle-farkas-four-setting-three-outcome' / 'certificate.json.gz').read_bytes())
assert hashlib.sha256(raw).hexdigest()=='d54e935af75f4e69428fdcf695e57d486413cbb2f15a50819a5d7d077fdd913a'
D=json.loads(raw);mt=[0,1,1,2,2,3,3];W=[()]+[w for l in range(1,4) for w in it.product(range(7),repeat=l) if all(mt[a]!=mt[b]for a,b in zip(w,w[1:]))];K={w:i for i,w in enumerate(W)}
def red(w):
 z=[]
 for a in w:
  if z and mt[z[-1]]==mt[a]:
   if z[-1]!=a:return None
  else:z.append(a)
 return tuple(z)
def add(r,w,c):
 w=red(w)
 if w is None:return
 k=K[w];r[k]+=c
def row(terms):
 r=defaultdict(F)
 for w,c in terms:add(r,w,F(c))
 return {k:c for k,c in r.items() if c}
P={}
def rem(r,stop=False):
 r=dict(r);res={}
 while r:
  k=max(r);c=r[k]
  if k not in P:
   if stop:return r
   res[k]=r.pop(k);continue
  for j,v in P[k].items():
   z=r.get(j,0)-c*v
   if z:r[j]=z
   else:r.pop(j,None)
 return res
for R in D['marginal_basis']:
 r=rem({i:F(c) for i,c in enumerate(R) if F(c)},True)
 if r:
  k=max(r);c=r[k];P[k]={j:v/c for j,v in r.items()}
assert len(P)==127
print('rank',len(P))
T={
 'other pair':[((1,3,1),1),((1,),-F(1,3))],
 'anchored triangle':[((0,1,3),1),((0,3,1),1),((),-F(2,9))],
 'other cubic':[(w,1)for w in it.permutations([1,3,5])]+[(w,-1)for w in it.permutations([1,3,5],2)]+[((i,),F(2,3))for i in [1,3,5]]+[((),-F(2,9))],
 'other sandwich triple':[((1,3,5),1),((1,5,3),1)],
}
for name,f in T.items():
 r=rem(row(f));print(name,'in span',not r)
 if name in ('other pair','anchored triangle'):assert not r
 elif name=='other cubic':assert r

# Charge-completeness via actual retained labels and omitted outcome expansion.
def exword(w):
 from itertools import product
 C=defaultdict(F)
 for terms in product(*w):
  z=red(tuple(i for i,c in terms if i is not None))
  if z is None:continue
  c=F(1)
  for j,v in terms:c*=v
  C[z]+=c
 return C
def evalpoly(terms):
 r=defaultdict(F)
 for w,c in terms:
  for z,v in exword(w).items():r[K[z]]+=c*v
 return {i:v for i,v in r.items()if v}
P0=[(0,F(1))]
def sel(g,b):
 if b<2:return [(1+2*g+b,F(1))]
 return [(None,F(1)),(1+2*g,F(-1)),(2+2*g,F(-1))]
assert not rem(row([((0,),1),((),-1)]))
N=0
for g,h in it.permutations(range(3),2):
 for b,c in it.product(range(3),repeat=2):
  Q=sel(g,b);R=sel(h,c)
  for f in [([Q,R,Q],F(1)),]:pass
  assert not rem(evalpoly([([Q,R,Q],F(1)),([Q],F(-1,3))]))
  assert not rem(evalpoly([([P0,Q,R],F(1)),([P0,R,Q],F(1)),([],F(-2,9))]))
  N+=2
for g in range(3):
 for b in range(3):
  Q=sel(g,b)
  assert not rem(evalpoly([([P0,Q,P0],F(1)),([],F(-1,3))]))
  N+=1
print('PASS actual donor rank127, all',N,'literal contacts including omitted labels')
