"""Full actual centered-projection direct source trace rows in invariant partition coordinates.
No source-degree sampling. Keeps d6 redundant coefficient slots."""
from functools import lru_cache
from itertools import product,permutations
from collections import defaultdict
import sys,json
import trace5 as t
import compressed_affine as ca
D=int(sys.argv[1]);root=str(__import__('pathlib').Path(__file__).resolve().parent)+'/'
@lru_cache(None)
def factor(a):
 return sum(__import__('math').prod(4 if x==y else -1 for y in a) for x in range(5))//5
@lru_cache(maxsize=200000)
def compatible(a):
 out=[]
 for p in ca.partitions(len(a)):
  val=1
  for j in set(p):val*=factor(tuple(x for x,b in zip(a,p) if b==j))
  if val:out.append((p,val))
 return out
def normp(w):
 sd={};ad={};out=[]
 for s,a in w:
  if s not in sd:sd[s]=len(sd);ad[s]={}
  out.append((sd[s],ad[s].setdefault(a,len(ad[s]))))
 return tuple(out)
@lru_cache(maxsize=400000)
def canp(w):
 if not w:return ()
 z=w[::-1]
 return min(normp(v[i:]+v[:i]) for v in (w,z) for i in range(len(w)))
@lru_cache(maxsize=200000)
def coeff_reduced(w):
 w=canp(w)
 if not w:return ((0,1),)
 ix=[[i for i,z in enumerate(w) if z[0]==s] for s in range(max(z[0] for z in w)+1)]
 if any(len(ii)==1 for ii in ix):return ()
 opts=[compatible(tuple(w[i][1] for i in ii)) for ii in ix]
 row=defaultdict(int)
 for pp in product(*opts):
  z=[None]*len(w);val=1
  for s,(p,c) in enumerate(pp):
   val*=c
   for i,b in zip(ix[s],p):z[i]=(s,b)
  row[ca.key(tuple(z))]+=val
 return tuple(sorted((k,c) for k,c in row.items() if c))
@lru_cache(maxsize=200000)
def coeff(w):
 # reduce adjacent centered projection factors by exact multiplication,
 # including cyclic boundary. Canonicalize only fully reduced words.
 n=len(w)
 if n<2:return coeff_reduced(w)
 for i in range(n):
  j=(i+1)%n
  if w[i][0]!=w[j][0]:continue
  # rotate pair to start to avoid boundary distinction
  z=w[i:]+w[:i]
  a,b=z[0],z[1];rest=z[2:];rows=defaultdict(int)
  terms=[(3,(a,)+rest),(4,rest)] if a==b else [(-1,(a,)+rest),(-1,(b,)+rest),(-1,rest)]
  for c,v in terms:
   for k,d in coeff(v):rows[k]+=c*d
  return tuple(sorted((k,c) for k,c in rows.items() if c))
 return coeff_reduced(w)
@lru_cache(None)
def label_patterns(k):
 out=[]
 def rec(a,m):
  if len(a)==k:out.append(a);return
  for i in range(min(m+1,4)):rec(a+(i,),max(m,i+1))
 rec((),0);return out
@lru_cache(None)
def unused_basis(k):
 # Exact row basis of complete invariant-tensor evaluations on the W basis.
 if k==0:return [()]
 if k==1:return []
 ps=ca.partitions(k); piv={};out=[]
 for a in label_patterns(k):
  row={}
  for i,p in enumerate(ps):
   c=1
   for j in set(p):c*=factor(tuple(x for x,b in zip(a,p) if b==j))
   if c:row[i]=ca.Fraction(c)
  while row:
   k0=max(row);c=row[k0]
   if k0 not in piv:
    piv[k0]={j:a/c for j,a in row.items()};out.append(a);break
   for j,cc in piv[k0].items():
    v=row.get(j,0)-c*cc
    if v:row[j]=v
    else:row.pop(j,None)
 assert len(out)==len(ps) # count<=5 in degree12 context
 return out
def contexts(L,m):
 # Complete setting-pattern representatives, with source axes fixed0.
 # Every centered source trace is S5-invariant in unused setting variables.
 # Choose exact evaluation row basis there rather than all label patterns.
 def normpat(p):
  sd={0:0};out=[];q1=1;q2=m+1
  for s in p:
   if s not in sd:
    if s<=m:sd[s]=q1;q1+=1
    else:sd[s]=q2;q2+=1
   out.append(sd[s])
  return tuple(out)
 def rec(w,counts):
  if (not w or w[-1]!=0) and w<=normpat(w[::-1]) and all(counts[s]>=1 for s in range(1,m+1)) and all(counts[s]!=1 for s in range(m+1,4)):
   ix=[[i for i,z in enumerate(w) if z==s] for s in range(4)]
   opts=[label_patterns(len(ii)) if s<=m else unused_basis(len(ii)) for s,ii in enumerate(ix)]
   for pp in product(*opts):
    v=[None]*len(w)
    for s,ii in enumerate(ix):
     for i,a in zip(ii,pp[s]):v[i]=(s,a+(1 if s<=m else 0))
    yield tuple(v)
  if len(w)==L:return
  for s in range(4):
   if not w and s==0:continue
   if w and w[-1]==s:continue
   if counts[s]==0:
    if 1<=s<=m and any(counts[j]==0 for j in range(1,s)):continue
    if s>m and any(counts[j]==0 for j in range(m+1,s)):continue
   c=counts.copy();c[s]+=1
   yield from rec(w+(s,),c)
 yield from rec((),[0]*4)
def srcrow(v,m):
 r=defaultdict(int);a=((0,0),)
 for p in permutations(tuple((s,0) for s in range(1,m+1))):
  for l,e in product([(),a],repeat=2):
   for k,c in coeff(l+p+e+v):r[k]+=c
 return {k:c for k,c in r.items() if c}
def main():
 rows=set();num=0
 # seed existing exact Fourier rows if desired; basis coefficient keys shared.
 if len(sys.argv)>2:
  d=json.load(open(sys.argv[2]));old=[ca.key(tuple(tuple(z) for z in w)) for w in d['keys']]
  rows={t.primitive({old[k]:c for k,c in r}) for r in d['rows']}
  print('seed',len(rows),len(ca.keys),flush=True)
 for m in [1,2,3]:
  for i,v in enumerate(contexts(D-m-2,m)):
   r=t.primitive(srcrow(v,m))
   if r:rows.add(r)
   if i%100000==0:print('contexts',m,i,'rows',len(rows),'keys',len(ca.keys),flush=True)
  print('cohort',m,'contexts',i+1,'rows',len(rows),'keys',len(ca.keys),flush=True);num+=i+1
 piv=t.eliminate(ca.keys,rows)
 json.dump({'keys':[list(k) for k,i in sorted(ca.keys.items(),key=lambda z:z[1])],'rows':list(rows),'piv':{p:{j:str(c) for j,c in r.items()} for p,r in piv.items()}},open(root+f'projection{D}.json','w'))
 print('total contexts',num,flush=True)
if __name__=='__main__':main()
