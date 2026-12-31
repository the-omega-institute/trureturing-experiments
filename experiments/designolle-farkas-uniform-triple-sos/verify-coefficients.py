#!/usr/bin/env python3
"""Exact universal k=3 SOS coefficient replay. Python + SymPy (no SDP).
Rebuild formal summed-word coefficients from the explicit amplitudes, then
verify every original identity over Q(v). No Gaussian-elimination/pivot data.
"""
import json,gzip,sys,itertools as it,collections as co,functools as ft,time
from pathlib import Path
from fractions import Fraction as F
from sympy.polys.fields import field
from sympy.polys.domains import QQ
base=Path(__file__).resolve().parent
def read(p):
 p=Path(p)
 return json.loads(gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes())
A=read(base/'amplitudes.json');G=read(sys.argv[1] if len(sys.argv)>1 else base/'gram.json.gz');T=read(base/'congruence.json')
# Sparse rational Laurent polynomial in n,c, reducing c^3=3c/n+2/n^2.
def decpoly(x):return {(a,b):F(z)for a,b,z in x if F(z)}
def add(p,q):
 z=dict(p)
 for k,x in q.items():
  z[k]=z.get(k,F(0))+x
  if not z[k]:z.pop(k)
 return z
def times(p,q):
 z=co.defaultdict(F)
 for (a,b),x in p.items():
  for (i,j),y in q.items():z[a+i,b+j]+=x*y
 for b in range(max((b for a,b in z),default=0),2,-1):
  for a,k in list(z):
   if k==b:
    x=z.pop((a,b));z[a-1,b-2]+=3*x;z[a-2,b-3]+=2*x
 return {k:x for k,x in z.items()if x}
def scale(p,s=F(1),ex=0):return {(a+ex,b):s*x for (a,b),x in p.items()if s*x}
PB=[{tuple(w):decpoly(x)for w,x in a}for a in A['PB']]
B=[{tuple(w):decpoly(x)for w,x in a}for a in A['B']]
inds=A['bi'];sizes=[len(PB)]+[len(a)for a in inds]
assert sizes==G['sizes']==[27,9,14,14,25]
assert all(len(w)<=4 and all(a in (0,1,2)for a in w) and all(a!=b for a,b in zip(w,w[1:]))for a in PB+B for w in a)
assert all(0<=k<len(B)for z in inds for k in z)
# Symbolic sums over unrestricted full outcome labels. Label=(setting,slot).
# This is an independent literal completeness reducer: a list of simultaneous
# substitutions, not the numeric retained-label orbit expansion used previously.
@ft.lru_cache(None)
def canonical(word,labels,eq=()):
 word=list(word);sums=set(labels);power=0
 def identify(x,y):
  nonlocal word
  assert x[0]==y[0] and x in sums and y in sums
  if x==y:return
  word=[x if a==y else a for a in word];sums.remove(y)
 for x,y in eq:identify(x,y)
 while True:
  # Every adjacent equal-setting pair imposes equality of its outcome labels.
  hit=False
  for j in range(len(word)-1):
   a,b=word[j:j+2]
   if a[0]==b[0]:
    if a!=b:identify(a,b)
    word.pop(j+1);hit=True;break
  if hit:continue
  # Independent unrestricted singleton labels sum to identity.
  k=next((a for a in sorted(sums)if word.count(a)<2),None)
  if k is None:break
  if k in word:word.remove(k)
  else:power+=1
  sums.remove(k)
 # First occurrence numbering of variables per setting; no distinctness imposed.
 labels={};counts=[0,0,0];out=[]
 for a in word:
  if a not in labels:labels[a]=10*a[0]+counts[a[0]];counts[a[0]]+=1
  out.append(labels[a])
 return tuple(out),power
rows=co.defaultdict(dict)
def put(key,j,z):
 row=rows[key];p=add(row.get(j,{}),z)
 if p:row[j]=p
 else:row.pop(j,None)
pvar=list(it.combinations_with_replacement(range(len(PB)),2));wvar=[];start=time.time()
# Parent averaged over six setting permutations, all literal words retained.
for j,(a,b) in enumerate(pvar):
 for k,l in [(a,b)]if a==b else [(a,b),(b,a)]:
  for w,x in PB[k].items():
   for w2,y in PB[l].items():
    z=scale(times(x,y),F(1,6))
    for p in it.permutations(range(3)):
     u=tuple((p[i],0)for i in w[::-1]+w2)
     for mode in [0,1]:
      active=tuple((a,0)for a in range(mode,3))
      key,deg=canonical(u,active);put((mode,key),j,scale(z,ex=deg))
# Marginal's full permutation-covariance kernels: standard factor delta−1/n.
labels=((1,0),(1,1),(2,0),(2,1))
for sec,idxs in enumerate(inds):
 qstd,rstd=divmod(sec,2)
 for a,b in it.combinations_with_replacement(range(len(idxs)),2):
  j=len(pvar)+len(wvar);wvar.append((sec,a,b))
  for k,l in [(idxs[a],idxs[b])]if a==b else [(idxs[a],idxs[b]),(idxs[b],idxs[a])]:
   for w,x in B[k].items():
    for w2,y in B[l].items():
     u=tuple((i,0)for i in w[::-1])+tuple((i,0 if i==0 else 1)for i in w2)
     z=times(x,y)
     for qdelta,rdelta in it.product([False,True]if qstd else [False],[False,True]if rstd else [False]):
      eq=tuple([((1,0),(1,1))]*qdelta+[((2,0),(2,1))]*rdelta)
      p=-(qstd and not qdelta)-(rstd and not rdelta);sgn=(-1)**(-p)
      key,d=canonical(u,labels,eq);put((1,key),j,scale(z,F(-sgn),ex=p+d))
rows={k:r for k,r in rows.items()if r}
print('independent explicit-amplitude coefficient construction',len(rows),'rows',len(pvar)+len(wvar),'variables',sum(map(len,rows.values())),'nonzero entries',flush=True)
# Evaluate normalized parameter v. T may only have Laurent poles at v=0.
R,v=field('v',QQ);n=32/(v**4*(v*v+6));c=v*v*(v*v+6)/8
def q(x):x=F(x);return R(x.numerator)/x.denominator
def dec(x):
 def p(z):return sum((q(a)*v**k for k,a in z),R.zero)
 return p(x[0])/p(x[1])
@ft.lru_cache(None)
def coef(x):return sum((q(a)*n**j*c**k for (j,k),a in x),R.zero)
def mul(A,B):return [[sum((a*b for a,b in zip(row,col)if a and b),R.zero)for col in zip(*B)]for row in A]
raw=[];off=0
for r,C in zip(sizes,T):
 M=[[R.zero for _ in range(r)]for __ in range(r)]
 for i,j in it.combinations_with_replacement(range(r),2):M[i][j]=M[j][i]=dec(G['entries'][off]);off+=1
 S=[[dec(x)for x in row]for row in C['T']]
 assert all(len(x.denom)==1 for row in S for x in row), 'non-monomial congruence denominator'
 W=mul(S,mul(M,list(map(list,zip(*S)))))
 raw += [W[i][j]for i,j in it.combinations_with_replacement(range(r),2)]
assert off==len(G['entries'])==len(pvar)+len(wvar)
print('exact Gram congruence',len(raw),'entries','sec',time.time()-start,flush=True)
# Common denominators convert all identities to exact polynomial arithmetic.
dg=R.one.denom
for f in raw:dg=dg.lcm(f.denom)
gs=[f.numer*dg.exquo(f.denom)for f in raw]
da=R.one.denom;rr=[]
for key,row in sorted(rows.items()):
 z={j:coef(tuple(sorted(x.items())))for j,x in row.items()}
 for f in z.values():da=da.lcm(f.denom)
 rr.append((key,z))
eta=(1+c)/3;da=da.lcm(eta.denom)
for k,(key,row) in enumerate(rr):
 acc=R.one.numer*0
 for j,x in row.items():acc+=gs[j]*(x.numer*da.exquo(x.denom))
 rhs=R.one if key==(0,()) else eta if key==(1,(0,)) else R.zero
 if rhs:acc-=dg*rhs.numer*da.exquo(rhs.denom)
 assert not acc,(k,key,str(acc)[:300])
 if k%200==0:print('original exact row',k,'sec',time.time()-start,flush=True)
print('PASS all',len(rr),'original explicit-amplitude rational identities; no pivot data used','sec',time.time()-start,flush=True)
