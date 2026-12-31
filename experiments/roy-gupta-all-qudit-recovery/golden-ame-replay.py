from functools import lru_cache
from itertools import product, combinations
from collections import defaultdict

# Transcribed from Albert Rico, "A note on Thirty-six entangled officers of Euler",
# Feb 14 2023, equations (3)-(5), linked by the original paper Supplement II [14]:
# https://chaos.if.uj.edu.pl/~karol/Maestro7/files/data2/Note_AME(4,6).pdf
A={0:"2346 4633 4644 5341 6322",1:"1636 3415 4115",2:"2335 2513",3:"1451 2616 3426 6414",4:"4531",5:"1534 1543 4212 4456 4465 5516",7:"1462 4354 6423",9:"2625",10:"4542 6311 5332",12:"3653",13:"4363",14:"2524 3664",15:"1645 4221 5525",16:"6652 6661",18:"1355 1366",19:"4126"}
B={0:"1452 1461 1533 1544 4222",1:"2514 3663",2:"5515",3:"1356 1365",4:"2615 3425",5:"2523 6321",6:"6424",7:"4541 5331",8:"5526",9:"6651",10:"3416 4211 4455 4466",12:"1646",13:"2345 5342 6662",14:"1635 4116 4353 6413",15:"3654 4634 4643 6312",16:"4125 4364",17:"4532",18:"2626",19:"2336"}
C={0:"1112 1121 2152 5256 5433 5611 5622 6134 6245",1:"6555",2:"3241 3232",5:"3314",6:"2442",7:"2253 3562",8:"3135",10:"2431 2161 5163 5265 5444 6143",11:"6566",13:"3551",14:"5154",16:"3146 6236",17:"1213",19:"2264 1224 3323"}

# Exact Z[z]/Phi20 with Phi20=z^8-z^6+z^4-z^2+1, z=exp(i*pi/10).
ZERO=(0,)*8; ONE=(1,)+(0,)*7
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-u for u in x)
def scale(x,n):return tuple(n*u for u in x)
def reduce(v):
 v=list(v)+[0]*max(0,8-len(v))
 for k in range(len(v)-1,7,-1):
  q=v[k]
  if q:
   v[k-2]+=q;v[k-4]-=q;v[k-6]+=q;v[k-8]-=q
 return tuple(v[:8])
@lru_cache(None)
def mul(x,y):
 if x==ZERO or y==ZERO:return ZERO
 w=[0]*15
 for i,a in enumerate(x):
  if a:
   for j,b in enumerate(y):
    if b:w[i+j]+=a*b
 return reduce(w)
@lru_cache(None)
def powz(k):return reduce([0]*(k%20)+[1])
@lru_cache(None)
def conj(x):
 t=ZERO
 for k,a in enumerate(x):
  if a:t=add(t,scale(powz(-k),a))
 return t
def sq(x):return mul(x,x)
def powpoly(x,k):
 r=ONE
 for _ in range(k):r=mul(r,x)
 return r

phi=add(powz(2),powz(-2));ratioC=add(powz(1),powz(-1))
assert sq(phi)==add(phi,ONE)
assert sq(ratioC)==add(ONE,sq(phi))
D=scale(sq(ratioC),2) # true amplitudes are a*f, a^2=1/D
assert D==add(scale(ONE,4),scale(phi,2))
tensor={}
for data,ratio in [(A,ONE),(B,phi),(C,ratioC)]:
 for power,ls in data.items():
  for term in ls.split():
   k=tuple(int(x)-1 for x in term)
   assert k not in tensor
   tensor[k]=mul(ratio,powz(power))
assert len(tensor)==112 and sum(map(lambda d:sum(len(s.split()) for s in d.values()),[A,B,C]))==112
# All pair reductions of a normalized state are identity/d^2 if the
# three flattenings of pre-normalization U have Gram D*I exactly.
six=range(6);pairs=[(0,1),(0,2),(0,3)]
flat_checks=0
for a,b in pairs:
 c,e=[i for i in range(4) if i not in (a,b)]
 rows={(i,j):{} for i,j in product(six,repeat=2)}
 for k,v in tensor.items():rows[k[a],k[b]][k[c],k[e]]=v
 for r,q in product(rows,repeat=2):
  value=ZERO
  for col,x in rows[r].items():
   value=add(value,mul(x,conj(rows[q].get(col,ZERO))))
  assert value==(D if r==q else ZERO),(a,b,r,q,value)
  flat_checks+=1
print('actual published golden AME tensor',len(tensor),'exact three-flattening Gram checks',flat_checks)

# Independently exercise actual nonmonomial golden V in recursive splits.
V=defaultdict(dict)
for (a,g,s1,s2),v in tensor.items():V[(a,g)][(s1,s2)]=v

def split_last(W,V,d):
 Y={}
 for inp,old in W.items():
  for g in range(d):
   out=defaultdict(lambda:ZERO)
   for u,x in old.items():
    for (v,w),y in V[u[-1],g].items():
     key=u[:-1]+(v,w)
     out[key]=add(out[key],mul(x,y))
   Y[inp+(g,) ]={k:v for k,v in out.items() if v!=ZERO}
 return Y

def test_trace(W,d,m,diag_norm):
 gauge=list(product(range(d),repeat=m-1))
 controls=0;products=0
 for i in range(m):
  expected_keys=set(product(range(d),repeat=m-1))
  for a,b in product(range(d),repeat=2):
   out=defaultdict(lambda:ZERO)
   for g in gauge:
    u=W[(a,)+g];v=W[(b,)+g]
    buckets=defaultdict(list)
    for t,y in v.items():buckets[t[i]].append((t,y))
    for s,x in u.items():
     for t,y in buckets[s[i]]:
      k=s[:i]+s[i+1:],t[:i]+t[i+1:]
      out[k]=add(out[k],mul(x,conj(y)));products+=1
   out={k:v for k,v in out.items() if v!=ZERO}
   if a==b:assert out=={(k,k):diag_norm for k in expected_keys},(i,a,b,len(out))
   else:assert not out,(i,a,b,len(out))
   controls+=1
 return controls,products
W={(a,):{(a,):ONE} for a in six}
for m in (2,3,4):
 W=split_last(W,V,6)
 controls,products=test_trace(W,6,m,powpoly(D,m-1))
 print('golden recursive exact m',m,'unit matrix controls',controls,'sparse products',products)

# Monomial seeds odd residue dimensions, GF4, GF8 respectively.
# Check all six two-coordinate projections, including the nontrivial mixed pair.
def gf_x(g,m,irr):
 y=g<<1
 if y&(1<<m):y^=irr
 return y
cases=[(d,lambda x,y,d=d:(x+y)%d,lambda x,y,d=d:(x+2*y)%d) for d in (3,5,7,9,15)]
cases += [(4,lambda x,y:x^y,lambda x,y:x^gf_x(y,2,0b111)),(8,lambda x,y:x^y,lambda x,y:x^gf_x(y,3,0b1011))]
mon_checks=0
for d,p,q in cases:
 table=[(a,g,p(a,g),q(a,g)) for a,g in product(range(d),repeat=2)]
 for i,j in combinations(range(4),2):
  assert len({(row[i],row[j]) for row in table})==d*d
 mon_checks+=6
print('monomial OLS panels',len(cases),'pair projection controls',mon_checks)
