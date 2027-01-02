"""Exact full charged-word symmetry sectors for S_b x (C4 wreath S_(4-b)).
Produces sparse coefficient polynomials spanning one multiplicity block per
little-group irrep. No positivity or physical existence assumed."""
from itertools import product,permutations,combinations_with_replacement
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import factorial,gcd
import sympy as s
import json,sys
root=str(__import__('pathlib').Path(__file__).resolve().parent)+'/';D=int(sys.argv[1]);b=int(sys.argv[2])
LET=tuple((s,a) for s in range(4) for a in range(1,5))
def ws(L,ch):
 out=[]
 def rec(w,q):
  if tuple(q)==ch:out.append(w)
  if len(w)==L:return
  if sum(a!=b for a,b in zip(q,ch))>L-len(w):return
  for i,a in LET:
   if w and w[-1][0]==i:continue
   c=q.copy();c[i]=(c[i]+a)%5;rec(w+((i,a),),c)
 rec((),[0]*4);return out
def comp(p,q):return tuple(p[q[i]] for i in range(len(p)))
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def cyc(p):
 seen=set();out=[]
 for i in range(len(p)):
  if i in seen:continue
  n=0;j=i
  while j not in seen:seen.add(j);n+=1;j=p[j]
  out.append(n)
 return tuple(sorted(out,reverse=True))
def irreps(n):
 P=list(permutations(range(n)));e=tuple(range(n))
 if n<=1:return [('triv',1,{e:F(1)})]
 cls={2:[(1,1),(2,)],3:[(1,1,1),(2,1),(3,)],4:[(1,1,1,1),(2,1,1),(2,2),(3,1),(4,)]}[n]
 if n==2:rows=[('triv',[1,1],[(e,1)]),('sign',[1,-1],[(e,1)])]
 elif n==3:
  H=[(p,1) for p in P if p[2]==2]
  rows=[('triv',[1,1,1],[(e,1)]),('sign',[1,-1,1],[(e,1)]),('std',[2,0,-1],H)]
 else:
  H=[(p,1) for p in P if p[3]==3];Hs=[(p,sign(p)) for p in P if p[3]==3]
  K=[(p,1) for p in P if set(p[:2])=={0,1}]
  rows=[('triv',[1,1,1,1,1],[(e,1)]),('sign',[1,-1,1,1,-1],[(e,1)]),
        ('std',[3,1,-1,0,-1],H),('sgnstd',[3,-1,-1,0,1],Hs),('22',[2,0,2,-1,0],K)]
 out=[]
 for name,chi,H in rows:
  ch=dict(zip(cls,chi));d=chi[0]
  assert sum(ch[cyc(h)]*sg for h,sg in H)==len(H)
  coeff=defaultdict(F)
  for p in P:
   for h,sg in H:coeff[comp(p,h)]+=F(d*ch[cyc(p)]*sg,len(P)*len(H))
  coeff={p:c for p,c in coeff.items() if c}
  assert coeff.get(e,0)==F(d,len(P)) # trace on regular representation rank d
  out.append((name,d,coeff))
 return out
# exact Gaussian rationals represented as pair Fractions.
def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def phase(k):return [(F(1),F(0)),(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1))][k%4]
def cscale(a,r):return a[0]*r,a[1]*r
LOG={1:0,2:1,4:2,3:3};INV={1:1,2:3,3:2,4:4}
W=sorted(ws(D//2,tuple(1 if j<b else 0 for j in range(4))),key=lambda w:(len(w),w))
keys={w:i for i,w in enumerate(W)}
def can_scale(w,lam):
 ad={};out=[];ph=0
 for j,a in w:
  if j<b:out.append((j,a));continue
  if j not in ad:ad[j]=INV[a];ph+=lam[j-b]*LOG[a]
  out.append((j,a*ad[j]%5))
 if any(lam[j-b] and j not in ad for j in range(b,4)):return None,None
 return tuple(out),phase(ph)
def proj_scale(w,lam):
 pres=sorted({j for j,a in w if j>=b});out={}
 for ex in product(range(4),repeat=len(pres)):
  sc={j:pow(2,k,5) for j,k in zip(pres,ex)}
  z=tuple((j,a*sc.get(j,1)%5) for j,a in w)
  c=cscale(phase(-sum(lam[j-b]*k for j,k in zip(pres,ex))),F(1,4**len(pres)))
  out[keys[z]]=c
 return out
sectors=[];total=0
for lam in combinations_with_replacement(range(4),4-b):
 # size of full permutation orbit of scaling characters
 mult=factorial(4-b)//__import__('math').prod(factorial(lam.count(j)) for j in range(4))
 groups=[]
 if b:groups.append(tuple(range(b)))
 groups += [tuple(j for j in range(b,4) if lam[j-b]==i) for i in range(4) if i in lam]
 choices=[irreps(len(q)) for q in groups]
 reps=set()
 for w in W:
  r,c=can_scale(w,lam)
  if r is not None:reps.add(r)
 reps=sorted(reps)
 # all residual permutations and their coefficient choices
 for rr in product(*choices):
  dim=__import__('math').prod(z[1] for z in rr)
  pc={}
  for pp in product(*(list(z[2]) for z in rr)):
   g=list(range(4));c=F(1)
   for grp,p,z in zip(groups,pp,rr):
    c*=z[2][p]
    for i,j in enumerate(grp):g[j]=grp[p[i]]
   pc[tuple(g)]=c
  # project each scaling rep; small independent orbit blocks
  remaining=set(reps);basis=[];pb=[]
  allperms=[]
  for pp in product(*(list(permutations(range(len(q)))) for q in groups)):
   g=list(range(4))
   for grp,p in zip(groups,pp):
    for i,j in enumerate(grp):g[j]=grp[p[i]]
   allperms.append(tuple(g))
  while remaining:
   w=min(remaining);orb=sorted({can_scale(tuple((g[j],a) for j,a in w),lam)[0] for g in allperms})
   remaining.difference_update(orb);ix={r:i for i,r in enumerate(orb)};L=len(orb)
   mat=s.zeros(L)
   for j,z in enumerate(orb):
    for g,c in pc.items():
     r,ph=can_scale(tuple((g[k],a) for k,a in z),lam)
     mat[ix[r],j]+=s.Rational(c.numerator,c.denominator)*(s.Rational(ph[0].numerator,ph[0].denominator)+s.I*s.Rational(ph[1].numerator,ph[1].denominator))
   rank=s.simplify(s.trace(mat));assert rank.is_Integer and rank>=0
   if rank==0:continue
   _,piv=mat.rref();assert len(piv)==rank
   # selected actual word representatives; sparse exact projected polys
   for j in piv:
    z=orb[j];basis.append(keys[z]);coeff=defaultdict(lambda:(F(0),F(0)))
    for g,c in pc.items():
     r,ph=can_scale(tuple((g[k],a) for k,a in z),lam)
     cp=cscale(ph,c)
     for i,a in proj_scale(r,lam).items():coeff[i]=cadd(coeff[i],cmul(cp,a))
    pb.append([(i,str(a[0]),str(a[1])) for i,a in sorted(coeff.items()) if any(a)])
  total+=mult*dim*len(basis)
  if basis:
   sectors.append({'lambda':lam,'irreps':[z[0] for z in rr],'multiplicity':mult*dim,'basis':basis,'polys':pb})
   print('sector',lam,[z[0] for z in rr],'dim',len(basis),'copies',mult*dim,flush=True)
print('TOTAL original',len(W),'covered dims',total,'sectors',len(sectors),flush=True)
assert total==len(W)
json.dump({'words':W,'sectors':sectors},open(root+f'symsectors{D}_{b}.json','w'))
