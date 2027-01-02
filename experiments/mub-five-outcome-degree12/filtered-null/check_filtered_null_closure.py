"""Check whether degree6 direct null space is closed under allowable degree<=6 transports."""
import json
from fractions import Fraction as F
from collections import defaultdict,Counter
L=[(s,a) for s in range(4) for a in range(1,5)]
def red(w):
 z=[]
 for s,a in w:
  if z and z[-1][0]==s:a=(a+z.pop()[1])%5
  if a:z.append((s,a))
 return tuple(z)
def charge(w):return tuple(sum(a for s,a in w if s==j)%5 for j in range(4))
def canmap(c):
 nz=[j for j,x in enumerate(c) if x]; zz=[j for j,x in enumerate(c) if not x]
 idx={j:i for i,j in enumerate(nz+zz)}
 sc={j:pow(x,-1,5) if x else 1 for j,x in enumerate(c)}
 return len(nz),idx,sc
D=[];P=[];K=[]
for b in range(5):
 d=json.load(open(f'wordquot12_{b}.json'))
 W=[tuple(tuple(z) for z in w) for w in d['words']]
 P.append({int(i):{int(j):F(c) for j,c in r.items()} for i,r in d['piv'].items()})
 D.append(W);K.append({w:i for i,w in enumerate(W)})
def reduce(r,piv):
 while r:
  i=max(r)
  if i not in piv:return r
  c=r[i]
  for j,a in piv[i].items():
   v=r.get(j,0)-c*a
   if v:r[j]=v
   else:r.pop(j,None)
 return r
ct=Counter();bad=Counter();examples=[]
for b in range(5):
 W=D[b]
 for i,r in sorted(P[b].items()):
  if len(W[i])>=6:continue
  for z in L:
   for side in [0,1]:
    U=defaultdict(F)
    for j,c in r.items():
     w=red((z,)+W[j] if side==0 else W[j]+(z,));U[w]+=c
    U={w:c for w,c in U.items() if c}
    if not U:continue
    C=charge(next(iter(U)));bb,idx,sc=canmap(C)
    R={K[bb][tuple((idx[s],a*sc[s]%5) for s,a in w)]:c for w,c in U.items()}
    V=reduce(R,P[bb]);ct[len(W[i])]+=1
    if V:
     bad[len(W[i])]+=1
     if len(examples)<3:
      examples.append({'b':b,'pivot':i,'degree':len(W[i]),'letter':z,'side':side,'source':[(W[j],str(c)) for j,c in r.items()],'residual':[(D[bb][j],str(c)) for j,c in V.items()]})
assert ct==Counter({5:44640,4:4960,3:160}) and not bad
print('checks',ct,'fails',bad)
json.dump(examples,open('filtered_null_failure.json','w'),indent=2)
