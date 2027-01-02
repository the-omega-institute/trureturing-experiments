"""Exact spanning of projected word sectors modulo direct operator relations."""
import json
from fractions import Fraction as F
import heapq
root=str(__import__('pathlib').Path(__file__).resolve().parent)+'/'
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def neg(a):return -a[0],-a[1]
def inv(a):d=a[0]*a[0]+a[1]*a[1];return a[0]/d,-a[1]/d
def cs(a,b):return a[0]*b,a[1]*b
zero=F(0),F(0)
out=[]
for b in range(5):
 src=json.load(open(root+f'wordquot12_{b}.json'));sec=json.load(open(root+f'symsectors12_{b}.json'));assert src['words']==sec['words']
 piv={int(i):{int(j):F(c) for j,c in r.items()} for i,r in src['piv'].items()}
 for si,S in enumerate(sec['sectors']):
  B={};chosen=[]
  for j,poly in enumerate(S['polys']):
   v={i:(F(a),F(c)) for i,a,c in poly}
   h=[-i for i in v if i in piv];heapq.heapify(h)
   while h:
    i=-heapq.heappop(h)
    if i not in v or i not in piv:continue
    c=v.pop(i)
    for k,a in piv[i].items():
     if k==i:continue
     z=add(v.get(k,zero),cs(c,-a))
     if any(z):
      if k not in v and k in piv:heapq.heappush(h,-k)
      v[k]=z
     else:v.pop(k,None)
   assert all(i not in piv for i in v)
   while v:
    p=max(v);c=v[p]
    if p not in B:
     ci=inv(c);B[p]={i:mul(a,ci) for i,a in v.items()};chosen.append(j);break
    for i,a in B[p].items():
     z=add(v.get(i,zero),neg(mul(c,a)))
     if any(z):v[i]=z
     else:v.pop(i,None)
  print('sector',b,si,'original',len(S['basis']),'exact quotient rank',len(B),flush=True)
  out.append((b,si,len(S['basis']),chosen))
json.dump(out,open(root+'sector_quotient_basis12.json','w'))
print('sum quotient dims',sum(len(z[3]) for z in out))
