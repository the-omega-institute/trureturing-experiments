from math import gcd
from fractions import Fraction
from itertools import product
def feasible(a,b,U,V,c,m):
    n=m*c
    return any((n-a*x)%b==0 and 0<=(n-a*x)//b<=m*V
               for x in range(min(m*U,n//a)+1))
checks=unit=sharp=literal=0
for a in range(1,15):
 for b in range(a,18):
  if gcd(a,b)!=1:continue
  if a>=2:
   C=(a-1)*(b-1)
   assert not feasible(a,b,1,1,1,C-1)
   for m in [C,C+1,C+7]:
    for U,V in product(range(1,4),repeat=2):
     for c in range(1,a*U+b*V):
      assert feasible(a,b,U,V,c,m);checks+=1
  else:
   bad=[]
   for m in range(1,b+2):
    expect=m>=b-gcd(m,b)
    assert expect==all(feasible(a,b,1,1,c,m) for c in range(1,a+b))
    if not expect:bad.append(m)
    for U,V in product(range(1,4),repeat=2):
     for c in range(1,U+b*V):
      if expect:assert feasible(a,b,U,V,c,m)
      unit+=1
   k0=next(k for k in range(1,b+2) if b%k)
   assert (max(bad,default=0)==(b-k0 if k0<b else 0))
  # actual connected 2-cycle carrier with lengths 2a,2b,
  # allowing parallel 2-edge cycle when a=1; categorical triples distinct.
  # signed first-two base is matching negative with count 1, positive 0, bridge1.
  # choose c=1 for nonunit case; for unit case choose residue attaining worst last gap.
  c=1
  if a==1:
   k0=next(k for k in range(1,b+2) if b%k)
   m=b-k0
   if m>0:c=next(c for c in range(1,b) if (m*c)%b==b-gcd(m,b))
  E=[]
  def add_cycle(i,n):
   for j in range(n):
    E.append(((i,j),(i,j),1,i,True))
    E.append(((i,j),(i,(j+1)%n),0,i,False))
  add_cycle(0,a);add_cycle(1,b);E.append(((0,0),(1,0),0,-1,False))
  assert len(set(e[:3] for e in E))==len(E)
  def margins(ws):
   D={}
   for e,w in zip(E,ws):
    for j in range(3):
     k=j,e[j];D[k]=D.get(k,0)+w
   return D
  target={(0,(0,j)):1+int(j==0) for j in range(a)}
  target.update({(1,(0,j)):1 for j in range(a)})
  target.update({(0,(1,j)):1 for j in range(b)})
  target.update({(1,(1,j)):1+int(j==0) for j in range(b)})
  target[(2,1)]=c;target[(2,0)]=a+b+1-c
  x=y=Fraction(c,a+b)
  ws=[Fraction(1) if i<0 else x if s else 1-x for _,_,_,i,s in E]
  assert 0<min(ws) and margins(ws)==target and min(target.values())>0
  # signed integer base solve ax+by=c; bridge fixed1.
  xx=next(x for x in range(b) if (c-a*x)%b==0);yy=(c-a*xx)//b
  ws=[1 if i<0 else ([xx,yy][i] if s else 1-[xx,yy][i]) for _,_,_,i,s in E]
  assert margins(ws)==target;literal+=1
  sharp+=1
print('PASS',checks,'nonunit conductor rectangle controls;',unit,'unit exact-scale panels;',sharp,'sharp conductor pairs;',literal,'literal connected positive/signed margin constructions')
