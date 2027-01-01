from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import sympy as s
# Exact regular Gram/Schur identity and metric constants.
u=s.symbols('u',positive=True)
B=(1+u)*s.eye(3)-u*s.ones(3)
assert s.factor(B.det()-(1+u)**2*(1-2*u))==0
a,b,c,x,y,z,p,q,r,d=s.symbols('a b c x y z p q r d')
H=s.Matrix([[1,-a,-b],[-a,1,-c],[-b,-c,1]])
v=s.Matrix([x,y,z]);w=s.Matrix([p,q,r])
D=H.row_join(w).col_join(v.T.row_join(s.Matrix([[d]])))
assert s.factor(D.det()-(H.det()*d-(v.T*H.adjugate()*w)[0]))==0
assert s.factor(H.det()-(1-a*a-b*b-c*c-2*a*b*c))==0
assert Q(3,64)-Q(3,2)+Q(81,64)==-Q(3,16)
assert Q(4,3)*3*Q(1,8)**2==Q(1,16)
assert Q(4,3)*3*Q(1,8)*2*Q(9,8)==Q(9,8)
assert Q(9,8)**2/(4*Q(3,16))==Q(27,16)
assert Q(1,16)+Q(27,16)==Q(7,4)<2
# Actual combinatorial expanding-ball construction at r=1, no duplicate ideal cells.
def edges(t):return combinations(sorted(t),2)
def faces(t):return combinations(sorted(t),3)
def bd(tets):
 fc=Counter(face for tet in tets for face in faces(tet))
 assert all(c in (1,2) for c in fc.values())
 surf={f for f,c in fc.items() if c==1}
 ec=Counter(e for t in surf for e in edges(t))
 assert all(c==2 for c in ec.values())
 assert len({x for f in surf for x in f})-len(ec)+len(surf)==2
 return surf,ec
def expand(tets,nextv,kind):
 surf,ec=bd(tets)
 ev=Counter(e for t in tets for e in edges(t))
 assert all(ev[e]<=3 for e in ec)
 oldverts={v for t in tets for v in t}
 ap={}
 adj={e:[] for e in ec}
 for f in sorted(surf):
  ap[f]=nextv;nextv+=1
  tet=tuple(sorted(f+(ap[f],)))
  assert tet not in tets;tets.add(tet)
  for e in edges(f):adj[e].append(ap[f])
 newedges={e for t in tets for e in edges(t)}
 allfaces=Counter(f for t in tets for f in faces(t))
 n1=0;joins=0
 for e,zs in sorted(adj.items()):
  assert len(zs)==2 and zs[0]!=zs[1]
  z0,zr=zs
  D=6 if kind==0 else 6+(sum(e)%4)
  rr=D-ev[e]-2;assert rr>=1
  path=[z0]+list(range(nextv,nextv+rr-1))+[zr];nextv+=rr-1
  f0=tuple(sorted(e+(z0,)));fr=tuple(sorted(e+(zr,)))
  assert allfaces[f0]==allfaces[fr]==1
  if rr==1:
   assert tuple(sorted(zs)) not in newedges;n1+=1
  for i in range(rr):
   tet=tuple(sorted(e+(path[i],path[i+1])))
   assert tet not in tets;tets.add(tet)
   for f in faces(tet):allfaces[f]+=1;assert allfaces[f]<=2
   newedges.update(edges(tet))
  joins+=1
 surf2,ec2=bd(tets);verts={v for t in tets for v in t}
 assert verts=={v for f in surf2 for v in f}
 assert oldverts<=verts
 ev2=Counter(e for t in tets for e in edges(t))
 assert all(ev2[e]<=3 for e in ec2)
 assert set(ec).isdisjoint(ec2)
 return nextv,n1,joins,len(tets)
total1=totalj=0
for d in (6,7,8,9):
 for kind in (0,1):
  tets={tuple(sorted((0,1,i+2,(i+1)%d+2))) for i in range(d)}
  nv=d+2
  for gen in range(3):
   nv,n1,j,nt=expand(tets,nv,kind);total1+=n1;totalj+=j
   print('start',d,'kind',kind,'generation',gen+1,'tets',nt,'r1',n1)
assert total1>0
print('PASS exact Gram/cofactor and separation constants;',totalj,'actual combinatorial joins, including',total1,'r=1 apical edges')
