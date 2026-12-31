"""Exact contact-span verifier for the degree-four triple hierarchy witnesses."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
D=json.loads(Path(sys.argv[1]).read_text());n=D['n'];pw=[tuple(w) for w in D['pwords']];mw=[tuple(w) for w in D['mwords']];pi={w:i for i,w in enumerate(pw)};mi={w:i for i,w in enumerate(mw)}
zero=(F(0),)*3;one=(F(1),F(0),F(0));c=(F(0),F(1),F(0));h=(F(-1,n),F(0),F(1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):
 z=[F(0)]*5
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 for k in [4,3]:z[k-2]+=F(3,n)*z[k];z[k-3]+=F(2,n*n)*z[k]
 return tuple(z[:3])
def inv(a):
 M=[[mul(a,tuple(F(j==k) for j in range(3)))[i] for k in range(3)]+[F(i==0)] for i in range(3)]
 for j in range(3):
  i=next(i for i in range(j,3) if M[i][j]);M[i],M[j]=M[j],M[i];r=M[j][j];M[j]=[x/r for x in M[j]]
  for i in range(3):
   if i!=j:r=M[i][j];M[i]=[a-r*b for a,b in zip(M[i],M[j])]
 return tuple(row[-1] for row in M)
# Sparse exact field row elimination; no numerical ranks.
def basis_field(rows):
 P={}
 for z in rows:
  v=dict(z)
  while v:
   i=min(v);a=v[i]
   if i not in P:
    u=inv(a);P[i]={j:mul(b,u) for j,b in v.items()};break
   for j,b in P[i].items():
    x=add(v.get(j,zero),neg(mul(a,b)))
    if x!=zero:v[j]=x
    else:v.pop(j,None)
 return P
def in_field(P,v):
 v=dict(v)
 while v:
  i=min(v);a=v[i]
  if i not in P:return False
  for j,b in P[i].items():
   x=add(v.get(j,zero),neg(mul(a,b)))
   if x!=zero:v[j]=x
   else:v.pop(j,None)
 return True
P=basis_field([{int(i):tuple(map(F,x)) for i,x in row.items()} for row in D['parent']]);assert len(P)==27
for i in range(3):
 j,k=[x for x in range(3) if x!=i]
 q={(i,):h,(i,j):c,(i,k):c,(i,j,k):one,(i,k,j):one}
 assert in_field(P,{pi[w]:a for w,a in q.items()}),i
# Rational sparse row elimination on marginals.
def basis(rows):
 P={}
 for z in rows:
  v=dict(z)
  while v:
   i=min(v);a=v[i]
   if i not in P:P[i]={j:b/a for j,b in v.items()};break
   for j,b in P[i].items():
    x=v.get(j,F(0))-a*b
    if x:v[j]=x
    else:v.pop(j,None)
 return P
def inside(P,v):
 v=dict(v)
 while v:
  i=min(v);a=v[i]
  if i not in P:return False
  for j,b in P[i].items():
   x=v.get(j,F(0))-a*b
   if x:v[j]=x
   else:v.pop(j,None)
 return True
B=[basis([{int(i):F(x) for i,x in row.items()} for row in rows]) for rows in D['marginal']]
assert [len(P) for P in B]==[62,39,39,25]
assert inside(B[0],{mi[(0,)]:F(1),mi[()]:F(-1)})
for s,sec in [(1,2),(n,1)]:
 q={mi[(0,k,0)]:F(1) for k in range(s,s+n-1)};q[mi[()]]=F(-(n-1),n)
 assert inside(B[0],q),(n,s,'mean')
 q={mi[(0,s,0)]:F(1),mi[(0,s+1,0)]:F(-1)}
 assert inside(B[sec],q),(n,s,'difference')
print('PASS n=',n,'three parent f_i, P-I, two retained means and two contrast contacts; all exact ranks',27,*map(len,B))
