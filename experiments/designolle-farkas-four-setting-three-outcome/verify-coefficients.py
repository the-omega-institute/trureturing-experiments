#!/usr/bin/env python3
"""Independent literal reconstruction; no solver, pivot or saved coefficient data."""
import json,itertools as it,functools as ft,collections,time
from pathlib import Path
from fractions import Fraction as F
import sympy as S
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix
start=time.time();D=json.load(open(Path(__file__).parent/'certificate.json'))
x=S.symbols('x');root=S.CRootOf(9*x**3-36*x*x+36*x-8,2);K=QQ.algebraic_field(root);L=K.convert(root);zero=K.zero;one=K.one;n=3
def q(a):return K.convert(F(a))
def dec(z):return sum((q(a)*L**(2-j)for j,a in enumerate(z)),zero)
def words(typ):
 return [()]+[w for l in range(1,4)for w in it.product(range(len(typ)),repeat=l)if all(typ[a]!=typ[b]for a,b in zip(w,w[1:]))]
pt=list(range(4));mt=[0,1,1,2,2,3,3];pw=words(pt);mw=words(mt)
PB=[[dec(z)for z in row]for row in D['parent_basis']];MB=[[q(z)for z in row]for row in D['marginal_basis']]
PG=list(map(dec,D['parent_gram']));MG=list(map(dec,D['marginal_gram']))
assert (len(PB),len(MB),len(pw),len(mw))==(20,127,53,230)
assert all(len(z)==len(pw)for z in PB)and all(len(z)==len(mw)for z in MB)
# Explicit finite group actions in literal selected and retained generators.
pp=list(it.permutations(range(4)))
mp=[]
for p in it.permutations(range(1,4)):
 for flip in it.product(range(2),repeat=3):
  mp.append((0,)+tuple(1+2*(p[g-1]-1)+(b^flip[g-1])for g in range(1,4)for b in range(2)))
assert len(mp)==48
def orbits(W,ps):
 wi={w:i for i,w in enumerate(W)};maps=[[wi[tuple(p[x]for x in w)]for w in W]for p in ps]
 group={};counts=[]
 for i,j in it.combinations_with_replacement(range(len(W)),2):
  if (i,j) in group:continue
  o={tuple(sorted((p[i],p[j])))for p in maps};g=len(counts);counts.append(sum(1 if a==b else 2 for a,b in o))
  for pair in o:group[pair]=g
 assert len(group)==len(W)*(len(W)+1)//2
 return group,counts
po,pc=orbits(pw,pp);mo,mc=orbits(mw,mp)
def orbitgram(B,G,group,cnt):
 sup=[[(i,z)for i,z in enumerate(row)if z]for row in B];out=[zero]*len(cnt)
 for (i,j),z in zip(it.combinations_with_replacement(range(len(B)),2),G):
  if not z:continue
  for a,x in sup[i]:
   for b,y in sup[j]:
    g=group[min(a,b),max(a,b)];out[g]+=z*x*y*(1 if i==j else 2)
 return [z/c for z,c in zip(out,cnt)]
P=orbitgram(PB,PG,po,pc);M=orbitgram(MB,MG,mo,mc)
print('actual finite symmetry orbit Grams',len(P),len(M),'sec',time.time()-start,flush=True)
def red(w,typ):
 out=[]
 for a in w:
  if out and typ[out[-1]]==typ[a]:
   if out[-1]!=a:return None
  else:out.append(a)
 return tuple(out)
def normal(w):
 left=set(range(4));w=red(w,pt);factor=1
 while True:
  a=next((i for i in left if w.count(i)<=1),None)
  if a is None:return w,factor
  if a not in w:factor*=n
  w=red(tuple(i for i in w if i!=a),pt);left.remove(a)
@ft.lru_cache(None)
def marginal(w):
 out=collections.Counter()
 for sel in it.product(range(n),repeat=3):
  vals=[[(0,1)]]+ [[(1+2*g+b,1)] if b<2 else [(None,1),(1+2*g,-1),(2+2*g,-1)] for g,b in enumerate(sel)]
  for choice in it.product(*(vals[i]for i in w)):
   z=red(tuple(a for a,s in choice if a is not None),mt)
   if z is not None:out[z]+=S.prod(s for a,s in choice)
 return {w:int(c)for w,c in out.items()if c}
def add(C,w,v):
 z=C.get(w,zero)+v
 if z:C[w]=z
 else:C.pop(w,None)
Norm={};Marg={};parent={}
for (i,j),g in po.items():
 z=P[g]
 for w in [pw[i][::-1]+pw[j]] if i==j else [pw[i][::-1]+pw[j],pw[j][::-1]+pw[i]]:
  add(parent,w,z)
  w0,k=normal(w);add(Norm,w0,z*k)
  for w0,k in marginal(w).items():add(Marg,w0,z*k)
assert Norm=={():one},'parent normalization'
nm=len(Marg)
for (i,j),g in mo.items():
 z=M[g]
 for w in [mw[i][::-1]+mw[j]] if i==j else [mw[i][::-1]+mw[j],mw[j][::-1]+mw[i]]:
  w0=red(w,mt)
  if w0 is not None:add(Marg,w0,-z)
assert Marg=={(0,):L/4},'exact marginal identity'
print('PASS literal parent normalization and marginal identities; parent raw words',len(parent),'marginal before subtract',nm,'sec',time.time()-start,flush=True)
# Contact inclusion using exact row reduction, independent of amplitude generation.
def span(B,W,domain):
 Z=DomainMatrix(B,(len(B),len(W)),domain);R,piv=Z.rref();rows=R.to_list()[:len(piv)];wi={w:i for i,w in enumerate(W)}
 def has(q):
  v=[domain.zero]*len(W)
  for w,z in q.items():v[wi[w]]=z
  for i,row in zip(piv,rows):
   if v[i]:
    z=v[i];v=[a-z*b for a,b in zip(v,row)]
  return not any(v)
 return has,len(piv)
has,r=span(PB,pw,K);assert r==20;c=L-2;h=c*c+c
for i,j in it.permutations(range(4),2):assert has({(i,j,i):one,(i,):-one/3})
for i in range(4):
 q0={(i,):h};q0.update({(i,j):c for j in range(4)if j!=i});q0.update({(i,j,k):one for j,k in it.permutations([a for a in range(4)if a!=i],2)})
 assert has(q0)
 q0[(i,)]=h-one
 for j in range(4):
  if j!=i:q0[(i,j,i)]=one
 assert has(q0)
# Marginal basis rational -> use rational row reduction for speed.
MBQ=[[QQ.convert(F(z))for z in row]for row in D['marginal_basis']]
has,r=span(MBQ,mw,QQ);assert r==127
assert has({(0,):QQ.one,():-QQ.one})
for g in range(1,4):
 for j in range(2):assert has({(0,1+2*(g-1)+j,0):QQ.one,():-QQ.one/3})
 assert has({(0,):QQ.one,(0,1+2*(g-1),0):-QQ.one,(0,2+2*(g-1),0):-QQ.one,():-QQ.one/3})
print('PASS exact contact spans: parent 12 pair residuals, 4 f_i and 4 Xi p(S); marginal P-I and all 9 pair contacts',flush=True)
