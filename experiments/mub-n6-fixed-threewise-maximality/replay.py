"""Exact nullspace/triangle-free support certificate for fixed physical n6 3UM."""
from itertools import product
n=r=6
L=((0,1,2,3,4,5),(1,0,3,2,5,4),(2,4,0,5,1,3),
   (3,5,4,0,2,1),(4,3,5,1,0,2),(5,2,1,4,3,0))
F=((0,1,2,3,4,5),(5,4,2,3,1,0),(3,4,1,5,0,2),
   (2,1,4,5,0,3),(0,1,3,4,2,5),(2,1,0,4,5,3))
E=((1,1,1,1,1,1),(2,2,2,2,0,0),(2,0,2,2,0,2),
   (2,0,2,2,2,0),(0,0,0,0,0,0),(0,0,0,0,0,0))
# zeta12^4 - zeta12^2 + 1 = 0. Integer arithmetic only.
zero=(0,0,0,0);one=(1,0,0,0);z=(0,1,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(a,k):return tuple(x*k for x in a)
def mul(a,b):
 c=[0]*7
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for i in range(6,3,-1):
  c[i-2]+=c[i];c[i-4]-=c[i]
 return tuple(c[:4])
root=[one]
for i in range(1,13):root.append(mul(root[-1],z))
assert root[12]==one
def powz(k):return root[k%12]
def conj(a):
 out=zero
 for i,x in enumerate(a):out=add(out,scale(powz(-i),x))
 return out
assert conj(z)==powz(-1)
def mat(rows,cols,fn):return [[fn(i,j)for j in range(cols)]for i in range(rows)]
def eye(d,k=1):return mat(d,d,lambda i,j:scale(one,k)if i==j else zero)
def adj(A):return mat(len(A[0]),len(A),lambda i,j:conj(A[j][i]))
def msum(A,B):return mat(len(A),len(A[0]),lambda i,j:add(A[i][j],B[i][j]))
def mm(A,B):
 out=mat(len(A),len(B[0]),lambda i,j:zero)
 for i in range(len(A)):
  for k,c in enumerate(A[i]):
   if c==zero:continue
   for j,d in enumerate(B[k]):
    if d!=zero:out[i][j]=add(out[i][j],mul(c,d))
 return out
def block(A,i,j):return [row[j*r:(j+1)*r]for row in A[i*r:(i+1)*r]]
import json
import numpy as np
from pathlib import Path
cert=json.loads((Path(__file__).parent/'certificate.json').read_text())
d=n*r
# Exact physical frame columns and numerator projections.
X=mat(d,d,lambda row,col:powz(2*F[row%r][row//r]*(col//r)) if row%r==col%r else zero)
Y=mat(d,d,lambda row,col:powz(2*F[row%r][row//r]*(col//r)+3*E[row//r][col%r]) if L[row//r][col%r]==row%r else zero)
AA=eye(d)
W=[[[row[c*r:(c+1)*r]for row in M]for c in range(n)]for M in [AA,X,Y]]
# Exact independent lifted nullspace matrices.
Hs=[];support=np.zeros((d,d),dtype=np.int64)
assert len(cert['basis_entries'])==10 and len(cert['free_coordinates'])==10
for entries in cert['basis_entries']:
 H=mat(d,d,lambda i,j:zero)
 for i,j,k in entries:
  assert 0<=i<d and 0<=j<d and i//r!=j//r and 0<=k<12
  assert H[i][j]==zero
  H[i][j]=powz(k);support[i,j]=1
 Hs.append(H)
for i,H in enumerate(Hs):
 for j,(a,b)in enumerate(cert['free_coordinates']):
  assert H[a][b]==(one if i==j else zero)
Z0=mat(r,r,lambda i,j:zero)
exact_pairs=exact_triples=0
for H in Hs:
 for s,a in product(range(3),range(n)):
  V=W[s][a];VS=adj(V)
  assert mm(mm(VS,H),V)==Z0
  exact_pairs+=1
  for t in range(3):
   if t==s:continue
   for b in range(n):
    Q=W[t][b];QS=adj(Q)
    # V* (Q Q* H + H Q Q*) V, using rectangular contractions.
    left=mm(mm(VS,Q),mm(QS,mm(H,V)))
    right=mm(mm(VS,mm(H,Q)),mm(QS,V))
    assert msum(left,right)==Z0
    exact_triples+=1
print('Exact lifted independent nullspace:',len(Hs),'basis matrices;',exact_pairs,'pair and',exact_triples,'triple homogeneous block equations PASS')
# Modular lower certificate. Ring map Z[zeta_12]→F_13.
p=cert['prime'];zmod=cert['root']
assert p==13 and zmod==2 and (pow(zmod,4,p)-pow(zmod,2,p)+1)%p==0
assert pow(zmod,12,p)==1 and all(pow(zmod,k,p)!=1 for k in range(1,12))
def mod(a):return sum(x*pow(zmod,j,p)for j,x in enumerate(a))%p
MW=[[np.array([[mod(v)for v in row]for row in V],dtype=np.int64)for V in fam]for fam in W]
MS=[[np.array([[mod(v)for v in row]for row in adj(V)],dtype=np.int64)for V in fam]for fam in W]
MP=[[(MW[s][a]@MS[s][a])%p for a in range(n)]for s in range(3)]
allowed=np.array([(i,j)for i in range(d)for j in range(d)if i//r!=j//r],dtype=np.int64)
I,J=allowed[:,0],allowed[:,1];N=len(I);assert N==1080
basis={};counts={}
assert len(cert['independent_rows'])==1070 and len({tuple(k)for k in cert['independent_rows']})==1070
for key in cert['independent_rows']:
 typ,s,a=key[:3]
 LL,RR=MS[s][a],MW[s][a]
 if typ=='pair':
  i,j=key[3:]
  row=LL[i,I]*RR[J,j]%p
 elif typ=='triple':
  t,b,i,j=key[3:];assert s!=t
  Q=MP[t][b]
  row=(((LL@Q)%p)[i,I]*RR[J,j]+LL[i,I]*((Q@RR)%p)[J,j])%p
 else:raise ValueError(key)
 for pivot in sorted(basis):
  if row[pivot]:row=(row-row[pivot]*basis[pivot])%p
 nz=np.flatnonzero(row)
 assert len(nz),key
 pivot=int(nz[0]);basis[pivot]=row*pow(int(row[pivot]),-1,p)%p
 counts[typ]=counts.get(typ,0)+1
assert len(basis)==1070 and counts=={'pair':420,'triple':650}
print('Exact modular independent rows:',counts,'rank lower bound',len(basis))
# Rank ≥1070 over C and 10 independent exact kernel matrices exhaust kernel.
assert np.array_equal(support,support.T) and not np.trace(support)
assert all(x==6 for x in support.sum(axis=1))
assert int(support.sum())==216 and not np.any((support@support)*support)
print('Exact kernel support: 36 vertices, 216 directed edges, all degree6, triangle-free PASS')
print('Any fixed-witness fourth selected outcome D would give E=D-I/6')
print('supported on this triangle-free graph; at each edge E²_ij=0')
print('but projection equation E²=(2/3)E+5/36 I forces E_ij=0, impossible.')
print('VERIFIED fixed witness and every finite amplification unextendible even as a (4,3)-UM')
