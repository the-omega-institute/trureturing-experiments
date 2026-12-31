"""Zero floating point replay of the all-order structural & fixed-parent proof."""
from fractions import Fraction as F
from math import comb, factorial, prod, lcm
from itertools import permutations, product, combinations
import numpy as np

def fall(n,j):return prod(n-v for v in range(j))
def poly_add(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 return c
def scale(a,q):return [q*v for v in a]
def shift_poly(a,c):
 b=[F(0)]*len(a)
 for j,v in enumerate(a):
  for i in range(j+1):b[i]+=v*comb(j,i)*c**(j-i)
 return b
def padded(n,s): # q_s(t)
 q=[F(0)]*(s+1)
 for j in range(s+1):q[s-j]=F((-1)**j*comb(s,j)*fall(n,j),n**j)
 return q
def mu(n,s):
 q=[F(0)]*(n+1)
 for j in range(min(n,s)+1):q[n-j]=F((-1)**j*comb(s,j)*fall(n,j),n**j)
 return q
def val(p,t):return sum(a*t**i for i,a in enumerate(p))
def pmul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def pmod(a,p):
 c=a.copy();d=len(p)-1
 for i in range(len(c)-1,d-1,-1):
  f=c[i]/p[-1]
  for j in range(d+1):c[i-d+j]-=f*p[j]
  assert c[i]==0
 return c[:d]+[F(0)]*max(0,d-len(c))
def moments(p,M): # ascending monic polynomial
 coeff=list(reversed(p));d=len(p)-1;T=[F(d)]
 for m in range(1,M+1):
  T.append(-sum(coeff[j]*T[m-j] for j in range(1,min(m,d+1)))-(m*coeff[m] if m<=d else 0))
 return T
rec=deg=app=0
for n in range(2,17):
 P=[shift_poly(padded(n,s),F(1)) for s in range(33)]
 for s in range(1,33):
  r=[F(0)]+P[s-1]
  for l in range(1,s):
   r=poly_add(r,scale(P[s-l-1],F(-fall(s-1,l),n**l)))
  assert r==P[s];rec+=1
  assert [i*P[s][i] for i in range(1,s+1)]==scale(P[s-1],s);app+=1
 M=24
 centered=[moments(shift_poly(mu(n,s),F(s,n)),M) for s in range(33)]
 for m in range(M+1):
  v=[p[m] for p in centered]
  for j in range(1,33):
   v=[v[i+1]-v[i] for i in range(len(v)-1)]
   if j>m//2:
    assert all(x==0 for x in v)
    deg+=len(v)
print('PASS',rec,'padded recurrence identities,',app,'Appell derivative identities,',deg,'zero higher differences of centered Newton moments')

# Exact quaternion arrays a[...,0]=Re, 1=i,2=j,3=k.
def qzero(n):return np.zeros((n,n,4),dtype=np.int64)
def qi(n):
 a=qzero(n);a[:,:,0]=np.eye(n,dtype=np.int64);return a
def qstar(a):
 b=a.transpose(1,0,2).copy();b[:,:,1:]*=-1;return b
def qm(a,b):
 a0,a1,a2,a3=np.moveaxis(a,-1,0);b0,b1,b2,b3=np.moveaxis(b,-1,0)
 return np.stack((a0@b0-a1@b1-a2@b2-a3@b3,a0@b1+a1@b0+a2@b3-a3@b2,a0@b2-a1@b3+a2@b0+a3@b1,a0@b3+a1@b2-a2@b1+a3@b0),axis=-1)
def qtrace(a):return int(np.trace(a[:,:,0]))*2
def qtrace_moments(A,den,m):
 I=qi(A.shape[0]);out=[F(qtrace(I))]
 for j in range(1,m+1):
  I=qm(I,A);out.append(F(qtrace(I),den**j))
 return out
def characteristic_from_traces(T):
 d=int(T[0]);c=[F(1)]
 for j in range(1,d+1): c.append(-sum(c[i]*T[j-i] for i in range(j))/j)
 return list(reversed(c))
def ppow2(p):
 q=[F(0)]*(2*len(p)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(p):q[i+j]+=a*b
 return q
def path_sums(P):
 m=len(P);out=[qzero(P[0].shape[0]) for _ in range(m)]
 for l in range(1,m+1):
  for seq in permutations(range(m),l):
   a=P[seq[0]]
   for s in seq[1:]:a=qm(a,P[s])
   out[l-1]+=a
 return out
def rational_matrix_poly(parts):
 den=lcm(*(a.denominator for a,M in parts))
 return sum(int(a*den)*M for a,M in parts),den
def qvec(x):
 a=np.zeros(4,dtype=np.int64); a[x]=1;return a
H=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype=np.int64)
# Columns scaled by 2: standard P, Q=H, R=diag(1,i,j,k)H, T=diag(1,j,k,i)H.
W=np.zeros((4,4,4,4),dtype=np.int64)
for a,b in product(range(4),repeat=2):
 if a==b:W[0,a,b]=2*qvec(0)
 W[1,a,b]=H[a,b]*qvec(0)
 W[2,a,b]=H[a,b]*qvec(a)
 W[3,a,b]=H[a,b]*qvec((0,2,3,1)[a])
P=np.empty((4,4,4,4,4),dtype=np.int64)
for s,a in product(range(4),repeat=2):
 v=W[s,:,a,None,:];P[s,a]=qm(v,qstar(v))
 assert np.array_equal(qm(P[s,a],P[s,a]),4*P[s,a])
for s in range(4):assert np.array_equal(P[s].sum(axis=0),4*qi(4))
trip=pathchecks=quart=cycchecks=nonbinaryparent=0
for sub in combinations(range(4),3):
 agg={(i,a):[qzero(4) for _ in range(3)] for i in range(3) for a in range(4)}
 for a in product(range(4),repeat=3):
  Ps=[P[s,b] for s,b in zip(sub,a)];S=sum(Ps)
  assert qtrace_moments(S,4,8)==scale(moments(mu(4,3),8),2)
  trip+=1
  paths=path_sums(Ps);p3=shift_poly(padded(4,3),F(1))
  for i,b in enumerate(a):
   for l in range(3):agg[i,b][l]+=paths[l]
  for z in [5,7]:
   x=F(z-1);pm=val(p3,x)
   parts=[(pm,qi(4))]+[(val(shift_poly(padded(4,2-l),F(1)),x)/4**(l+1),paths[l]) for l in range(3)]
   D,den=rational_matrix_poly(parts)
   # (z I-S)*(p I + sum p_small paths) = z p I
   lhs=qm(4*z*qi(4)-S,D)
   rhs=F(4*z*den)*pm
   assert rhs.denominator==1
   assert np.array_equal(lhs,int(rhs)*qi(4));pathchecks+=1
 # Residue at x=top root, λ=x+1. Clear denominators and reduce the
 # polynomial identity modulo p3 to test conditional parent Eq.(17) exactly.
 lam=[F(1),F(1)];der=[i*p3[i] for i in range(1,len(p3))]
 pref=pmul(lam,der)
 rhsP=pmod(pmul(pref,poly_add(scale(lam,F(4,9)),[F(-1,3)])),p3)
 rhsI=pmod(pmul(pref,poly_add(scale(lam,F(-1,9)),[F(1,3)])),p3)
 coeffpaths=[pmod(shift_poly(padded(4,2-l),F(1)),p3) for l in range(3)]
 for i,a in product(range(3),range(4)):
  for j in range(3):
   parts=[(coeffpaths[l][j]/(16*4**(l+1)),agg[i,a][l]) for l in range(3)]
   parts.extend([(-rhsP[j]/4,P[sub[i],a]),(-rhsI[j],qi(4))])
   D,den=rational_matrix_poly(parts)
   assert np.all(D==0)
  nonbinaryparent+=1
# Known (4,3)-UM not 4-UM: exact determinant identity with full cycle defect, every outcome.
quart_mom=set();defect_vals=set()
p4_center=shift_poly(padded(4,4),F(1))
for a in product(range(4),repeat=4):
 Ps=[P[s,b] for s,b in enumerate(a)];S=sum(Ps)
 T=qtrace_moments(S,4,8);quart_mom.add(T[4])
 V=np.stack([W[s,:,b] for s,b in enumerate(a)],axis=1)
 G=qm(qstar(V),V); B=G-4*qi(4)
 char=characteristic_from_traces(qtrace_moments(B,4,8))
 for i in range(4):
  C=qzero(1)
  for order in permutations(j for j in range(4) if j!=i):
   seq=(i,)+order+(i,);w=qi(1)
   for j,l in zip(seq[:-1],seq[1:]):w=qm(w,B[j:j+1,l:l+1])
   C+=w
  assert np.all(C[:,:,1:]==0)
  c=F(int(C[0,0,0]),4**4)
  d=F(6,4**3)-c
  defect_vals.add(d)
  predicted=p4_center.copy();predicted[0]+=d
  assert ppow2(predicted)==char
  cycchecks+=1
 quart+=1
assert quart_mom=={F(64),F(65)}
print('PASS',trip,'actual quaternionic 3-UM Gram-spectrum panels,',pathchecks,'ambient simple-path resolvent identities,',nonbinaryparent,'nonbinary conditional parent polynomial-mod-cubic identities,',quart,'quartet characteristic panels,',cycchecks,'full-cycle defective Schur determinant identities, exact fourth moments',sorted(quart_mom),'cycle defects',sorted(defect_vals))

# Binary Clifford actual projections: exact Hermitian anticommuting matrices using
# the i and real quaternion coordinate components as Gaussian integers.
def kron_q(A,B):
 a0,a1=np.moveaxis(A[:,:,:2],-1,0);b0,b1=np.moveaxis(B[:,:,:2],-1,0)
 c=np.zeros((A.shape[0]*B.shape[0],A.shape[1]*B.shape[1],4),dtype=np.int64)
 c[:,:,0]=np.kron(a0,b0)-np.kron(a1,b1);c[:,:,1]=np.kron(a0,b1)+np.kron(a1,b0)
 return c
X=qzero(2);X[0,1,0]=X[1,0,0]=1
Y=qzero(2);Y[0,1,1]=-1;Y[1,0,1]=1
Z=qzero(2);Z[0,0,0]=1;Z[1,1,0]=-1
def krons(xs):
 out=qi(1)
 for x in xs:out=kron_q(out,x)
 return out
binary=parent=0
for k in range(2,9):
 q=k//2;d=2**q;r=d//2;I=qi(d)
 gam=[]
 for j in range(q):
  gam.append(krons([Z]*j+[X]+[qi(2)]*(q-j-1)))
  gam.append(krons([Z]*j+[Y]+[qi(2)]*(q-j-1)))
 if k%2:gam.append(krons([Z]*q))
 assert len(gam)==k
 for i in range(k):
  assert np.array_equal(qm(gam[i],gam[i]),I)
  for j in range(i):assert np.all(qm(gam[i],gam[j])+qm(gam[j],gam[i])==0)
 # Actual complex trace is half our qtrace because unused quaternion components vanish.
 # The top projector of S is (I + A/sqrt(k))/2, A=Σ signsΓ.
 sums={(i,s):qzero(d) for i in range(k) for s in [-1,1]}
 for sig in product([-1,1],repeat=k):
  A=sum(s*g for s,g in zip(sig,gam)); assert np.array_equal(qm(A,A),k*I)
  S=k*I+A
  expect=scale(moments(mu(2,k),4),r)
  assert scale(qtrace_moments(S,2,4),F(1,2))==expect
  for i,s in enumerate(sig):sums[i,s]+=A
  binary+=1
 for i in range(k):
  for s in [-1,1]:
   assert np.array_equal(sums[i,s],2**(k-1)*s*gam[i])
   # Conditional average (I+sΓ/sqrt(k))/2 is Eq17 for n=2.
   parent+=1
print('PASS',binary,'actual binary Clifford spectral panels and',parent,'exact conditional parent coefficient identities')
