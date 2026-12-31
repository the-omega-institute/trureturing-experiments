import numpy as np
from itertools import permutations
from math import isqrt
p=100049; I=82367
assert all(p%k for k in range(2,isqrt(p)+1)) and I*I%p==p-1
def solve(M,rhs):
 a=np.column_stack((M,rhs)).astype(np.int64)%p
 d=len(rhs)
 for j in range(d):
  ii=next(i for i in range(j,d) if a[i,j])
  a[[j,ii]]=a[[ii,j]]
  a[j]=a[j]*pow(int(a[j,j]),-1,p)%p
  for k in range(d):
   if k!=j:
    a[k]=(a[k]-a[k,j]*a[j])%p
 return a[:,-1]
for d in (5,6):
 N=d*d
 A=np.array([[pow(j+1,k,p) for j in range(N)] for k in range(d-1)],dtype=np.int64)
 z=12345678; vals=[]
 for k in range((d-1)*N):
  z=(1664525*z+1013904223)%(2**32);vals.append(z%p)
 R=np.array(vals,dtype=np.int64).reshape(d-1,N)
 aa=(A+R)*pow(2,-1,p)%p;bb=(A-R)*pow(2*I,-1,p)%p
 assert np.all((aa+I*bb)%p==A) and np.all((aa-I*bb)%p==R)
 rows=[]
 for s in permutations(range(d)):
  inds=[d*j+s[j] for j in range(d)]
  v=np.zeros(N,dtype=np.int64);w=v.copy()
  v[inds[:-1]]=solve(A[:,inds[:-1]],-A[:,inds[-1]])
  w[inds[:-1]]=solve(R[:,inds[:-1]],-R[:,inds[-1]])
  v[inds[-1]]=w[inds[-1]]=1
  assert np.all(A@v%p==0) and np.all(R@w%p==0)
  assert all(v[j] for j in inds)
  rows.append(np.outer(v,w).ravel()%p)
 # exact modular vectorized elimination, products below 1.1e10.
 mat=np.array(rows,dtype=np.int64);rank=0
 for j in range(N*N):
  hits=np.flatnonzero(mat[rank:,j])
  if len(hits)==0:continue
  k=rank+hits[0];mat[[rank,k]]=mat[[k,rank]]
  mat[rank]=mat[rank]*pow(int(mat[rank,j]),-1,p)%p
  factors=mat[rank+1:,j].copy()
  mat[rank+1:,j:]=(mat[rank+1:,j:]-factors[:,None]*mat[rank,j:])%p
  rank+=1
  if rank==len(mat):break
 assert rank==(120 if d==5 else 570)
 D=d*d+(d*d)*(d-1)**2
 print('PASS',d,'permutations',len(rows),'rank',rank,'dimension',D,'upper',(D+2*len(rows))//3)
