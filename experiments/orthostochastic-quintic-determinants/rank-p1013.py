import numpy as np, itertools, random
p=1013
assert all(p%d for d in range(2,int(p**.5)+1))
rng=random.Random(72541)
def rot():
 while True:
  a,b,c,d=[rng.randrange(1,3*p) for _ in range(4)]
  n=a*a+b*b+c*c+d*d
  if n%p:break
 A=np.array([[a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)],
 [2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)],
 [2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d]],dtype=np.int64)
 assert np.array_equal(A@A.T,n*n*np.eye(3,dtype=np.int64))
 return (A*pow(n,-1,p))%p
pts=np.array([(rot()*rot()%p).ravel() for _ in range(220)],dtype=np.int64)
# independently enumerate via combinations with replacement rather than recursive exponents
groups={}
for j in range(6):
 for seq in itertools.combinations_with_replacement(range(9),j):
  m=np.bincount(seq,minlength=9).reshape(3,3)
  row=m.sum(axis=1)%2; col=m.sum(axis=0)%2
  key=(row[0]^row[2],row[1]^row[2],col[0]^col[2],col[1]^col[2])
  groups.setdefault(key,[]).append(m.flatten())
def rank(A):
 A=A.copy(); k=0
 for j in range(A.shape[1]):
  ps=np.flatnonzero(A[k:,j])
  if len(ps)==0:continue
  q=k+ps[0]
  A[[k,q]]=A[[q,k]]
  A[k,j:]=A[k,j:]*pow(int(A[k,j]),-1,p)%p
  A[k+1:,j:]=(A[k+1:,j:]-A[k+1:,j,None]*A[k,j:])%p
  k+=1
 return k
# avoid product overflow by multiplying 9 reduced powers one at a time
power=np.stack([np.vectorize(lambda n:pow(int(n),j,p))(pts) for j in range(6)],axis=2)
ans=[]
for key,mon in sorted(groups.items()):
 mm=np.array(mon)
 E=np.ones((len(pts),len(mon)),dtype=np.int64)
 for j in range(9):E=E*power[:,j,mm[:,j]]%p
 r=rank(E)
 ans.append((key,len(mon),r,len(mon)-r))
print(ans)
print("rank",sum(a[2] for a in ans),"defect",sum(a[3] for a in ans))
assert sum(a[2] for a in ans)==1996
