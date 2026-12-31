"""Exact integer/Pauli-string checks for credited H8/H12–Clifford 3-UMs."""
from itertools import product
def hadamard8():
 return [[(-1)**((i&j).bit_count()%2) for j in range(8)] for i in range(8)]
def hadamard12():
 q=11;S={i*i%q for i in range(1,q)}
 def chi(i):i%=q;return 0 if i==0 else 1 if i in S else -1
 Q=[[chi(j-i) for j in range(q)] for i in range(q)]
 assert all(Q[i][j]==-Q[j][i] for i,j in product(range(q),repeat=2))
 assert all(sum(row)==0 for row in Q)
 assert all(sum(Q[i][k]*Q[j][k] for k in range(q))==q*(i==j)-1 for i,j in product(range(q),repeat=2))
 return [[1]*12]+[[1]+[Q[i][j]-(i==j) for j in range(q)] for i in range(q)]
# phase i^e times Pauli string. All exponents mod4, no complex floats.
def pmul(a,b):
 if a=='I':return 0,b
 if b=='I':return 0,a
 if a==b:return 0,'I'
 for x,y,z in [('X','Y','Z'),('Y','Z','X'),('Z','X','Y')]:
  if (a,b)==(x,y):return 1,z
  if (a,b)==(y,x):return 3,z
 raise AssertionError
def smul(a,b):
 v=[pmul(x,y) for x,y in zip(a,b)]
 return sum(e for e,_ in v)%4,''.join(z for _,z in v)
def gammas(m):
 return [x for j in range(m) for x in ['Z'*j+'X'+'I'*(m-j-1),'Z'*j+'Y'+'I'*(m-j-1)]]+['Z'*m]
for H,m in [(hadamard8(),3),(hadamard12(),5)]:
 n=len(H);r=2**m
 assert all(x in (-1,1) for row in H for x in row)
 assert all(sum(H[i][k]*H[j][k] for k in range(n))==n*(i==j) for i,j in product(range(n),repeat=2))
 assert all(sum(H[k][i]*H[k][j] for k in range(n))==n*(i==j) for i,j in product(range(n),repeat=2))
 G=gammas(m);assert len(G)==n-1
 # Tensor products of Hermitian Pauli matrices are Hermitian.
 for i,j in product(range(len(G)),repeat=2):
  p,a=smul(G[i],G[j]);q,b=smul(G[j],G[i]);assert a==b
  if i==j:assert p==q==0 and a=='I'*m
  else:assert (p-q)%4==2
 # Therefore E0=I, Ej=iΓj obey both unitary Clifford equations in DF Thm7.
 print('PASS n',n,'Hadamard products',2*n*n,'Clifford ordered string pairs',len(G)**2,'rank',r,'dimension',n*r)
