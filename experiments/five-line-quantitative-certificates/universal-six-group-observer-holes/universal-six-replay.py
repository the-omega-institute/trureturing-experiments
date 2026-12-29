from itertools import product, permutations
from fractions import Fraction as F
from collections import Counter
from math import lcm
import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def dihedral(n):
 E=list(product(range(2),range(n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1])%n))

def quaternion(n):
 E=list(product(range(2),range(2*n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1]+n*x[0]*y[0])%(2*n)))

def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))

def semi(p,k,lam):
 E=list(product(range(p),range(k)))
 return tabulate(E,lambda a,b:((a[0]+pow(lam,a[1],p)*b[0])%p,(a[1]+b[1])%k))

def invs(M):return [row.index(0)for row in M]

def conjugate(M,inv,x,a):return M[M[x][a]][inv[x]]

def push(M,w):
 a=Counter();b=Counter();c=Counter();d=Counter()
 for (x,y),v in w.items():
  a[x]+=v;b[y]+=v;c[M[x][y]]+=v;d[M[y][x]]+=v
 return a,b,c,d

def hnf_tester(M):
 """Actual zero-input signed pair rectangle lattice, deletion of total and
 one reverse row per conjugacy class. Retain exact unimodular row projection."""
 n=len(M);inv=invs(M);rep={}
 for g in range(n):
  if g not in rep:
   for x in range(n):rep[conjugate(M,inv,x,g)]=g
 extr=[g for g in range(n)if rep[g]!=g]
 def rr(a,b,j,rev):return int((M[b][a]if rev else M[a][b])==j)-int(a==j)-int(b==j)+int(j==0)
 X=np.array([[rr(a,b,j,False)for j in range(1,n)]+[rr(a,b,j,True)for j in extr]for a,b in product(range(1,n),repeat=2)],dtype=np.int64).T
 T=np.eye(X.shape[0],dtype=np.int64)
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7 and int(np.max(np.abs(T),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  counts=np.count_nonzero(X,axis=0);i,j=map(int,loc[np.argmin(counts[loc[:,1]])])
  piv=X[i,:].copy()*X[i,j];pivt=T[i,:].copy()*X[i,j];coef=X[:,j].copy()
  for r in np.flatnonzero(coef):
   if r!=i:X[r,:]-=coef[r]*piv;T[r,:]-=coef[r]*pivt
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);T=np.delete(T,i,axis=0)
 tests=[]
 if X.size:
  H=hermite_normal_form(Matrix(X.tolist()));assert H.rows==H.cols
  P=H.inv()*Matrix(T.tolist())
  for row in P.tolist():
   den=lcm(*(int(a.q)for a in row))
   if den>1:tests.append((den,[int(a*den)%den for a in row]))
 def signed(z):
  a,b,c,d=z;m=sum(a.values())
  assert sum(b.values())==sum(c.values())==sum(d.values())==m
  # Literal paired rectangle residual after signed anchor table.
  cs=c.copy();ds=d.copy();cs.subtract(a);cs.subtract(b);cs[0]+=m;ds.subtract(a);ds.subtract(b);ds[0]+=m
  assert all(sum(cs[i]for i in range(n)if rep[i]==g)==sum(ds[i]for i in range(n)if rep[i]==g)for g in set(rep.values()))
  v=[cs[j]for j in range(1,n)]+[ds[j]for j in extr]
  return all(sum(a*b for a,b in zip(row,v))%den==0 for den,row in tests)
 return signed

def witness(name,M,weighted_cells,degree,expected=None):
    W=Counter()
    for x,y,w in weighted_cells:
        W[x,y]+=w
    T=push(M,W)
    assert all(v.denominator==1 and v>=0 for row in T for v in row.values())
    T=tuple(Counter({i:int(v) for i,v in row.items() if v})for row in T)
    assert all(sum(row.values())==degree for row in T)
    if expected is not None:
        assert T==tuple(Counter(row) for row in expected)
    assert hnf_tester(M)(T)
    X,Y,C,D=[tuple(sorted(row.elements()))for row in T]
    # Every positive integer table with first marginals X,Y is represented
    # by assigning expanded row tokens to expanded column tokens.
    checks=0
    for Q in sorted(set(permutations(Y))):
        checks+=1
        assert (tuple(sorted(M[x][y]for x,y in zip(X,Q))),tuple(sorted(M[y][x]for x,y in zip(X,Q))))!=(C,D)
    print(name,'degree',degree,'half-cells',len(weighted_cells),'positive checks',checks,'target',X,Y,C,D,'signed HNF true')
    return checks

def two_matchings(name,M,X,Y,Z):
    k=len(X)
    return witness(name,M,[(X[i],Y[j],F(1,2))for i in range(k)for j in (i,(i+1)%k)],k,(X,Y,Z,Z))

def even_prior(name,M,g,h):
    # Dinu--Vodicka arXiv:2003.04751v1 Proposition 1.3.
    assert g and M[g][g]==0 and M[h][h] not in (0,g)
    gh=M[g][h]
    cells=[(x,y,F(1,2))for x,y in [(0,0),(g,g),(g,0),(0,g),(h,h),(gh,gh),(gh,h),(h,gh)]]
    Q=[0,g,M[h][h],M[g][M[h][h]]]
    X=[0,g,h,gh]
    return witness(name,M,cells,4,(X,X,Q,Q))

def elementary2_prior():
    M=direct(direct(cyclic(2),cyclic(2)),cyclic(2))
    X=[0,1,4,5];Y=[0,1,2,3];Z=[0,1,6,7]
    # Half of two blocks; each block's two input labels occur twice.
    cells=[(x,y,F(1,2))for x in X for y in Y if M[x][y] in Z]
    return witness('C2^3 prior',M,cells,4,(X,Y,Z,Z))

def main():
    checks=0
    for n in (6,8,10,12,14,18):
        checks+=even_prior('C'+str(n)+' prior',cyclic(n),n//2,1)
    checks+=even_prior('C2xC4 prior',direct(cyclic(2),cyclic(4)),4,1)
    checks+=elementary2_prior()
    checks+=two_matchings('C9 new',cyclic(9),[3,2,5,8,0,6],[0,6,5,2,0,6],[0,6,1,7,3,8])
    checks+=two_matchings('C3xC3 new',direct(cyclic(3),cyclic(3)),[3,2,5,8,0,6],[0,6,8,5,0,6],[0,6,1,7,3,8])
    checks+=two_matchings('C11 new',cyclic(11),[7,4,1,2,8,0],[0,2,6,9,4,1],[6,7,10,1,0,9])
    checks+=two_matchings('C13 independent alternative',cyclic(13),[12,8,10,2,6,5],[0,4,7,5,1,12],[7,3,2,4,12,5])
    M=semi(7,3,2)
    xy=[(1,2),(1,6),(4,0),(4,2),(4,3),(4,4),(4,5),(4,6),(5,3),(5,4),(6,0),(6,5)]
    for x,y in xy:
        assert M[3*x][3*y+1]==3*((x+y)%7)+1
        assert M[3*y+1][3*x]==3*((2*x+y)%7)+1
    checks+=witness('C7:C3 new',M,[(3*x,3*y+1,F(1,2))for x,y in xy],6)
    # The two nonabelian groups of order 8, explicit eligible involution controls.
    for name,M,h in [('D8',dihedral(4),2),('Q8',quaternion(2),2)]:
        checks+=witness(name+' prior',M,[(x,y,F(1,2))for x in (0,h)for y in (0,h)],2,([0,h],)*4)
    print('ALL EXACT PASS',15,'witnesses',checks,'literal positive candidates')
if __name__=='__main__':
    main()
