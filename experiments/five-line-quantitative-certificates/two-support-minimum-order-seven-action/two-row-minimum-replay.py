from itertools import product, permutations, combinations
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

def permgroup(n,even=False):
 E=list(permutations(range(n)))
 if even:E=[p for p in E if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2==0]
 return E,tabulate(E,lambda a,b:tuple(a[b[i]]for i in range(n)))

def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))

def semi(p,k,lam):
 E=list(product(range(p),range(k)))
 return tabulate(E,lambda a,b:((a[0]+pow(lam,a[1],p)*b[0])%p,(a[1]+b[1])%k))

def heisenberg():
 E=list(product(range(3),repeat=3))
 return tabulate(E,lambda a,b:((a[0]+b[0])%3,(a[1]+b[1])%3,(a[2]+b[2]+a[0]*b[1])%3))

def jordan81():
 E=list(product(range(3),repeat=4))
 def m(x,y):
  a,b,c,t=x;d,e,f,u=y
  return ((a+d+t*e+t*(t-1)//2*f)%3,(b+e+t*f)%3,(c+f)%3,(t+u)%3)
 return tabulate(E,m)

def invs(M):return [row.index(0)for row in M]

def conjugate(M,inv,x,a):return M[M[x][a]][inv[x]]

def cyclic_sub(M,h):
 H={0};z=h
 while z!=0:H.add(z);z=M[z][h]
 return H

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

def group_closure(M,S):
 H={0};stack=[0]
 while stack:
  x=stack.pop()
  for y in S:
   z=M[x][y]
   if z not in H:H.add(z);stack.append(z)
 return H

def factors(n):
    out={}
    for p in range(2,n+1):
        while n%p==0:
            out[p]=out.get(p,0)+1;n//=p
        if n==1:break
    return out

def orderU(M,signed,h,N):
    for r in range(1,N+1):
        if signed((Counter({0:-r,h:r}),Counter(),Counter(),Counter())):
            assert N%r==0
            return r
    raise AssertionError

def gamma3(M):
    n=len(M);inv=invs(M)
    comm=lambda a,b:M[M[a][b]][inv[M[b][a]]]
    W=group_closure(M,{comm(a,b)for a in range(n)for b in range(n)})
    return group_closure(M,{comm(a,b)for a in range(n)for b in W})

def orbit(M,H,g):
    return {M[M[x][g]][y]for x in H for y in H}

def witness(M,signed,h,O,R):
    D=len(O);assert 0<R<D
    W={(x,y):F(R if x else D-R,D)for x in (0,h)for y in O}
    T=push(M,W)
    assert T[0]==Counter({0:D-R,h:R})
    b=Counter({y:1 for y in O})
    assert all(T[i]==b for i in (1,2,3))
    target=(Counter({0:D-R,h:R}),b,b,b)
    assert signed(target)
    # Direct positive impossibility: output equality forces allocation f
    # invariant under left and right shift by h. On literal connected orbit
    # with unit capacities, f integral may have only total zero or D.
    seen={min(O)};stack=list(seen)
    while stack:
        y=stack.pop()
        for z in (M[h][y],M[y][h]):
            assert z in O
            if z not in seen:seen.add(z);stack.append(z)
    assert seen==O
    if D<=12:
        for alloc in combinations(sorted(O),R):
            S=set(alloc)
            P={(h if y in S else 0,y):1 for y in O}
            actual=push(M,P)
            assert actual!=target
        return len(list(combinations(range(D),R)))
    return 0

def run(name,M):
    n=len(M);inv=invs(M);signed=hnf_tester(M);gamma=gamma3(M)
    Hs={h:cyclic_sub(M,h)for h in range(1,n)}
    ordU={h:orderU(M,signed,h,len(H))for h,H in Hs.items()}
    for h,H in Hs.items():
        if len(H)%2:
            assert (ordU[h]==1)==(h in gamma)
    p0=min((len(H)for h,H in Hs.items()if len(factors(len(H)))==1 and list(factors(len(H)).values())==[1] and ordU[h]==1),default=float('inf'))
    a_p={}
    for h,H in Hs.items():
        fac=factors(len(H))
        if len(fac)!=1:continue
        p,a=next(iter(fac.items()))
        if any({conjugate(M,inv,g,x)for x in H}!=H for g in range(n)):
            a_p[p]=min(a,a_p.get(p,a))
    formula=min([p0]+[p**(a+1)for p,a in a_p.items()])
    seen_orbits=0;fixed=[];actual_witnesses=0;actual_positive=0
    for h,H in Hs.items():
        N=len(H);o=ordU[h];unseen=set(range(n));sizes={}
        while unseen:
            g=min(unseen);O=orbit(M,H,g);assert O<=unseen;unseen-=O
            J=H&{conjugate(M,inv,g,x)for x in H}
            assert len(O)*len(J)==N*N
            sizes.setdefault(len(O),O);seen_orbits+=1
        assert N in sizes
        if o<N:
            D=N;R=o
        else:
            D=min((d for d in sizes if d>N),default=float('inf'));R=N
        fixed.append(D)
        if D!=float('inf'):
            actual_positive+=witness(M,signed,h,sizes[D],R);actual_witnesses+=1
    assert min(fixed,default=float('inf'))==formula
    print(name,'n',n,'gamma3',len(gamma),'p0',p0,'a_p',a_p,'m2',formula,'orbits',seen_orbits,'witnesses',actual_witnesses,'positive allocations',actual_positive,flush=True)
    return seen_orbits,actual_witnesses,actual_positive

def c7_action_witness(N):
    # The complement s acts by 4, with order N divisible by3.
    M=semi(7,N,4);X=(1,6*N,N,4*N+1);Y=(0,N+1,3*N+2,3*N+1)
    C=tuple(sorted((1,4*N+1,2*N+2,4*N+2)))
    D=tuple(sorted((1,4*N+1,N+2,5*N+2)))
    W=Counter()
    for i in range(4):
        for j in (i,(i+1)%4):W[X[i],Y[j]]+=F(1,2)
    T=push(M,W)
    assert T==tuple(Counter(row)for row in (X,Y,C,D))
    assert hnf_tester(M)(T)
    for P in permutations(Y):
        assert (tuple(sorted(M[x][y]for x,y in zip(X,P))),tuple(sorted(M[y][x]for x,y in zip(X,P))))!=(C,D)
    # Verify quotient to actual order21 case, including all literal products.
    Q=semi(7,3,4);proj=lambda a:(a//N)*3+(a%N)%3
    assert all(proj(M[a][b])==Q[proj(a)][proj(b)]for a in range(len(M))for b in range(len(M)))
    print('C7 action',N,'actual signed degree4 true',X,Y,C,D,flush=True)

def main():
    cases=[('C2',cyclic(2)),('C3',cyclic(3)),('C4',cyclic(4)),('V4',direct(cyclic(2),cyclic(2))),('C6',cyclic(6)),('C8',cyclic(8)),('C9',cyclic(9)),('C3²',direct(cyclic(3),cyclic(3))),('C10',cyclic(10)),('S3',dihedral(3)),('D8',dihedral(4)),('D10',dihedral(5)),('D12',dihedral(6)),('D14',dihedral(7)),('D16',dihedral(8)),('Q8',quaternion(2)),('Dic3',quaternion(3)),('Q16',quaternion(4)),('A4',permgroup(4,True)[1]),('C7:C3',semi(7,3,2)),('C7:C9',semi(7,9,2)),('C11:C5',semi(11,5,3)),('Heisenberg27',heisenberg()),('Jordan81',jordan81())]
    totals=[0]*3
    for name,M in cases:
        x=run(name,M);totals=[a+b for a,b in zip(totals,x)]
    for N in (3,6,9,15):
        c7_action_witness(N)
    print('ALL EXACT PASS',totals,'orbit/witness/allocation totals; four degree4 action controls')
if __name__=='__main__':main()
