from itertools import product, permutations
from fractions import Fraction as F
from collections import Counter
from math import lcm
import random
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

def cyclic_sub(M,h):
 H={0};z=h
 while z!=0:H.add(z);z=M[z][h]
 return H

def push(M,w):
 a=Counter();b=Counter();c=Counter();d=Counter()
 for (x,y),v in w.items():
  a[x]+=v;b[y]+=v;c[M[x][y]]+=v;d[M[y][x]]+=v
 return a,b,c,d

def conjugate(M,inv,x,a):return M[M[x][a]][inv[x]]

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

def gamma3(M):
    n=len(M);inv=invs(M)
    comm=lambda a,b:M[M[a][b]][inv[M[b][a]]]
    W=group_closure(M,{comm(a,b)for a in range(n)for b in range(n)})
    return group_closure(M,{comm(a,b)for a in range(n)for b in W})

class Wreath:
    def __init__(self,M):
        self.M=M;self.n=len(M);self.inv0=invs(M)
        self.ord=[len(cyclic_sub(M,g))for g in range(self.n)]
        self.e=lcm(*self.ord)
        self.m=self.e if self.e%2 else 2*self.e
        if self.m==1:self.m=1
        self.zero=((0,)*self.m,0);self.shift=((0,)*self.m,1%self.m)
        assert self.m%self.e==0 and (self.m*(self.m-1)//2)%self.e==0
    def mul(self,a,b):
        X,r=a;Y,s=b;m=self.m;M=self.M
        return (tuple(M[X[i]][Y[(i-r)%m]]for i in range(m)),(r+s)%m)
    def inv(self,a):
        X,r=a;m=self.m
        return (tuple(self.inv0[X[(i+r)%m]]for i in range(m)),(-r)%m)
    def comm(self,a,b):
        return self.mul(self.mul(self.mul(a,b),self.inv(a)),self.inv(b))
    def delta(self,g):return ((g,)*self.m,0)
    def tri(self,g):
        # Periodic triangular exponents mod ord(g), right shift σ:
        # (σ-I)^2 binom(i,2) = 1 including wraparound.
        n=self.ord[g];powers=[0]
        for _ in range(n-1):powers.append(self.M[powers[-1]][g])
        assert self.M[powers[-1]][g]==0
        return (tuple(powers[(i*(i-1)//2)%n]for i in range(self.m)),0)
    def actual_table(self):
        # Materialize only tiny wreaths.
        E=list(product(product(range(self.n),repeat=self.m),range(self.m)))
        assert len(E)<=100
        idx={g:i for i,g in enumerate(E)}
        return [[idx[self.mul(x,y)]for y in E]for x in E],idx

def quotient_ab(M):
    n=len(M);inv=invs(M)
    W=group_closure(M,{M[M[x][y]][inv[M[y][x]]]for x,y in product(range(n),repeat=2)})
    mp={};rep=[]
    for g in range(n):
        if g in mp:continue
        k=len(rep);rep.append(g)
        for w in W:mp[M[g][w]]=k
    Q=[[mp[M[x][y]]for y in rep]for x in rep]
    assert all(Q[x][y]==Q[y][x]for x,y in product(range(len(Q)),repeat=2))
    return Q,mp

def group_checks(name,M):
    W=Wreath(M);n=len(M);m=W.m
    for g in range(n):
        b=W.tri(g)
        assert W.comm(W.shift,W.comm(W.shift,b))==W.delta(g)
        # Explicit periodic second differences including wraparound.
        a=[i*(i-1)//2 for i in range(m)]
        assert all((a[(i-2)%m]-2*a[(i-1)%m]+a[i]-1)%W.ord[g]==0 for i in range(m))
    assert len({W.delta(g)for g in range(n)})==n
    assert all(W.mul(W.delta(g),W.delta(h))==W.delta(M[g][h])for g,h in product(range(n),repeat=2))
    Q,mp=quotient_ab(M)
    def ab(w):
        X,r=w;z=0
        for x in X:z=Q[z][mp[x]]
        return z,r
    rng=random.Random(n)
    def rand():return (tuple(rng.randrange(n)for _ in range(m)),rng.randrange(m))
    for _ in range(100):
        a,b,c=rand(),rand(),rand()
        assert W.mul(a,W.inv(a))==W.zero==W.mul(W.inv(a),a)
        assert W.mul(W.mul(a,b),c)==W.mul(a,W.mul(b,c))
        x,i=ab(a);y,j=ab(b)
        assert ab(W.mul(a,b))==(Q[x][y],(i+j)%m)
    assert all(ab(W.delta(g))==(0,0)for g in range(n))
    print(name,'base',n,'exp',W.e,'m',m,'wreath order',n**m*m,'triple commutators',n,'embedding pair checks',n*n,'wreath operation/ab map controls',100,flush=True)
    return W,(n,n*n,100)

def ambient_case(name,M,h,materialize):
    W=Wreath(M);H=cyclic_sub(M,h);p=len(H)
    assert p>1
    b=Counter({y:1 for y in H});target=(Counter({0:p-1,h:1}),b,b,b)
    real={(x,y):F(1 if x==h else p-1,p)for x in (0,h)for y in H}
    assert push(M,real)==target
    assert not hnf_tester(M)(target)
    # Any positive table is determined by the unique second-row unit cell.
    for y in H:
        candidate={(h if z==y else 0,z):1 for z in H}
        assert push(M,candidate)!=target
    # Literal label embedding preserves all word products and supports.
    T=tuple(Counter({W.delta(g):k for g,k in b.items()})for b in target)
    def pushW(table):
        a,b,c,d=Counter(),Counter(),Counter(),Counter()
        for (x,y),v in table.items():
            a[x]+=v;b[y]+=v;c[W.mul(x,y)]+=v;d[W.mul(y,x)]+=v
        return a,b,c,d
    realW={(W.delta(x),W.delta(y)):v for (x,y),v in real.items()}
    assert pushW(realW)==T
    for row in T:
        for x in row:
            # Direct gamma3 certificate in the actual wreath operation.
            g=x[0][0];assert x==W.delta(g)==W.comm(W.shift,W.comm(W.shift,W.tri(g)))
    for y in H:
        candidate={(W.delta(h if z==y else 0),W.delta(z)):1 for z in H}
        assert pushW(candidate)!=T
    # In every panel the actual signed criterion follows from U,K zero on
    # gamma3, with equal conjugacy pushes from this real table. For tiny
    # wreaths also independently construct complete actual multiplication
    # tables and literal signed HNF, not just use the criterion.
    if materialize:
        A,idx=W.actual_table();N=gamma3(A)
        U=tuple(Counter({idx[g]:k for g,k in row.items()})for row in T)
        assert all(idx[g]in N for row in T for g in row)
        assert hnf_tester(A)(U)
        print(name,'actual materialized wreath',len(A),'gamma3',len(N),'ambient nonsigned -> true HNF degree',p,flush=True)
    else:
        print(name,'lazy literal wreath degree',p,'ambient nonsigned; gamma3 certificates imply actual signed',flush=True)
    return p,materialize

def polynomial_subgroups():
    total=0
    for p in (3,5,7,11):
        W=Wreath(cyclic(p));assert W.m==p
        def shift(v,r):
            a,b,c=v
            return ((a-b*r+c*r*(r+1)//2)%p,(b-c*r)%p,c)
        def mul(x,y):
            u,r=x[:3],x[3];v,s=y[:3],y[3];z=shift(v,r)
            return tuple((a+b)%p for a,b in zip(u,z))+((r+s)%p,)
        def inv(x):
            z=shift(tuple((-a)%p for a in x[:3]),-x[3])
            return z+((-x[3])%p,)
        def comm(x,y):return mul(mul(mul(x,y),inv(x)),inv(y))
        def emb(x):
            a,b,c,r=x
            return (tuple((a+b*i+c*i*(i-1)//2)%p for i in range(p)),r)
        vals=list(product(range(p),repeat=3))
        assert len({emb(v+(0,)) for v in vals})==p**3
        def diff(v):return tuple((a-b)%p for a,b in zip(shift(v,1),v))
        D={diff(v) for v in vals};D2={diff(v)for v in D};D3={diff(v)for v in D2}
        assert D=={(a,b,0)for a,b in product(range(p),repeat=2)}
        assert D2=={(a,0,0)for a in range(p)} and D3=={(0,0,0)}
        s=(0,0,0,1);q=(0,0,1,0);h=(1,0,0,0)
        assert comm(s,comm(s,q))==h
        rng=random.Random(p)
        for _ in range(100):
            x=tuple(rng.randrange(p)for _ in range(4));y=tuple(rng.randrange(p)for _ in range(4))
            assert emb(mul(x,y))==W.mul(emb(x),emb(y))
        # Constant-sequence subgroup, actual degree-p ambient-to-signed
        # witness, h in gamma3 by the explicit triple commutator above.
        H=[(i,0,0,0)for i in range(p)]
        a=Counter({H[0]:p-1,H[1]:1});b=Counter(H)
        target=(a,b,b,b);obs=tuple(Counter()for _ in range(4))
        for x,y in product(H[:2],H):
            v=F(1 if x==H[1]else p-1,p)
            for s,g in enumerate((x,y,mul(x,y),mul(y,x))):obs[s][g]+=v
        assert obs==target
        for y in H:
            z=tuple(Counter()for _ in range(4))
            for t in H:
                x=H[1]if t==y else H[0]
                for s,g in enumerate((x,t,mul(x,t),mul(t,x))):z[s][g]+=1
            assert z!=target
        print('polynomial subgroup p',p,'order',p**4,'derived',len(D),'gamma3',len(D2),'gamma4',len(D3),'literal nonintegral degree',p,flush=True)
        total+=p
    return total

def main():
    panels=[('C2',cyclic(2)),('C3',cyclic(3)),('C5',cyclic(5)),('C7',cyclic(7)),('C9',cyclic(9)),('C3²',direct(cyclic(3),cyclic(3))),('S3',dihedral(3)),('Q8',quaternion(2)),('Heisenberg27',heisenberg()),('Modular27',semi(9,3,4)),('C7:C3',semi(7,3,2)),('C11:C5',semi(11,5,3)),('Jordan81',jordan81())]
    totals=[0]*3
    for name,M in panels:
        _,r=group_checks(name,M);totals=[a+b for a,b in zip(totals,r)]
    cases=[('C2',cyclic(2),1,True),('C3',cyclic(3),1,True),('C5',cyclic(5),1,False),('C7',cyclic(7),1,False),('C7:C3 complement',semi(7,3,2),1,False),('Heisenberg27',heisenberg(),9,False)]
    total=materialized=0
    for name,M,h,mat in cases:
        p,z=ambient_case(name,M,h,mat);total+=p;materialized+=z
    pc=polynomial_subgroups()
    print('ALL EXACT PASS',totals,'triple/embedding/operation controls;',len(cases),'ambient nonsigned cases;',total,'literal rejected allocations on both levels;',materialized,'actual small wreath HNF;',pc,'polynomial subgroup allocations')
if __name__=='__main__':main()
