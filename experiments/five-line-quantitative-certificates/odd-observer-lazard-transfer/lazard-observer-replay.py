from itertools import product, permutations, combinations
from fractions import Fraction as F
from collections import Counter
from math import lcm,gcd
from functools import reduce
import random
import numpy as np
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form,smith_normal_decomp

def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))

def semi(p,k,lam):
 E=list(product(range(p),range(k)))
 return tabulate(E,lambda a,b:((a[0]+pow(lam,a[1],p)*b[0])%p,(a[1]+b[1])%k))

def heisenberg():
 E=list(product(range(3),repeat=3))
 return tabulate(E,lambda a,b:((a[0]+b[0])%3,(a[1]+b[1])%3,(a[2]+b[2]+a[0]*b[1])%3))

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

def actual_lie(M):
    n=len(M);inv=invs(M)
    comm=[[M[M[x][y]][inv[M[y][x]]]for y in range(n)]for x in range(n)]
    assert all(M[c][z]==M[z][c]for row in comm for c in row for z in range(n))
    roots=[None]*n
    for x in range(n):
        z=M[x][x];assert roots[z] is None;roots[z]=x
    A=[[M[M[x][y]][inv[roots[comm[x][y]]]]for y in range(n)]for x in range(n)]
    assert all(A[x][y]==A[y][x]for x,y in product(range(n),repeat=2))
    assert all(A[A[x][y]][z]==A[x][A[y][z]]for x,y,z in product(range(n),repeat=3))
    assert all(comm[A[x][y]][z]==A[comm[x][z]][comm[y][z]] and comm[x][A[y][z]]==A[comm[x][y]][comm[x][z]]for x,y,z in product(range(n),repeat=3))
    assert all(A[A[x][y]][roots[comm[x][y]]]==M[x][y]for x,y in product(range(n),repeat=2))
    # The actual classRep conjugator K correction: 2K(g)=U(g)-U(rep).
    cls={};K={}
    for r in range(n):
        if r in cls:continue
        for c in range(n):
            g=conjugate(M,inv,c,r);k=roots[comm[c][r]]
            if g in cls:assert cls[g]==r and K[g]==k
            else:cls[g]=r;K[g]=k
    assert all(A[K[g]][K[g]]==A[g][inv[cls[g]]]for g in range(n))
    assert all(A[K[M[x][y]]][inv[K[M[y][x]]]]==roots[comm[x][y]]for x,y in product(range(n),repeat=2))
    return A,comm,cls

def moment(A,w):
    inv=invs(A);z=0
    for x,k in w.items():
        y=inv[x]if k<0 else x
        for _ in range(abs(k)):z=A[z][y]
    return z

def signed_formula_controls(name,M):
    n=len(M);A,comm,cls=actual_lie(M);signed=hnf_tester(M)
    for x,y in product(range(n),repeat=2):
        # Actual first-slot-only target representing U(x+y)-U(x)-U(y).
        q=Counter();q[A[x][y]]+=1;q[x]-=1;q[y]-=1;q[0]+=1
        assert signed((q,Counter(),Counter(),Counter()))
        r=Counter();r[x]+=1;r[y]-=1
        assert signed((r,Counter(),Counter(),Counter()))==(x==y)
    rng=random.Random(n+len(name));grouped=[tuple(g for g in range(n)if cls[g]==r)for r in set(cls.values())]
    checks=0;true=0
    for _ in range(1200):
        # Signed equal-mass marginals; product conjugacy pushes agree by
        # construction even with negative coefficients.
        k=rng.randrange(1,9);X=[rng.randrange(n)for _ in range(k)];Y=[rng.randrange(n)for _ in range(k)]
        Z=[rng.randrange(n)for _ in range(k)];sgn=[rng.choice((-1,1))for _ in range(k)]
        # Use same signed total on all slots.
        a=Counter();b=Counter();c=Counter();d=Counter()
        for x,y,z,w in zip(X,Y,Z,sgn):
            a[x]+=w;b[y]+=w;c[z]+=w;d[rng.choice(next(L for L in grouped if z in L))]+=w
        lhs=A[moment(A,c)][moment(A,d)];q=A[moment(A,a)][moment(A,b)];rhs=A[q][q]
        valid=lhs==rhs
        assert signed((a,b,c,d))==valid
        true+=valid;checks+=1
    # All actual signed column combinations pass the linear moment.
    for _ in range(150):
        w=Counter()
        for j in range(5):w[rng.randrange(n),rng.randrange(n)]+=rng.randrange(-2,3)
        a,b,c,d=push(M,w);q=A[moment(A,a)][moment(A,b)]
        assert signed((a,b,c,d)) and A[moment(A,c)][moment(A,d)]==A[q][q]
    print(name,'n',n,'actual U map checks',2*n*n,'signed comparisons',checks,'true',true,'actual signed column controls',150,flush=True)
    return 2*n*n,checks,true,150

# Explicit universal presentation: zero-based order [4 central,5 noncentral].
B={(4,5):(0,2,0,0,0,0,0,0,0),(4,7):(0,2,0,0,0,0,0,0,0),(4,8):(0,2,0,0,0,0,0,0,0),(5,6):(0,0,1,0,0,0,0,0,0),(5,7):(-2,2,4,2,0,0,0,0,0),(5,8):(-2,4,6,2,0,0,0,0,0),(6,7):(-1,0,0,0,0,0,0,0,0),(6,8):(0,-2,-3,-2,0,0,0,0,0),(7,8):(-2,6,8,4,0,0,0,0,0)}
C=[
 [(0,0,0,0,0,0,0,0,0),(-1,3,4,2,1,2,-2,-1,0),(0,0,0,0,1,1,-1,-1,0),(-1,3,4,2,1,1,-1,0,-1),(-1,2,3,1,0,1,0,0,-1),(-1,3,4,2,0,0,0,1,-1)],
 [(0,0,0,0,0,-1,1,1,0),(0,-1,-1,-1,-1,-1,2,1,0),(0,0,0,0,-1,-2,2,2,0),(1,-4,-5,-3,-1,-1,2,0,1),(1,-3,-4,-2,0,-1,1,0,1),(0,0,0,0,0,0,0,0,1)],
 [(0,0,0,0,0,-1,1,1,0),(0,-1,-1,-1,-1,-1,2,1,0),(-2,4,6,2,0,1,0,0,0),(-2,6,8,4,0,0,0,1,0),(0,0,0,0,1,0,0,0,0),(0,-2,-2,-2,0,0,1,0,0)],
 [(0,0,0,0,0,-1,1,1,0),(0,-1,-1,-1,-1,-1,2,1,0),(0,0,0,0,0,1,0,0,0),(0,0,0,0,0,0,0,1,0),(0,0,0,0,1,0,0,0,0),(0,0,0,0,0,0,1,0,0)]]
E=((0,0,0,0),(0,1,1,1),(1,1,2,2),(1,2,3,3),(2,0,4,4),(2,2,0,0),(3,3,5,5),(3,4,4,4),(4,4,5,5),(4,5,2,2),(5,3,1,1),(5,5,3,3))
seed=((0,20,17,5,8,24),(23,24,16,0,6,10),(23,24,15,7,2,5),(23,24,17,6,2,5))
half_cells=tuple((i,j)for i in range(6)for j in (i, (i+1)%3 if i<3 else 3+(i+1-3)%3))

def b9(a,b):
    return tuple(sum((a[i]*b[j]-a[j]*b[i])*v[k]for (i,j),v in B.items())for k in range(9))

def rel9(e):
    x,y,z,w=[C[i][j]for i,j in enumerate(e)]
    return tuple(2*(a+b)-c-d for a,b,c,d in zip(x,y,z,w)),tuple(a-b+c for a,b,c in zip(b9(x,y),z,w))

def content(v):
    return reduce(gcd,(abs(int(x))for x in v),0)
def smith(rows):
    D=smith_normal_form(Matrix(rows),domain=ZZ)
    return tuple(abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i])

def explicit_presentation():
    # Free class-2 Lie ring on all support labels except anchored X0.
    N=23;pairs=list(combinations(range(N),2));pi={e:N+i for i,e in enumerate(pairs)};dim=N+len(pairs)
    gens={};k=0
    for slot in range(4):
        for i in range(6):
            if slot==0 and i==0:gens[slot,i]=-1
            else:gens[slot,i]=k;k+=1
    def gen(s,i):
        v=np.zeros(dim,dtype=np.int64);j=gens[s,i]
        if j>=0:v[j]=1
        return v
    def br(a,b):
        v=np.zeros(dim,dtype=np.int64)
        for i,j in pairs:v[pi[i,j]]=a[i]*b[j]-a[j]*b[i]
        return v
    rows=[]
    for e in E:
        x,y,z,w=[gen(i,j)for i,j in enumerate(e)]
        rows += [2*(x+y)-z-w,br(x,y)-z+w]
    rows.append(sum((2 if s<2 else -1)*gen(s,i)for s,i in product(range(4),range(6))))
    R=rows[:]
    for a in rows:
        for i in range(N):
            v=np.zeros(dim,dtype=np.int64);v[i]=1;R.append(br(a,v))
    R=np.array(R);R=R[np.any(R,axis=1)]
    # Unit relation eliminates a generator exactly; only its coordinate
    # and pivot row are deleted, no rational saturation at odd primes.
    steps=0
    while R.size:
        assert int(np.max(np.abs(R),initial=0))<10**7
        loc=np.argwhere(np.abs(R)==1)
        if not len(loc):break
        counts=np.count_nonzero(R,axis=1);i,j=map(int,loc[np.argmin(counts[loc[:,0]])])
        piv=R[i,:].copy()*R[i,j];coeff=R[:,j].copy();R-=coeff[:,None]*piv[None,:]
        R=np.delete(np.delete(R,i,axis=0),j,axis=1);R=R[np.any(R,axis=1)];steps+=1
    ds=smith(R.tolist())
    assert dim-steps-len(ds)==9 and all(d&(d-1)==0 for d in ds)
    assert steps==133 and Counter(ds)==Counter({2:132,4:1,8:1})
    # Independent compressed exterior quotient: kill L0 wedge V first,
    # using the exact Smith projection of all linear parts.
    lin=Matrix([list(map(int,row[:N]))for row in rows])
    D,L,Q=smith_normal_decomp(lin,domain=ZZ);assert L*lin*Q==D
    diag=[abs(int(D[i,i]))if i<min(D.shape)else 0 for i in range(N)]
    assert Counter(diag)==Counter({1:6,2:12,0:5})
    free=[i for i,d in enumerate(diag)if d==0]
    P=[[int(Q[i,j])for j in free]for i in range(N)]
    pp=list(combinations(range(5),2))
    wedge_image=[tuple(P[i][k]*P[j][l]-P[i][l]*P[j][k]for k,l in pp)for i,j in pairs]
    short=[]
    for row in rows:
        short.append([int(x)for x in row[:N]]+[sum(int(row[N+i])*v[j]for i,v in enumerate(wedge_image))for j in range(len(pp))])
    sd=smith(short)
    assert N+len(pp)-len(sd)==9 and all(d&(d-1)==0 for d in sd)
    print('Compressed exterior presentation',N+len(pp),'coordinates; linear Smith',Counter(diag),'residual Smith',Counter(sd),flush=True)
    # Explicit Lie map onto R^9 is a certificate independent of the SNF basis.
    assert all(not any(v[4:]) for v in B.values())
    assert all(i>=4 and j>=4 for i,j in B)
    assert all(not any(x) for e in E for x in rel9(e))
    sig=tuple(sum((2 if s<2 else -1)*C[s][i][j]for s,i in product(range(4),range(6)))for j in range(9))
    assert not any(sig)
    G=[C[s][i]for s,i in gens if gens[s,i]>=0]
    G += [b9(a,b)for a,b in combinations(G[:N],2)]
    image=smith(G);assert len(image)==9 and all(d&(d-1)==0 for d in image)
    # Derived span and radical map Smith over Z.
    assert smith([v[:4]for v in B.values()])==(1,1,2,2)
    basis=[tuple(int(i==j)for i in range(9))for j in range(9)]
    A=[[b9(basis[i],basis[j])[k]for i in range(4,9)]for j in range(4,9)for k in range(4)]
    assert smith(A)==(1,1,1,2,2)
    contents=[]
    for slot in range(4):
        for i,j in combinations(range(6),2):contents.append(content(tuple(a-b for a,b in zip(C[slot][i],C[slot][j]))))
    for e in product(range(6),repeat=4):
        if e not in E:contents.append(content(sum(rel9(e),())))
    assert Counter(contents)==Counter({1:1200,2:142,4:2})
    print('Universal Lie presentation',dim,'coordinates',steps,'unit eliminations, residual Smith',Counter(ds),'free rank9; image Smith',image,'forbidden contents',Counter(contents),flush=True)
    return len(contents)

def actual_seed_and_transfers():
    M=heisenberg()
    target=tuple(Counter(row)for row in seed)
    actual=[(i,j,k,l)for i,x in enumerate(seed[0])for j,y in enumerate(seed[1])for k,z in enumerate(seed[2])for l,w in enumerate(seed[3])if M[x][y]==z and M[y][x]==w]
    assert tuple(actual)==E
    half=Counter()
    for i,j in half_cells:half[seed[0][i],seed[1][j]]+=F(1,2)
    assert push(M,half)==target and hnf_tester(M)(target)
    assert target[2]!=target[3]
    assert any(M[x][y]!=M[y][x]for x in seed[0]for y in seed[1])
    count=0
    for P in permutations(range(6)):
        count+=1
        assert (tuple(sorted(M[seed[0][i]][seed[1][j]]for i,j in enumerate(P))),tuple(sorted(M[seed[1][j]][seed[0][i]]for i,j in enumerate(P))))!=(tuple(sorted(seed[2])),tuple(sorted(seed[3])))
    print('Actual Heisenberg27 half-witness HNF true, positive permutations',count,flush=True)
    for p in (3,5,7,11,13,17,19,23,29,31):
        T=[[tuple(x%p for x in a)for a in row]for row in C];inv2=pow(2,-1,p)
        def mul(a,b):return tuple((x+y+inv2*z)%p for x,y,z in zip(a,b,b9(a,b)))
        assert all(len(set(row))==6 for row in T)
        actual=[(i,j,k,l)for i,x in enumerate(T[0])for j,y in enumerate(T[1])for k,z in enumerate(T[2])for l,w in enumerate(T[3])if mul(x,y)==z and mul(y,x)==w]
        assert tuple(actual)==E
        assert any(mul(x,y)!=mul(y,x)for x,y in product(T[0],T[1]))
        f=Counter();d=Counter()
        for i,j in half_cells:f[mul(T[0][i],T[1][j])]+=1;d[mul(T[1][j],T[0][i])]+=1
        assert f==Counter({a:2 for a in T[2]}) and d==Counter({a:2 for a in T[3]})
        assert all(sum((2 if s<2 else -1)*T[s][i][j]for s,i in product(range(4),range(6)))%p==0 for j in range(9))
        for P in permutations(range(6)):
            count+=1
            assert (Counter(mul(T[0][i],T[1][j])for i,j in enumerate(P)),Counter(mul(T[1][j],T[0][i])for i,j in enumerate(P)))!=(Counter(T[2]),Counter(T[3]))
        print('mod',p,'genuine class2 exponent-p degree6 menu, all 720 positives rejected')
    return count

def exterior_controls():
    # Diagonal cyclic/free summands, including even factors which become
    # units or odd factors after localization. Compare literal L0 wedge V
    # presentation with direct cyclic pair tensor factors.
    tests=0
    for ds in product((0,1,2,3,4,5,6,9,15),repeat=3):
        pairs=list(combinations(range(3),2));rows=[]
        for i,d in enumerate(ds):
            if not d:continue
            for j in range(3):
                if i==j:continue
                v=[0]*3;v[pairs.index((min(i,j),max(i,j)))]=d if i<j else -d;rows.append(v)
        def od(d):return d//(d&-d) if d else 0
        result=smith(rows)if rows else ()
        D=tuple(od(d)for d in result if od(d)>1)
        expected=tuple(od(gcd(ds[i],ds[j]))for i,j in pairs)
        # Smith of direct sum cyclic pair factors (zero means free).
        direct=smith([[d*int(i==j)for j in range(3)]for i,d in enumerate(expected)])
        assert len(result)==len(direct)
        assert D==tuple(od(d)for d in direct if od(d)>1)
        tests+=1
    print('Exterior free/odd/even-localized diagonal controls',tests,flush=True)
    return tests

def jordan81():
 E=list(product(range(3),repeat=4))
 def m(x,y):
  a,b,c,t=x;d,e,f,u=y
  return ((a+d+t*e+t*(t-1)//2*f)%3,(b+e+t*f)%3,(c+f)%3,(t+u)%3)
 return tabulate(E,m)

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

def odd_quotient_controls(name,M):
 n=len(M);inv=invs(M);N=gamma3(M);qmap={};reps=[]
 for g in range(n):
  if g in qmap:continue
  q=len(reps);reps.append(g)
  for h in N:qmap[M[g][h]]=q
 Q=[[qmap[M[x][y]]for y in reps]for x in reps]
 assert all(qmap[M[x][y]]==Q[qmap[x]][qmap[y]]for x,y in product(range(n),repeat=2))
 A,comm,_=actual_lie(Q);qi=invs(Q);roots=[0]*len(Q)
 for i in range(len(Q)):roots[Q[i][i]]=i
 cls={};K={}
 for r in range(n):
  if r in cls:continue
  for c in range(n):
   g=conjugate(M,inv,c,r);k=roots[comm[qmap[c]][qmap[r]]]
   if g in cls:assert cls[g]==r and K[g]==k
   else:cls[g]=r;K[g]=k
 assert all(A[K[g]][K[g]]==A[qmap[g]][qi[qmap[cls[g]]]]for g in range(n))
 assert all(A[K[M[x][y]]][qi[K[M[y][x]]]]==roots[comm[qmap[x]][qmap[y]]]for x,y in product(range(n),repeat=2))
 signed=hnf_tester(M)
 for x,y in product(range(n),repeat=2):
  w=Counter();w[reps[A[qmap[x]][qmap[y]]]]+=1;w[x]-=1;w[y]-=1;w[0]+=1
  assert signed((w,Counter(),Counter(),Counter()))
  v=Counter();v[x]+=1;v[y]-=1
  assert signed((v,Counter(),Counter(),Counter()))==(qmap[x]==qmap[y])
 groups=[tuple(g for g in range(n)if cls[g]==r)for r in set(cls.values())]
 def qm(w):
  x=Counter()
  for g,k in w.items():x[qmap[g]]+=k
  return moment(A,x)
 rng=random.Random(n);true=0
 for _ in range(1200):
  a,b,c,d=(Counter()for _ in range(4))
  for j in range(rng.randrange(1,9)):
   x,y,z=(rng.randrange(n)for _ in range(3));w=rng.choice((-1,1))
   a[x]+=w;b[y]+=w;c[z]+=w;d[rng.choice(next(g for g in groups if z in g))]+=w
  q=A[qm(a)][qm(b)];expected=A[qm(c)][qm(d)]==A[q][q]
  assert signed((a,b,c,d))==expected
  true+=expected
 print(name,'n',n,'gamma3',len(N),'Q',len(Q),'checks',2*n*n,'signed controls',1200,'true',true,flush=True)
 return 2*n*n,1200,true

def main():
    panels=[('C3',cyclic(3)),('C9',cyclic(9)),('C15',cyclic(15)),('C3²',direct(cyclic(3),cyclic(3))),('Heisenberg27',heisenberg()),('modular27',semi(9,3,4))]
    totals=[0]*4
    for name,M in panels:
        r=signed_formula_controls(name,M);totals=[a+b for a,b in zip(totals,r)]
    odd_totals=[0]*3
    for name,M in [('C7:C3',semi(7,3,2)),('C11:C5',semi(11,5,3)),('Jordan81',jordan81())]:
        r=odd_quotient_controls(name,M);odd_totals=[a+b for a,b in zip(odd_totals,r)]
    ec=exterior_controls()
    c=explicit_presentation()
    t=actual_seed_and_transfers()
    print('ALL EXACT PASS',totals,'U/formula/true/column controls; additional all-odd quotient controls',odd_totals,';',ec,'exterior controls;',c,'forbidden content checks;',t,'positive permutations')
if __name__=='__main__':main()
