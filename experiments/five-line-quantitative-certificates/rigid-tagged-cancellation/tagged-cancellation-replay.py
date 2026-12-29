from itertools import product, permutations, combinations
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


def invert_target(M,t):
    iv=invs(M)
    a,b,c,d=t
    return tuple(Counter({iv[x]:v for x,v in z.items() if v}) for z in (b,a,c,d))

def tagpair(H,h):
    return (h,h) if H[1][1]!=0 else (h,2*h)

def tagged(M,H,targets,tags):
    n=len(H);iv=invs(H);out=[Counter() for _ in range(4)]
    assert len(set(tags))==len(targets)==len(tags)
    for t,h in zip(targets,tags):
        a,b=tagpair(H,h)
        for outslot,tab,tag in zip(out,t,(a,b,H[a][b],H[b][a])):
            for g,v in tab.items():outslot[g*n+tag]+=v
    return tuple(out)

def scale(t,k):return tuple(Counter({x:k*v for x,v in tab.items() if k*v})for tab in t)

def add_targets(ts):
    result=[Counter()for _ in range(4)]
    for t in ts:
        for a,b in zip(result,t):a.update(b)
    return tuple(result)

def count_positive(M,t):
    a,b,c,d=t
    rows=[(x,v)for x,v in a.items()if v];cols=[(y,v)for y,v in b.items()if v]
    rem_b=Counter(b);rem_c=Counter(c);rem_d=Counter(d)
    def row(i,j,left):
        if i==len(rows):return int(not any(rem_b.values()) and not any(rem_c.values()) and not any(rem_d.values()))
        if j==len(cols):
            return row(i+1,0,rows[i+1][1] if i+1<len(rows)else 0) if left==0 else 0
        x=rows[i][0];y=cols[j][0];f=M[x][y];r=M[y][x]
        cap=min(left,rem_b[y],rem_c[f],rem_d[r]);tot=0
        for v in range(cap+1):
            rem_b[y]-=v;rem_c[f]-=v;rem_d[r]-=v
            tot+=row(i,j+1,left-v)
            rem_b[y]+=v;rem_c[f]+=v;rem_d[r]+=v
        return tot
    return row(0,0,rows[0][1] if rows else 0)

def ambient_cycle(M,h):
    orbit=[0];g=M[0][h]
    while g:
        orbit.append(g);g=M[g][h]
    p=len(orbit);assert p>1
    b=Counter({y:1 for y in orbit})
    t=(Counter({0:p-1,h:1}),b,b,b)
    w={(x,y):F(1 if x==h else p-1,p)for x in (0,h)for y in orbit}
    assert push(M,w)==t
    return t,w,p

def lift_real(M,H,w,h):
    n=len(H);a,b=tagpair(H,h)
    return {(x*n+a,y*n+b):v for (x,y),v in w.items()}

def inverse_real(M,w):
    iv=invs(M);return {(iv[y],iv[x]):v for (x,y),v in w.items()}

def controls():
    counts=[0]*5
    for name,M,H in [
      ('C2 x V4',cyclic(2),direct(cyclic(2),cyclic(2))),('C3 x C3',cyclic(3),cyclic(3)),
      ('C4 x V4',cyclic(4),direct(cyclic(2),cyclic(2))),('C5 x C5',cyclic(5),cyclic(5)),
      ('V4 x V4',direct(cyclic(2),cyclic(2)),direct(cyclic(2),cyclic(2))),
      ('S3 x V4',dihedral(3),direct(cyclic(2),cyclic(2))),('D8 x V4',dihedral(4),direct(cyclic(2),cyclic(2))),
      ('Q8 x V4',quaternion(2),direct(cyclic(2),cyclic(2))),('C7:C3 x C3',semi(7,3,2),cyclic(3)),
      ('Heis27 x C3',heisenberg(),cyclic(3))]:
        P=direct(M,H);test=hnf_tester(P);test0=hnf_tester(M);n=len(M)
        rng=random.Random(n)
        # Compatible arbitrary integer (not necessarily nonnegative/real feasible)
        # targets by independently perturbing equal-total slot tables and swapping
        # product labels within a conjugacy class.
        iv=invs(M)
        for z in range(40):
            w={(rng.randrange(n),rng.randrange(n)):rng.randrange(-3,4) for _ in range(6)}
            t=push(M,w)
            # Preserve common totals and shared conjugacy class push.
            g,j=rng.randrange(n),rng.randrange(n)
            t[0][g]+=1;t[0][j]-=1
            g,j=rng.randrange(n),rng.randrange(n)
            t[2][g]+=2;t[2][j]-=2;t[3][g]+=2;t[3][j]-=2
            g,j=rng.randrange(n),rng.randrange(n);u=conjugate(M,iv,j,g)
            t[3][u]+=1;t[3][g]-=1
            ti=invert_target(M,t)
            assert test(tagged(M,H,[t],[1]))==test0(t)
            assert test0(ti)==test0(t)
            assert test(tagged(M,H,[t,ti],[0,1]))
            # A second compatible arbitrary target from literal signed law.
            v=push(M,{(rng.randrange(n),rng.randrange(n)):2})
            v[1][g]+=1;v[1][j]-=1
            assert test(tagged(M,H,[t,v],[0,1]))==test0(add_targets([t,v]))
            counts[0]+=4
        for h in range(1,n):
            t,w,p=ambient_cycle(M,h)
            ti=invert_target(M,t);T=tagged(M,H,[t,ti],[0,1])
            wT=lift_real(M,H,w,0);wT.update(lift_real(M,H,inverse_real(M,w),1))
            assert push(P,wT)==T and test(T)
            counts[1]+=1
            # Exact integer count on cycle baseline: one common constant
            # allocation per block, exists iff p divides multiplier.
            # Literal enumeration at small h only to keep replay bounded.
            if p<=5 and h<=2:
                for k in [1,2,p,p+1,2*p]:
                    expected=int(k%p==0)
                    assert count_positive(M,scale(t,k))==expected
                    assert count_positive(M,scale(ti,k))==expected
                    # Literal enumeration can grow; use direct block count at k=1
                    if k==1:assert count_positive(P,scale(T,k))==expected
                    counts[2]+=2+(k==1)
            if not test0(t):counts[3]+=1
            # Lattice of minimal face cycle via unique real law:
            # fixed uniform allocation denominator p, inverse same. For arbitrary
            # independently variable row coefficient, exact q is denominator.
            assert lcm(*(v.denominator for v in wT.values()))==p
            counts[4]+=1
        print(name,'actual rectangle-HNF',n,len(P),'compatible panels',40,'cycle targets',n-1,flush=True)
    print('totals',counts,flush=True)



def off_columns(A,B,n):
    C=[(a+b)%n for a,b in zip(A,B)];r=len(A)
    assert len(set(C))==r
    edges=[];cols=[]
    for i,j in product(range(r),repeat=2):
        if i==j or (A[i]+B[j])%n not in C:continue
        k=C.index((A[i]+B[j])%n);edges.append((i,j,k))
        cols.append([int(i==x)-int(j==x)for x in range(r)]+[int(i==x)-int(k==x)for x in range(r)]+[1])
    return edges,cols

def diagonal_unique(A,B,n):
    edges,cols=off_columns(A,B,n);r=len(A)
    if not cols:return True,True
    # 0 belongs to convex hull of deviation columns iff a nontrivial
    # offdiagonal fractional direction exists. Every minimal-support
    # certificate uses independent homogenized columns.
    rhs=Matrix([0]*(2*r)+[1])
    for k in range(1,min(2*r-1,len(cols))+1):
        for ix in combinations(range(len(cols)),k):
            X=Matrix([cols[i]for i in ix]).T
            if X.rank()!=k:continue
            try:q=X.gauss_jordan_solve(rhs)[0]
            except ValueError:continue
            if min(q)>=0:return False,False
    return True,False

def tag_controls():
    counts=[0,0,0]
    for n in range(2,7):
      for r in range(2,min(n,4)+1):
        c=[0,0,0]
        # Translate independently so first matched pair is (0,0).
        for A1 in combinations(range(1,n),r-1):
          A=(0,)+A1
          for B1 in permutations(range(1,n),r-1):
            B=(0,)+B1
            if len({(a+b)%n for a,b in zip(A,B)})!=r:continue
            u,ind=diagonal_unique(A,B,n)
            c[0]+=1;c[1]+=u;c[2]+=ind
        counts=[a+b for a,b in zip(counts,c)]
        print('tag menus',n,r,c,flush=True)
    assert diagonal_unique((0,1,2),(0,1,2),5)==(True,False)
    # The quadratic potential, integer-scaled, on the nonwrapping tags.
    for n in range(3,18,2):
        A=tuple(range((n+1)//2));B=A
        for i,j,k in off_columns(A,B,n)[0]:
            assert 2*A[i]**2+2*B[j]**2-(A[k]+B[k])**2==(A[i]-B[j])**2>0
    # Tensor extraction: fixed squared-row and squared-column sums.
    A=(0,1,2);n=5
    for m in range(1,5):
        groups={}
        for w in product(range(3),repeat=m):groups.setdefault(sum(A[x]**2 for x in w),[]).append(w)
        C=max(groups.values(),key=len);assert len(C)*(4*m+1)>=3**m
        S=set(C)
        for u,v in product(C,repeat=2):
            w=tuple((A[x]+A[y])*3%5 for x,y in zip(u,v)) # inverse 2 mod5
            if w in S:assert u==v==w
        print('tensor extraction',m,len(C),flush=True)
    print('tag totals [distinct,unique,induced]',counts,flush=True)


def count_product_controls():
    # Shared output tag counterexample: two C2 holes become integral
    # by using the two opposite matchings in the two tag blocks.
    M=cyclic(2);H=cyclic(2);P=direct(M,H)
    t,_,_=ambient_cycle(M,1)
    pooled=[Counter()for _ in range(4)]
    for tag in range(2):
        for out,tab,a in zip(pooled,t,(tag,tag,0,0)):
            for g,v in tab.items():out[2*g+a]+=v
    w={(2*x,2*x):1 for x in range(2)}
    w.update({(2*x+1,2*(1-x)+1):1 for x in range(2)})
    assert push(P,w)==tuple(pooled) and count_positive(M,t)==0
    # Nontrivial product counts, not just 0 or 1.
    M=cyclic(3);H=cyclic(3);P=direct(M,H)
    a=Counter({x:1 for x in range(3)});t=(a,a,a,a)
    T=tagged(M,H,[t,t],[0,1])
    vals=[]
    for k in (1,2):
        u=count_positive(M,scale(t,k));v=count_positive(P,scale(T,k))
        assert u>1 and v==u*u
        vals.append((k,u,v))
    # Different minimal face periods: C6 cycles of lengths 2 and 3,
    # each repeated with its inverse; a nonwrapping four-tag list in C7.
    M=cyclic(6);H=cyclic(7);P=direct(M,H)
    t2,w2,p2=ambient_cycle(M,3);t3,w3,p3=ambient_cycle(M,2)
    T=tagged_cyclic_general(M,H,[t2,invert_target(M,t2),t3,invert_target(M,t3)])
    W={}
    for i,w in enumerate((w2,inverse_real(M,w2),w3,inverse_real(M,w3))):
        W.update({(x*7+i,y*7+i):v for (x,y),v in w.items()})
    assert push(P,W)==T and hnf_tester(P)(T)
    assert lcm(*(v.denominator for v in W.values()))==6
    # Uniqueness is checked by literal counts in the component fibres:
    # an integral allocation exists iff its multiplier is divisible by p.
    for k in range(1,7):
        assert count_positive(M,scale(t2,k))*count_positive(M,scale(t3,k))==int(k==6)
    print('pooled-tag counterexample PASS; count products',vals,'mixed periods',p2,p3,'lcm6 PASS',flush=True)

def tagged_cyclic_general(M,H,targets):
    n=len(H);out=[Counter()for _ in range(4)]
    for i,t in enumerate(targets):
        for tab,a,z in zip(t,(i,i,2*i,2*i),out):
            for g,v in tab.items():z[n*g+a]+=v
    return tuple(out)

if __name__=='__main__':
    controls();tag_controls();count_product_controls()
