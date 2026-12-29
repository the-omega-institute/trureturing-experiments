from itertools import product, permutations, combinations
from fractions import Fraction as F
from collections import Counter
from math import lcm
import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def dihedral(n):
 E=list(product(range(2),range(n)))
 return tabulate(E,lambda x,y:(x[0]^y[0],(x[1]+(-1)**x[0]*y[1])%n))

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

def gamma3(M):
    n=len(M);inv=invs(M)
    comm=lambda a,b:M[M[a][b]][inv[M[b][a]]]
    W=group_closure(M,{comm(a,b)for a in range(n)for b in range(n)})
    return group_closure(M,{comm(a,b)for a in range(n)for b in W})

def quotient(M,N):
    q={};reps=[]
    for a in range(len(M)):
        if a in q:continue
        k=len(reps);reps.append(a)
        for n in N:q[M[a][n]]=k
    Q=[[q[M[a][b]]for b in reps]for a in reps]
    return Q,[q[x]for x in range(len(M))]

def dup(T,pi):
    return tuple(Counter({g:t[pi[g]]for g in range(len(pi))if t[pi[g]]})for t in T)

def project(T,pi):
    ans=[]
    for t in T:
        b=Counter()
        for g,v in t.items():b[pi[g]]+=v
        ans.append(b)
    return tuple(ans)

def uniform_section(M,pi,w):
    N=[g for g,q in enumerate(pi)if q==0];reps={q:pi.index(q)for q in set(pi)}
    table=Counter()
    for (u,v),g in w.items():
        a,b=reps[u],reps[v]
        for n in N:table[M[a][n],M[n][b]]+=g
    return table

def check_section(name,M,Q,pi):
    n=len(M);q=len(Q);N=[g for g in range(n)if pi[g]==0];d=len(N);inv=invs(M)
    fibers=[[g for g in range(n)if pi[g]==a]for a in range(q)]
    assert all(len(F)==d for F in fibers)
    assert all(pi[M[x][y]]==Q[pi[x]][pi[y]]for x,y in product(range(n),repeat=2))
    assert d%2 and len({M[g][g]for g in N})==d
    invchecks=0;badcosets=set()
    if n%2:assert len({M[g][g]for g in range(n)})==n
    for c in range(n):
        images={M[M[x][c]][x]for x in N}
        inv_exists=any(conjugate(M,inv,M[c][y],u)==inv[u]for u in N if u for y in N)
        assert (len(images)<d)==inv_exists
        if inv_exists:badcosets.add(pi[c])
        assert all(pi[x]==pi[c]for x in images)
        if n%2:
            assert {M[g][g]for g in fibers[pi[c]]}==set(fibers[Q[pi[c]][pi[c]]])
        invchecks+=1
    sections=avgchecks=coverage=0
    for a,b in product(range(q),repeat=2):
        tq=push(Q,{(a,b):1});t=dup(tq,pi)
        avg={(x,y):F(1,d)for x in fibers[a]for y in fibers[b]}
        assert push(M,avg)==t
        avgchecks+=1
        # For eligible reverse product cosets every representative section
        # works. Check all representative choices and exact coverage count.
        if Q[b][a] in badcosets:continue
        cover=Counter()
        for x,y in product(fibers[a],fibers[b]):
            table=Counter((M[x][z],M[z][y])for z in N)
            assert len(table)==d and push(M,table)==t
            sections+=1;cover.update(table)
        assert cover==Counter({(x,y):d for x in fibers[a]for y in fibers[b]})
        coverage+=len(cover)
    print(name,'order',n,'quotient',q,'kernel',d,'bad cosets',sorted(badcosets),'inverse checks',invchecks,'column sections',sections,'average',avgchecks,'covered pairs',coverage,flush=True)
    return invchecks,sections,avgchecks,coverage

def integer_solution(M,target):
    # Solve the full integer observation matrix, retaining a literal signed
    # table certificate. Each unit pivot eliminates one variable via an
    # integer equation and records exact back-substitution.
    n=len(M);cols=list(product(range(n),repeat=2))
    A=np.zeros((4*n,n*n),dtype=np.int64)
    for j,(x,y) in enumerate(cols):
        for s,g in enumerate((x,y,M[x][y],M[y][x])):A[s*n+g,j]=1
    b=np.array([T[g]for T in target for g in range(n)],dtype=np.int64)
    steps=[]
    while A.size:
        keep=np.any(A,axis=1);assert all(b[~keep]==0);A=A[keep];b=b[keep]
        if not A.size:break
        assert int(np.max(np.abs(A),initial=0))<10**7 and int(np.max(np.abs(b),initial=0))<10**7
        loc=np.argwhere(np.abs(A)==1)
        if not len(loc):break
        counts=np.count_nonzero(A,axis=1);i,j=map(int,loc[np.argmin(counts[loc[:,0]])])
        piv=A[i,:].copy()*A[i,j];rhs=int(b[i]*A[i,j]);coeff=A[:,j].copy()
        steps.append((cols[j],[(cols[k],int(c))for k,c in enumerate(piv)if k!=j and c],rhs))
        A-=coeff[:,None]*piv[None,:];b-=coeff*rhs
        A=np.delete(np.delete(A,i,axis=0),j,axis=1);b=np.delete(b,i)
        cols.pop(j)
    if A.size:
        D,S,Q=smith_normal_decomp(Matrix(A.tolist()),domain=ZZ)
        assert S*Matrix(A.tolist())*Q==D
        rhs=S*Matrix(b.tolist());z=[0]*len(cols)
        for i in range(len(rhs)):
            d=int(D[i,i])if i<min(D.shape)else 0
            if d:
                assert int(rhs[i])%d==0;z[i]=int(rhs[i])//d
            else:assert not rhs[i]
        values=list(Q*Matrix(z))
    else:
        assert all(b==0);values=[0]*len(cols)
    w={c:int(v)for c,v in zip(cols,values)}
    for j,row,rhs in reversed(steps):w[j]=rhs-sum(c*w[v]for v,c in row)
    w={k:v for k,v in w.items()if v}
    assert push(M,w)==target
    return w

def parity(M,T,selected):
    """Every allowed column has even selected-label incidence; target odd."""
    cells=[(x,y,M[x][y],M[y][x])for x in T[0]for y in T[1]if M[x][y]in T[2]and M[y][x]in T[3]]
    assert all(sum(cell[s]==g for s,g in selected)%2==0 for cell in cells)
    assert sum(T[s][g]for s,g in selected)%2==1
    return len(cells)

def persistent_action_lifts(panels):
    Q=semi(7,3,4)
    X,Y,C,D=(1,18,3,13),(0,4,11,10),(1,8,13,14),(1,5,13,17)
    t=tuple(map(Counter,(X,Y,C,D)));sel=((0,1),(1,4),(2,1))
    assert parity(Q,t,sel)==8
    twice=Counter((X[i],Y[j])for i in range(4)for j in (i,(i+1)%4))
    assert push(Q,twice)==tuple(Counter({g:2*v for g,v in T.items()})for T in t)
    assert hnf_tester(Q)(t)
    signed=integer_solution(Q,t);assert push(Q,signed)==t
    print('order21 exact signed preimage',len(signed),'nonzero cells',flush=True)
    holes=0
    for name,M,q,pi in panels:
        if q!=Q:continue
        N=pi.count(0);assert N%2
        T=dup(t,pi)
        W=uniform_section(M,pi,signed);assert push(M,W)==T
        real=uniform_section(M,pi,{k:F(v,2)for k,v in twice.items()})
        assert push(M,real)==T and all(x>0 for x in real.values())
        double=uniform_section(M,pi,twice);assert push(M,double)==tuple(Counter({g:2*v for g,v in R.items()})for R in T)
        assert project(T,pi)==tuple(Counter({g:N*v for g,v in R.items()})for R in t)
        # Pull back the parity certificate on all literal allowed G cells.
        selected={(s,g)for s,z in sel for g in range(len(M))if pi[g]==z}
        assert parity(M,T,selected)==8*N*N
        holes+=1
        print(name,'persistent lifted hole degree',4*N,'support lattice parity odd; double positive, signed preimage exact',len(W),flush=True)
    return holes

def face_and_transient():
    cases=[
        ('C9',cyclic(9),[3,2,5,8,0,6],[0,6,5,2,0,6],[0,6,1,7,3,8],(2,2),
        {(5,5):1,(5,2):2,(0,0):2,(0,6):1,(3,0):2,(3,6):1,(2,6):3,(2,5):1,(2,2):2,(8,5):1,(8,2):2,(6,0):2,(6,6):1}),
        ('C11',cyclic(11),[7,4,1,2,8,0],[0,2,6,9,4,1],[6,7,10,1,0,9],(2,3),
        {(2,9):2,(2,4):2,(2,3):2,(4,6):1,(4,1):1,(4,3):1,(1,0):1,(1,6):1,(1,9):1,(0,0):1,(0,6):1,(0,1):1,(7,0):1,(7,2):2,(8,2):1,(8,4):1,(8,1):1}),
        ('C13',cyclic(13),[12,8,10,2,6,5],[0,4,7,5,1,12],[7,3,2,4,12,5],(7,4),
        {(8,4):2,(8,7):1,(10,7):1,(10,5):1,(10,1):1,(2,0):1,(2,5):1,(2,1):1,(6,1):1,(6,12):2,(5,0):1,(5,7):1,(5,12):1,(7,0):1,(7,4):2,(12,4):2,(12,5):1})]
    checks=0
    for name,M,X,Y,Z,pad,triple in cases:
        t=tuple(map(Counter,(X,Y,Z,Z)));g,h=pad
        w=Counter((X[i],Y[j])for i in range(6)for j in (i,(i+1)%6))
        assert push(M,w)==tuple(Counter({i:2*v for i,v in T.items()})for T in t)
        if name=='C9':
            # Positive-support labels over-approximate minimal cone face.
            labels=[(i,g)for i,T in enumerate(t)for g in T]
            cells=[(x,y,M[x][y],M[y][x])for x in t[0]for y in t[1]if M[x][y]in t[2]and M[y][x]in t[3]]
            A=Matrix([[int(cell[i]==g)for cell in cells]for i,g in labels])
            b=Matrix([t[i][g]for i,g in labels]);zero=[j for j,(x,y,_,_)in enumerate(cells)if not w[x,y]]
            ns=A.nullspace();assert len(ns)==1 and len(zero)==2 and ns[0][zero[0]]*ns[0][zero[1]]<0
            # Any feasible perturbation of the half law lies in this
            # one-dimensional kernel; both zero cells must remain zero.
            assert len(cells)==14
            F=A[:,[j for j in range(len(cells))if j not in zero]]
            q=lambda B:lcm(*(int(v.q)for v in hermite_normal_form(B).gauss_jordan_solve(b)[0]))
            assert q(A)==1 and q(F)==2
            print('C9 base degree6 support-lattice q1, true minimal face q2 (two forced-zero cells)',flush=True)
        T=tuple(R+Counter({z:1})for R,z in zip(t,(g,h,M[g][h],M[h][g])))
        w[g,h]+=2
        assert push(M,w)==tuple(Counter({i:2*v for i,v in R.items()})for R in T)
        assert push(M,triple)==tuple(Counter({i:3*v for i,v in R.items()})for R in T)
        assert hnf_tester(M)(T)
        X,Y=[tuple(sorted(R.elements()))for R in T[:2]]
        c,d=map(lambda R:tuple(sorted(R.elements())),T[2:])
        for P in set(permutations(Y)):
            assert (tuple(sorted(M[x][y]for x,y in zip(X,P))),tuple(sorted(M[y][x]for x,y in zip(X,P))))!=(c,d)
            checks+=1
        print(name,'degree7 transient true hole, 2 and3 positive, all >=2 multipliers; 1 rejected',len(set(permutations(Y))),flush=True)
    return checks

def cyclic_sub(M,h):
    H={0};z=h
    while z!=0:H.add(z);z=M[z][h]
    return H

def sharp_loss():
    # A degree-p eligible singleton transfer has q=p; uniform lift along
    # central kernel C_p is positive by this explicit Latin assignment.
    controls=0
    for p in (3,5,7,11):
        A=direct(cyclic(p),cyclic(p))
        w=Counter()
        for i,k in product(range(p),repeat=2):
            x=i if k!=p-1 else p+(i+1)%p
            w[x,i*p+k]+=1
        a=Counter({i:p-1 for i in range(p)});a.update({p+i:1 for i in range(p)})
        b=Counter({i:1 for i in range(p*p)})
        assert push(A,w)==(a,b,b,b)
        controls+=len(w)
    # Actual odd class3 group with a prime-order eligible element.
    Q=jordan81();W=gamma3(Q);h=next(x for x in W if x);H=cyclic_sub(Q,h);assert len(H)==3
    b=Counter({x:1 for x in H});t=(Counter({0:2,h:1}),b,b,b)
    assert hnf_tester(Q)(t)
    real={(x,y):F(2 if x==0 else 1,3)for x in (0,h)for y in H}
    assert push(Q,real)==t
    # Any positive completion of any k-fold target has row allocation
    # invariant under h-shift, so its mass k must be divisible by3.
    assert {Q[h][x]for x in H}==H and {Q[x][h]for x in H}==H
    G=direct(Q,cyclic(3));pi=[g//3 for g in range(len(G))];powers=[0,h,Q[h][h]]
    w=Counter()
    for i,k in product(range(3),repeat=2):
        x=i if k!=2 else h*3+(i+1)%3
        w[x,3*powers[i]+k]+=1
    assert push(G,w)==dup(t,pi)
    print('Sharp obstruction loss Jordan81->self target, central extension xC3: q_Q=3, D(t) positive q_G=1; general p^2 Latin checks',controls,flush=True)
    return controls

def persistent_other_templates():
    # Exact parity certificates attached to prior full equality menus.
    # Selecting these label slots gives an odd target evaluation and an
    # even evaluation on every allowed column, so all odd multiples fail.
    C=[('C13 rank-one',cyclic(13),[12,8,10,2,6,5],[0,4,7,5,1,12],[7,3,2,4,12,5],[7,3,2,4,12,5],[(0,2),(0,6),(0,5),(1,7),(1,5),(1,1),(3,2),(3,4),(3,5)],(1,2,3,4,5,0)),
       ('C5² rank-two',direct(cyclic(5),cyclic(5)),[4,14,10,18,0,7],[0,8,24,16,4,1],[1,7,17,4,8,9],[1,7,17,4,8,9],[(0,10),(1,16),(3,9)],(1,2,3,4,5,0)),
       ('Heisenberg27 Lie menu',heisenberg(),[0,20,17,5,8,24],[23,24,16,0,6,10],[23,24,15,7,2,5],[23,24,17,6,2,5],[(0,5),(1,6),(3,5)],(1,2,0,4,5,3))]
    total=0
    for name,M,X,Y,Z,V,sel,cycle in C:
        t=tuple(map(Counter,(X,Y,Z,V)));count=parity(M,t,sel);total+=count
        w=Counter((X[i],Y[j])for i in range(6)for j in (i,cycle[i]))
        assert push(M,w)==tuple(Counter({g:2*v for g,v in R.items()})for R in t)
        assert hnf_tester(M)(t)
        print(name,'persistent parity certificate',len(sel),'labels, allowed cells',count,flush=True)
    return total

def main():
    Q=semi(7,3,4)
    J=jordan81();JQ,Jpi=quotient(J,gamma3(J))
    panels=[('Heis27->C3²',heisenberg(),direct(cyclic(3),cyclic(3)),[g//3 for g in range(27)]),
      ('Jordan81->Q27',J,JQ,Jpi),
      ('C7:C3->C3',Q,cyclic(3),[g%3 for g in range(21)]),
      ('C7:C9->C7:C3',semi(7,9,4),Q,[(g//9)*3+(g%9)%3 for g in range(63)]),
      ('C49:C3->C7:C3',semi(49,3,18),Q,[((g//3)%7)*3+g%3 for g in range(147)]),
      ('C7:C3 x C3->C7:C3',direct(Q,cyclic(3)),Q,[g//3 for g in range(63)]),
      ('C7:C6->C6 even G no kernel inversion',semi(7,6,4),cyclic(6),[g%6 for g in range(42)]),
      ('C3 x C2->C2 even G central kernel',direct(cyclic(3),cyclic(2)),cyclic(2),[g%2 for g in range(6)]),
      ('S3->C2 kernel inversion failure',dihedral(3),cyclic(2),[g//3 for g in range(6)])]
    totals=[0]*4
    for name,G,H,pi in panels:
        z=check_section(name,G,H,pi);totals=[a+b for a,b in zip(totals,z)]
    holes=persistent_action_lifts(panels)
    transient=face_and_transient()
    sharp=sharp_loss()
    extra=persistent_other_templates()
    print('ALL EXACT PASS',totals,'inverse/sections/average/coverage;',holes,'persistent lifts;',transient,'transient-positive candidates rejected;',sharp,'sharp-loss Latin cells;',extra,'other parity cells')
if __name__=='__main__':main()
