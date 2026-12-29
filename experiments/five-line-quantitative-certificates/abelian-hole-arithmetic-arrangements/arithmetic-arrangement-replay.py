from itertools import product, permutations, combinations
from fractions import Fraction as F
from collections import Counter, defaultdict
from functools import lru_cache
from math import lcm, gcd
import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))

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

def smith(rows,n):
    if not rows:return ()
    S=smith_normal_form(Matrix(rows),domain=ZZ)
    assert S.cols==n
    return tuple(abs(int(S[i,i]))for i in range(min(S.shape))if S[i,i])

# Each item gives literal seed group table, matching lists X,Y,Z, target
# canonical abelian presentation moduli (0=free), prescribed coordinate
# vectors for SORTED distinct support labels, exact weighted automorphism.
def instances():
    return [
    ('two-block-even',cyclic(8),[0,4,1,5],[0,4,1,5],[0,2,4,6],(2,0,0),
      [[(0,0,0),(0,1,-1),(1,0,0),(1,1,-1)],[(0,0,0),(1,0,1),(1,0,0),(0,0,1)],[(0,0,0),(1,1,0),(1,0,0),(0,1,0)]],32),
    ('three-torsion-C9',cyclic(9),[3,2,5,8,0,6],[0,6,5,2,0,6],[0,6,1,7,3,8],(3,0),
      [[(0,0),(1,1),(1,0),(2,1),(2,0),(0,1)],[(0,0),(1,1),(2,1),(2,0)],[(0,0),(1,2),(1,0),(2,0),(0,2),(0,1)]],2),
    ('three-torsion-C3square',direct(cyclic(3),cyclic(3)),[3,2,5,8,0,6],[0,6,8,5,0,6],[0,6,1,7,3,8],(3,0),
      [[(0,0),(1,1),(1,0),(2,1),(2,0),(0,1)],[(0,0),(2,1),(2,0),(0,1)],[(0,0),(2,2),(1,0),(2,0),(1,2),(0,1)]],2),
    ('eleven-torsion',cyclic(11),[7,4,1,2,8,0],[0,2,6,9,4,1],[6,7,10,1,0,9],(11,),
      [[(0,),(10,),(9,),(7,),(4,),(3,)],[(0,),(10,),(9,),(7,),(5,),(2,)],[(0,),(10,),(5,),(4,),(2,),(1,)]],1),
    ('rank-one',cyclic(13),[12,8,10,2,6,5],[0,4,7,5,1,12],[7,3,2,4,12,5],(0,),
      [[(0,),(2,),(7,),(4,),(1,),(-2,)],[(0,),(-8,),(-6,),(-1,),(-4,),(-5,)],[(0,),(-8,),(-3,),(2,),(-1,),(-2,)]],1),
    ('rank-two',direct(cyclic(5),cyclic(5)),[4,14,10,18,0,7],[0,8,24,16,4,1],[1,7,17,4,8,9],(0,0),
      [[(0,0),(-1,3),(0,1),(1,-1),(0,2),(2,-3)],[(0,0),(1,-3),(-1,3),(1,-2),(0,-2),(1,-4)],[(1,-3),(-1,3),(0,1),(1,-2),(2,-5),(1,0)]],1)]

def get(M,X,Y,Z):
    a,b,c=map(Counter,(X,Y,Z));xs,ys,zs=map(sorted,(a,b,c))
    E={(i,j,k)for i,x in enumerate(xs)for j,y in enumerate(ys)for k,z in enumerate(zs)if M[x][y]==z}
    return (tuple(a[x]for x in xs),tuple(b[y]for y in ys),tuple(c[z]for z in zs)),E

def isos(A,B):
    aw,aE=A;bw,bE=B
    if sorted(aw[0])!=sorted(bw[0])or sorted(aw[1])!=sorted(bw[1])or sorted(aw[2])!=sorted(bw[2]):return 0
    def perms(slot):
        A=defaultdict(list);B=defaultdict(list)
        for i,w in enumerate(aw[slot]):A[w,sum(e[slot]==i for e in aE)].append(i)
        for i,w in enumerate(bw[slot]):B[w,sum(e[slot]==i for e in bE)].append(i)
        if set(A)!=set(B)or any(len(A[k])!=len(B[k])for k in A):return []
        out=[]
        for z in product(*(permutations(B[k])for k in A)):
            t=[None]*len(aw[slot])
            for k,perm in zip(A,z):
                for i,j in zip(A[k],perm):t[i]=j
            out.append(t)
        return out
    P,Q=perms(0),perms(1);lookup={(i,j):k for i,j,k in bE}
    n=0
    for p,q in product(P,Q):
        z={};zs=set()
        for i,j,k in aE:
            l=lookup.get((p[i],q[j]))
            if l is None or aw[2][k]!=bw[2][l]or (k in z and z[k]!=l)or(k not in z and l in zs):break
            z[k]=l;zs.add(l)
        else:n+=1
    return n

def coordinates(T,mod,C):
    w,E=T;r,s,t=map(len,w);n=r+s+t-2;l=len(mod)
    def gen(slot,i):
        if slot==0:return [int(j==i-1)for j in range(n)]if i else [0]*n
        if slot==1:return [int(j==r+i-2)for j in range(n)]if i else [0]*n
        return [int(j==r+s-2+i)for j in range(n)]
    def eq(i,j,k):return tuple(a+b-c for a,b,c in zip(gen(0,i),gen(1,j),gen(2,k)))
    rows=[eq(*e)for e in sorted(E)]
    rows.append(tuple(sum(((-1)**(slot==2))*w[slot][i]*gen(slot,i)[d]for slot in range(3)for i in range(len(w[slot])))for d in range(n)))
    def reduce(v):return tuple(a%d if d else a for a,d in zip(v,mod))
    assert C[0][0]==C[1][0]==(0,)*l
    V=C[0][1:]+C[1][1:]+C[2]
    assert len(V)==n
    def project(v):return reduce([sum(v[i]*V[i][j]for i in range(n))for j in range(l)])
    assert all(project(row)==(0,)*l for row in rows)
    # The presented group and displayed coordinate group have identical Smith
    # type, and the displayed generator images generate the latter.
    ds=smith(rows,n);assert n-len(ds)==mod.count(0)
    assert tuple(d for d in ds if d>1)==tuple(d for d in mod if d)
    R=[tuple(d*int(j==i)for j in range(l))for i,d in enumerate(mod)if d]
    assert smith(V+R,l)==(1,)*l
    D={project(eq(*e))for e in product(range(r),range(s),range(t))if e not in E}
    for slot in range(3):
        for i,j in combinations(range(len(w[slot])),2):
            D.add(project([a-b for a,b in zip(gen(slot,i),gen(slot,j))]))
    D=sorted({min(v,reduce([-x for x in v]))for v in D})
    assert (0,)*l not in D
    return tuple(D)

EXPECTED3=((0,-2),(0,-1),(1,-2),(1,-1),(1,0),(1,1),(1,2))
EXPECTED11=tuple((i,)for i in range(1,6))
EXPECTED1=tuple((-i,)for i in (15,14,*range(12,0,-1)))
EXPECTED2=((-4,8),(-4,9),(-4,10),(-4,11),(-3,6),(-3,7),(-3,8),(-3,9),(-3,10),(-2,1),(-2,2),(-2,3),(-2,4),(-2,5),(-2,6),(-2,7),(-2,8),(-1,-2),(-1,-1),(-1,0),(-1,1),(-1,2),(-1,3),(-1,4),(-1,5),(0,-4),(0,-3),(0,-2),(0,-1))
EXPECTED_EVEN=((0,-1,0),(0,-1,1),(0,0,-1),(1,-1,0),(1,-1,1),(1,0,-1),(1,0,0))

@lru_cache(None)
def hnf(cols):
    H=hermite_normal_form(Matrix(list(cols)).T)
    return tuple(tuple(int(H[i,j])for i in range(H.rows))for j in range(H.cols))

def arrangement_terms(mod,D):
    n=len(mod);R=tuple(tuple(d*int(i==j)for j in range(n))for i,d in enumerate(mod)if d)
    A={hnf(R)if R else ():1}
    for d in D:
        B=Counter(A)
        for L,c in A.items():B[hnf(L+(d,))]-=c
        A={L:c for L,c in B.items()if c}
    out=Counter()
    for L,c in A.items():
        ds=smith(L,n)
        out[n-len(ds),tuple(d for d in ds if d>1)]+=c
    return {a:c for a,c in out.items()if c}
EXPECTED_TERMS={(2,()):1,(1,(4,)):-2,(1,(3,)):-3,(1,(2,)):-4,(1,()):-9,(0,(19,)):1,(0,(18,)):2,(0,(17,)):2,(0,(16,)):5,(0,(15,)):3,(0,(14,)):6,(0,(13,)):4,(0,(12,)):17,(0,(11,)):6,(0,(10,)):12,(0,(9,)):10,(0,(8,)):7,(0,(7,)):4,(0,(6,)):2,(0,(5,)):-3,(0,(4,4)):1,(0,(4,)):-17,(0,(3,3)):2,(0,(3,)):-21,(0,(2,8)):2,(0,(2,6)):2,(0,(2,4)):2,(0,(2,2)):-2,(0,(2,)):-22,(0,()):-8}

def matmul(M,p,a):
    if p<0:a=invs(M)[a];p=-p
    z=0
    for _ in range(p):z=M[z][a]
    return z

def evaluate(M,terms):
    n=len(M);cache={}
    def torsion(d):
        if d not in cache:cache[d]=sum(matmul(M,d,a)==0 for a in range(n))
        return cache[d]
    vals=0
    for (r,ds),c in terms.items():
        v=c*n**r
        for d in ds:v*=torsion(d)
        vals+=v
    return vals

def count_maps(M,mod,D,C=None,T=None,verify_targets=False,return_assignments=False):
    n=len(M);choices=[[a for a in range(n)if not d or matmul(M,d,a)==0]for d in mod]
    # Cache all scalar multiplications requested by D and coordinate labels.
    coeffs={p for row in D for p in row}
    if C is not None:coeffs|={p for slot in C for row in slot for p in row}
    mul={p:[matmul(M,p,a)for a in range(n)]for p in coeffs}
    def ev(v,args):
        z=0
        for p,a in zip(v,args):z=M[z][mul[p][a]]
        return z
    count=0;assignments=[]
    for args in product(*choices):
        if any(ev(d,args)==0 for d in D):continue
        count+=1
        if verify_targets or return_assignments:
            labels=tuple(tuple(ev(v,args)for v in slot)for slot in C)
            w,E=T
            assert all(len(set(row))==len(row)for row in labels)
            assert {(i,j,k)for i,x in enumerate(labels[0])for j,y in enumerate(labels[1])for k,z in enumerate(labels[2])if M[x][y]==z}==E
            assignments.append(labels)
    return count,assignments

def automorphic_targets(M,T,assignments,aut):
    n=len(M);w,E=T;out=set()
    for labels in assignments:
        for a,b in product(range(n),repeat=2):
            shifts=(a,b,M[a][b])
            out.add(tuple(tuple(sorted(M[shift][z]for z,k in zip(row,weights)for _ in range(k)))for shift,row,weights in zip(shifts,labels,w)))
    assert len(out)*aut==len(assignments)*n*n
    return len(out)

def generic_formula(M,name):
    n=len(M);t=lambda k:sum(matmul(M,k,a)==0 for a in range(n))
    if name=='two-block-even':return (t(2)-1)*(n-2)*(n-4)
    if name.startswith('three-torsion'):return (t(3)-1)*(n-3*t(2))
    if name=='eleven-torsion':return t(11)-1
    if name=='rank-one':
        return sum(all(matmul(M,k,a)!=0 for k in (*range(1,13),14,15))for a in range(n))
    return evaluate(M,EXPECTED_TERMS)

def main():
    cases=instances();meta={};pos=0
    for name,M,X,Y,Z,mod,C,aut in cases:
        T=get(M,X,Y,Z);D=coordinates(T,mod,C)
        exp=EXPECTED_EVEN if name=='two-block-even' else EXPECTED3 if name.startswith('three-torsion') else EXPECTED11 if name=='eleven-torsion' else EXPECTED1 if name=='rank-one' else EXPECTED2
        assert D==exp
        assert isos(T,T)==aut
        if name=='two-block-even':
            W=[(x,y,F(1,2))for q in ((0,4),(1,5))for x in q for y in q]
        else:W=[(X[i],Y[j],F(1,2))for i in range(6)for j in (i,(i+1)%6)]
        pos+=witness(name,M,W,len(X),(X,Y,Z,Z))
        terms=arrangement_terms(mod,D)
        if name=='rank-two':assert terms==EXPECTED_TERMS
        meta[name]=(T,mod,C,aut,D,terms)
        print('template',name,'edges',len(T[1]),'mod',mod,'D',len(D),'aut',aut,'IE terms',len(terms))
    assert isos(meta['three-torsion-C9'][0],meta['three-torsion-C3square'][0])==2
    groups=[('C'+str(i),cyclic(i))for i in (1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,19,23)]
    groups += [('V4',direct(cyclic(2),cyclic(2))),('V8',direct(direct(cyclic(2),cyclic(2)),cyclic(2))),('C2xC4',direct(cyclic(2),cyclic(4))),('C3²',direct(cyclic(3),cyclic(3))),('C5²',direct(cyclic(5),cyclic(5))),('C7²',direct(cyclic(7),cyclic(7)))]
    controls=total_labels=total_targets=0
    for gn,M in groups:
        receipt={}
        for name,(T,mod,C,aut,D,terms)in meta.items():
            q,lab=count_maps(M,mod,D,C,T,verify_targets=True)
            assert q==evaluate(M,terms)==generic_formula(M,name),(gn,name,q,evaluate(M,terms),generic_formula(M,name))
            controls+=1;total_labels+=len(lab)
            if len(M)<=13:
                total_targets+=automorphic_targets(M,T,lab,aut)
            receipt[name]=q
        print(gn,receipt)
    # The rank-two arithmetic arrangement's finite-field line counts.
    directions=tuple((p,len({(1,b*pow(a,-1,p)%p)if a else (0,1)for a,b in ((x%p,y%p)for x,y in EXPECTED2)if a or b}))for p in (5,7,11,13,17,19,23,29,31))
    assert directions==((5,6),(7,8),(11,12),(13,14),(17,16),(19,17),(23,18),(29,18),(31,18))
    prim={(a//gcd(a,b),b//gcd(a,b))for a,b in EXPECTED2}
    assert len(prim)==18 and max(abs(a*d-b*c)for a,b in prim for c,d in prim)==19
    print('ALL EXACT PASS',controls,'arrangement/group comparisons',total_labels,'literal label checks',total_targets,'actual unique targets (small panels, sum by template)',pos,'positive permutations')
if __name__=='__main__':main()
