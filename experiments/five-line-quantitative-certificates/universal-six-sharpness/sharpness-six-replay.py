from itertools import product, combinations, combinations_with_replacement, permutations
from fractions import Fraction as F
from collections import Counter
import sys

def tabulate(E,mul):
 ix={a:i for i,a in enumerate(E)}
 return [[ix[mul(a,b)]for b in E]for a in E]

def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]

def direct(M,N):
 E=list(product(range(len(M)),range(len(N))))
 return tabulate(E,lambda a,b:(M[a[0]][b[0]],N[a[1]][b[1]]))

def independent_inverse(cols):
 # choose independent coordinate rows with a simultaneous Gauss-Jordan
 # elimination of the d column coordinates. Keep original row indices.
 d=len(cols);n=len(cols[0]);a=[[F(c[i]) for c in cols] for i in range(n)];ids=list(range(n))
 for j in range(d):
  k=next((k for k in range(j,n) if a[k][j]),None)
  if k is None:return None
  a[j],a[k]=a[k],a[j];ids[j],ids[k]=ids[k],ids[j]
  t=a[j][j];a[j]=[x/t for x in a[j]]
  for k in range(j+1,n):
   if a[k][j]:
    t=a[k][j];a[k]=[v-t*w for v,w in zip(a[k],a[j])]
 idx=ids[:d]
 mat=[[F(c[i]) for c in cols]+[F(j==k)for k in range(d)]for j,i in enumerate(idx)]
 for j in range(d):
  k=next(k for k in range(j,d)if mat[k][j]);mat[j],mat[k]=mat[k],mat[j]
  t=mat[j][j];mat[j]=[x/t for x in mat[j]]
  for k in range(d):
   if k!=j:
    t=mat[k][j];mat[k]=[v-t*w for v,w in zip(mat[k],mat[j])]
 return idx,[r[d:]for r in mat]

def canon(M,k):
 n=len(M)
 return [X for X in combinations_with_replacement(range(n),k) if X[0]==0 and X==min(tuple(sorted(M[a][x]for x in X))for a in range(n))]

def inside(Z,Vs):
    # Use only support of proposed Z; all rows of every eligible endpoint
    # outside this support are zero. Caratheodory and fixed positive total
    # give a feasible subset iff some linearly independent endpoint subset
    # has nonnegative coefficients summing to one.
    zs=sorted(set(Z));E=[tuple(v[j]for j in zs)for v in Vs]
    t=tuple(Counter(Z)[j]for j in zs)
    tested=0
    for k in range(1,min(len(zs),len(E))+1):
        for sub in combinations(E,k):
            ii=independent_inverse(sub)
            if ii is None:continue
            idx,I=ii;v=[t[i]for i in idx]
            a=[sum(x*y for x,y in zip(row,v))for row in I]
            tested+=1
            if min(a)>=0 and all(sum(a[j]*sub[j][i]for j in range(k))==t[i]for i in range(len(zs))):
                assert sum(a)==1
                return True,tested
    return False,tested

def test(name,M,k):
    n=len(M);Xall=canon(M,k);counter=Counter()
    for ix,X in enumerate(Xall):
        for Y in Xall[ix:]:
            counter['input_pairs']+=1
            # Independent translations and exchanging X,Y preserve the abelian
            # problem, including the group moment. E exactly all positive
            # integer output multisets, even for repeated labels.
            E={tuple(sorted(M[x][y]for x,y in zip(X,P)))for P in set(permutations(Y))}
            U=sorted(set().union(*map(set,E)));C={c:Counter(c)for c in E}
            total=0
            for a in X+Y:total=M[total][a]
            for z in combinations_with_replacement(U,k):
                if z in E:continue
                t=0
                for a in z:t=M[t][a]
                if t!=total:continue
                counter['signed_absent']+=1
                Z=Counter(z);feasible=[w for w in C.values()if w.keys()<=Z.keys()]
                if not feasible:continue
                counter['support']+=1
                if not all(min(w[j]for w in feasible)<=Z[j]<=max(w[j]for w in feasible)for j in Z):continue
                counter['box']+=1
                is_hole,c=inside(z,feasible);counter['independent_simplexes']+=c
                assert not is_hole,(name,k,X,Y,z)
    print(name,k,'translation_classes',len(Xall),dict(counter),flush=True)
    return counter

if __name__=='__main__':
    cases=[('C9',cyclic(9)),('C3xC3',direct(cyclic(3),cyclic(3)))]
    if '--include-C11' in sys.argv:cases.append(('C11',cyclic(11)))
    totals=Counter()
    for name,M in cases:
        for k in range(1,6):totals.update(test(name,M,k))
    print('ALL EXACT PASS',dict(totals),'no degree≤5 true holes',flush=True)
