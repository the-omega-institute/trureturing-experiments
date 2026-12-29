from itertools import combinations_with_replacement,product
from collections import deque
from math import gcd
from fractions import Fraction
from random import Random
rng=Random(20261230)

def reachable(D,caps):
    r=1
    for d,u in zip(D,caps):
        p=0
        for x in range(u+1):p|=r<<(d*x)
        r=p
    return r

def universal(D,m):
    reach=reachable(D,[m]*len(D))
    return all((reach>>(m*c))&1 for c in range(sum(D)+1))

def residue_rep(D,W,r):
    # exclude the distinguished W coordinate and all W self-loop moves.
    todo=deque([0]);pred={0:None}
    while todo and r not in pred:
        u=todo.popleft()
        for j,d in enumerate(D):
            if d==W:continue
            v=(u+d)%W
            if v not in pred:
                pred[v]=(u,j);todo.append(v)
    assert r in pred
    x=[0]*len(D)
    while r:
        r,j=pred[r];x[j]+=1
    assert sum(x)<=W-1
    return x

def construct(D,m,c):
    W=max(D);j0=D.index(W);S=sum(D);n=m*c
    if c==0:return [0]*len(D),0
    if c==S:return [m]*len(D),0
    assert W>=4 and m>=(W-1)*(W-2)
    l=residue_rep(D,W,n%W)
    r=residue_rep(D,W,(m*S-n)%W)
    v=sum(a*b for a,b in zip(D,l))
    v2=sum(a*b for a,b in zip(D,r))
    assert v<=(W-1)**2 and v2<=(W-1)**2
    assert (n-v)%W==0 and (m*S-n-v2)%W==0
    y=(n-v)//W;yp=(m*S-n-v2)//W
    assert y>=0 and yp>=0
    if y<=m:
        l[j0]=y
        assert sum(a*b for a,b in zip(D,l))==n and all(0<=x<=m for x in l)
        return l,0
    hi=[m-x for x in r];hi[j0]=m-yp
    assert hi[j0]<=m
    # Distinguished variable y is not part of the monotone comparison.
    l[j0]=y
    counts=[hi[j]-l[j] if j!=j0 else 0 for j in range(len(D))]
    assert min(counts)>=0
    assert sum(a*b for a,b in zip(D,counts))%W==0
    remain=[j for j,k in enumerate(counts) for _ in range(k)]
    chunks=0
    while remain and l[j0]>m:
        prefix={0:0};rr=0
        for j,i in enumerate(remain[:W],1):
            rr=(rr+D[i])%W
            if rr in prefix:
                start=prefix[rr];end=j;break
            prefix[rr]=j
        else:raise AssertionError('zero-sum block not found')
        chunk=remain[start:end]; del remain[start:end]
        cost=sum(D[i] for i in chunk)
        assert 1<=len(chunk)<=W and cost%W==0 and 1<=cost//W<=W
        for i in chunk:l[i]+=1
        l[j0]-=cost//W;chunks+=1
        assert all(0<=l[i]<=hi[i]<=m for i in range(len(D)) if i!=j0)
        assert sum(a*b for a,b in zip(D,l))==n
    assert l[j0]<=m and l[j0]>=0
    assert min(l)>=0 and max(l)<=m
    return l,chunks

cases=targets=paths=chunks=unitcap=sharp=literal=scalechecks=0
# Exhaustively cover small coefficients including multiplicities and k>=3.
for W in range(1,11):
 for k in range(2,5):
  for D in combinations_with_replacement(range(1,W+1),k):
   if D[-1]!=W or gcd(*D)!=1:continue
   T=max(1,(W-1)*(W-2))
   for m in [T,T+1,T+3]:
    reach=reachable(D,[m]*k)
    for c in range(sum(D)+1):
     assert (reach>>(m*c))&1
     targets+=1
     if W>=4:
      _,nc=construct(D,m,c); paths+=1;chunks+=nc
    cases+=1
   for m in range(1,T):
    # Exact unit-cube test via independent brute product for modest cases.
    if m>7 or k>3:continue
    reach=reachable(D,[m]*k)
    vals={sum(a*b for a,b in zip(D,x)) for x in product(range(m+1),repeat=k)}
    assert all(bool((reach>>(m*c))&1)==(m*c in vals) for c in range(sum(D)+1))
    scalechecks+=1
# Random caps: exact verification through integer lattice subcell decomposition.
for _ in range(300):
 W=rng.randrange(4,24);k=rng.randrange(2,6)
 D=[W]+[rng.randrange(1,W+1) for _ in range(k-1)]
 if gcd(*D)!=1:continue
 U=[rng.randrange(1,5) for _ in D]
 m=(W-1)*(W-2)+rng.randrange(4)
 S=sum(d*u for d,u in zip(D,U))
 # select integer c, enumerate some actual unit cube offset covering c by greedy continuous fill.
 c=rng.randrange(1,S)
 rem=c;offset=[];res=[]
 for d,u in zip(D,U):
    val=min(Fraction(rem,d),u); rem-=d*val
    off=min(int(val),u-1);offset.append(off);res.append(val-off)
 assert rem==0
 cc=c-sum(d*u for d,u in zip(D,offset))
 assert 0<=cc<=sum(D)
 x,nc=construct(D,m,cc)
 x=[v+m*u for v,u in zip(x,offset)]
 assert all(0<=v<=m*u for v,u in zip(x,U)) and sum(d*v for d,v in zip(D,x))==m*c
 assert (reachable(D,[m*u for u in U])>>(m*c))&1
 unitcap+=1
# Sharp actual connected positive-lattice margin witnesses.
for W in range(3,40):
 D=[W-1,W-1,W];T=(W-1)*(W-2);m=T-1
 assert not (reachable(D,[m]*3)>>m)&1
 assert universal(D,T)
 E=[]
 for i,d in enumerate(D):
  for j in range(d):
   E.extend([((i,j),(i,j),1,i,True),((i,j),(i,(j+1)%d),0,i,False)])
 for i in range(2):E.append(((i,0),(i+1,0),0,-1,False))
 assert len(set(e[:3] for e in E))==len(E)
 def margins(ws):
    M={}
    for e,w in zip(E,ws):
     for h in range(3):
      q=h,e[h];M[q]=M.get(q,0)+w
    return M
 S=sum(D)
 p=[Fraction(1) if i<0 else Fraction(1,S) if s else 1-Fraction(1,S) for _,_,_,i,s in E]
 z=[1 if i<0 else [-1,0,1][i] if s else 1-[-1,0,1][i] for _,_,_,i,s in E]
 M=margins(p)
 assert min(p)>0 and min(M.values())>0 and all(Fraction(x).denominator==1 for x in M.values())
 assert margins(z)==M and M[(2,1)]==1 and M[(2,0)]==S+1
 sharp+=1;literal+=1
print('PASS',dict(unit_cube_cases=cases,unit_cube_targets=targets,constructive_paths=paths,
                 zero_sum_chunks=chunks,random_positive_caps=unitcap,
                 low_scale_brute=scalechecks,sharp_repeated=sharp,actual_connected=literal))
