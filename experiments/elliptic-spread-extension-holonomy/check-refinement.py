from itertools import combinations,product
from fractions import Fraction as F
from collections import defaultdict
from extension import Q,B,candidates

# Use exactly the same Pauli convention as the construction.
def split(v,n):return v&((1<<n)-1),v>>n
def phase(v,n):
 a,b=split(v,n);return (a&b).bit_count()%4
def pm(v,w,n):
 a,b=split(v,n);c,d=split(w,n)
 return (phase(v,n)+phase(w,n)-phase(v^w,n)+2*((b&c).bit_count()%2))%4
def rot(z,k):
 a,b=z;return [(a,b),(-b,a),(-a,-b),(b,-a)][k%4]
def smul(A,C,n):
 R=defaultdict(lambda:(F(0),F(0)))
 for v,(a,b) in A.items():
  for w,(c,d) in C.items():
   z=rot((a*c-b*d,a*d+b*c),pm(v,w,n));u,t=R[v^w]
   R[v^w]=(u+z[0],t+z[1])
 return {v:z for v,z in R.items() if z!=(0,0)}
def scale(A,k):return {v:(a*k,b*k) for v,(a,b) in A.items() if k!=0}
def basis(S):
 span={0};gs=[]
 for v in sorted(S):
  if v not in span:span|={v^w for w in span};gs.append(v)
 assert span==S
 return gs
def character(U,bits):
 gs=basis(U);C={0:1}
 for g,b in zip(gs,bits):C|={v^g:e*b for v,e in C.items()}
 return C
def PauliEigen(U,bits,n):
 A={0:(F(1),F(0))}
 for g,e in zip(basis(U),bits):A=smul(A,{0:(F(1),F(0)),g:(F(e),F(0))},n)
 return scale(A,F(1,len(U)))
def Wspace(U,V,n):
 return {v for v in range(1<<(2*n)) if all(not B(v,u,n) for u in U|V)}
def pauli_sign(E,t,n):
 # exact P_t E = sign E computed from actual Pauli product
 s=smul({t:(F(1),F(0))},E,n)
 c=s.get(0,(0,0))[0]/E[0][0]
 assert c in (-1,1) and s==scale(E,c)
 return int(c)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def transport(U,W0,W,E,n):
 # Returns map of W labels to (fixed-axis index, actual sign).
 A=sorted(W0-{0});D={}
 for w in sorted(W-{0}):
  i=next(i for i,a in enumerate(A) if a^w in U)
  t=A[i]^w
  assert B(A[i],t,n)==0 and pm(A[i],t,n)%2==0
  sign=(-1)**(pm(A[i],t,n)//2)*pauli_sign(E,t,n)
  # Actual operator equality on this Kramers outcome, including sign.
  assert smul(E,{w:(F(1),F(0))},n)==scale(smul(E,{A[i]:(F(1),F(0))},n),sign)
  D[w]=(i,sign)
 return D
def rankone(E,W0,r,n):
 A={0:(F(1),F(0))}
 for w,x in zip(sorted(W0-{0}),r):
  if x:A[w]=(x,F(0))
 return scale(smul(E,A,n),F(1,2))
def row(r,T,W):return tuple(r[T[w][0]]*T[w][1] for w in sorted(W-{0}))
def collinear(rows):
 r=rows[0]
 return all(all(s[i]*r[j]==s[j]*r[i] for i,j in combinations(range(3),2)) for s in rows)
def actual_geometry(Us,n,trace_test):
 d=1<<(n-1);N=len(Us)
 assert N==2*d+1
 # Literal 3-perpendicular incidence, not an average.
 for w in range(1,1<<(2*n)):
  if Q(w,n):assert sum(all(B(w,u,n)==0 for u in U) for U in Us)==3
 W={(i,j):Wspace(Us[i],Us[j],n) for i,j in combinations(range(N),2)}
 W|={(j,i):s for (i,j),s in list(W.items())}
 Ws=[W[i,(i+1)%N] for i in range(N)]
 eps=list(product((-1,1),repeat=n-1))
 E=[[PauliEigen(U,e,n) for e in eps] for U in Us]
 CH=[[character(U,e) for e in eps] for U in Us]
 maps={};ts={}
 for (i,j),S in W.items():
  assert len(S)==4 and all(Q(w,n)==1 for w in S-{0})
  maps[i,j]=[transport(Us[i],Ws[i],S,e,n) for e in E[i]]
  A=sorted(Ws[i]-{0});T0={a:next(w^a for w in S-{0} if w^a in Us[i]) for a in A}
  ts[i,j]=tuple(T0[a] for a in A)
  for e0,e1 in combinations(range(d),2):
   for w in S-{0}:
    ix,sg=maps[i,j][e0][w];ix1,sg1=maps[i,j][e1][w]
    assert ix==ix1 and sg*sg1==CH[i][e0][ts[i,j][ix]]*CH[i][e1][ts[i,j][ix]]
 # Explicit rational Bloch vectors, all unit, including all support classes.
 vals=[(F(1),F(0),F(0)),(F(3,5),F(4,5),F(0)),(F(1,3),F(2,3),F(2,3)),
       (F(0),F(-3,5),F(4,5)),(F(-2,3),F(1,3),F(2,3))]
 assert all(dot(r,r)==1 for r in vals)
 ct=rankct=0
 if trace_test:
  rows=[[vals[(i+u)%len(vals)] for u in range(d)] for i in range(N)]
  Proj=[[(rankone(E[i][u],Ws[i],rows[i][u],n),rankone(E[i][u],Ws[i],tuple(-x for x in rows[i][u]),n)) for u in range(d)] for i in range(N)]
  for i in range(N):
   for Pp,Pm in Proj[i]:
    assert Pp[0]==(F(1,2*d),0) and Pm[0]==(F(1,2*d),0)
    assert smul(Pp,Pp,n)==Pp and smul(Pm,Pm,n)==Pm and not smul(Pp,Pm,n)
  for i,j in combinations(range(N),2):
   S=W[i,j]
   for u,v in product(range(d),repeat=2):
    a=row(rows[i][u],maps[i,j][u],S);b=row(rows[j][v],maps[j,i][v],S)
    for e,f in product(range(2),repeat=2):
     tr=smul(Proj[i][u][e],Proj[j][v][f],n).get(0,(0,0))
     assert tr==(F(1+(-1)**(e+f)*dot(a,b),4*d*d),0)
     ct+=1
 # Force rank one towards one neighbor with support 2 or3 and then check every other
 # neighbor by exact rational rows and exact characters.
 for i in range(N):
  for j in range(N):
   if i==j:continue
   for supp in [(0,1),(0,2),(1,2),(0,1,2)]:
    r0=[F(0)]*3
    for k,a in enumerate(supp):r0[a]=((F(3,5),F(4,5)) if len(supp)==2 else (F(1,3),F(2,3),F(2,3)))[k]
    local=[]
    for u in range(d):
     r=[F(0)]*3
     for w,(ix,sg) in maps[i,j][u].items():r[ix]=sg*r0[ix]
     local.append(r)
    neighbors=[]
    for k in range(N):
     if k==i:continue
     actual=collinear([row(local[u],maps[i,k][u],W[i,k]) for u in range(d)])
     ref=all((ts[i,j][a]^ts[i,j][b])==(ts[i,k][a]^ts[i,k][b]) for a,b in combinations(supp,2))
     assert actual==ref
     if actual:neighbors.append(k)
     rankct+=1
    assert j in neighbors and len(neighbors)<=2
 print(f'n={n}: {N} actual members, {len(eps)} outcomes; {ct} rank-one overlap checks, {rankct} rank-one neighbor checks',flush=True)

W0=[[0,2,4,6],[0,16,32,48],[0,19,46,61],[0,20,34,54],[0,23,44,59],[0,26,47,53],[0,27,39,60],[0,30,45,51],[0,31,37,58]]
actual_geometry([set(A) for A in W0],3,True)
# Construct actual Desarguesian spread in binary ranks 3 and 4 with finite field slope intersections.
for n,poly in [(3,0b1011),(4,0b10011)]:
 D=1<<n
 def mul(x,y):
  a=0
  while y:
   if y&1:a^=x
   y>>=1;x<<=1
   if x>>n:x^=poly
  return a
 def tr(x):
  a=0
  for _ in range(n):a^=x;x=mul(x,x)
  assert a in (0,1);return a
 def coord(x,y):return x|(sum(tr(mul(1<<i,y))<<i for i in range(n))<<n)
 Ls=[{coord(x,mul(x,c)) for x in range(D)} for c in range(D)]+[{coord(0,y) for y in range(D)}]
 actual_geometry([{v for v in L if not Q(v,n)} for L in Ls],n,n==3)
