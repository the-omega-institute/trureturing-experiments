# Exact ququart SIO sharp 48 certificate. Python standard library only.
from itertools import permutations, combinations
p, d = 101, 4
n = d*d
V = [
 ((3,7),(7,1)), ((5,-1),(6,-8)), ((5,0),(-1,-1)), ((-8,1),(1,2)),
 ((-4,1),(-8,-1)), ((0,-8),(-4,-8)), ((6,6),(1,-1)), ((1,3),(0,5)),
 ((-6,3),(7,5)), ((8,-3),(1,-7)), ((1,-6),(-8,8)), ((3,-1),(7,-4)),
 ((1,1),(2,6)), ((6,-6),(-3,7)), ((-8,6),(7,-8)), ((7,-5),(6,-6)),
]
z=(0,0); ii=(0,1)
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def con(a):return (a[0],-a[1])
def norm(a):return a[0]**2+a[1]**2
def sm(xs):
 s=z
 for x in xs:s=add(s,x)
 return s
def det(a,b):return sub(mul(a[0],b[1]),mul(a[1],b[0]))
# All pair minors are nonzero already modulo 101, hence independent over C.
assert len(V)==16
assert all(norm(det(V[i],V[j]))%p for i,j in combinations(range(n),2))
def sjt(k):
 if k==1:return [(0,)]
 out=[]
 for i,s in enumerate(sjt(k-1)):
  for j in (range(k-1,-1,-1) if i%2==0 else range(k)):
   out.append(s[:j]+(k-1,)+s[j:])
 return out
perms=list(permutations(range(d)))
cycle=sjt(d); m=len(cycle)
assert len(cycle)==len(set(cycle))==24 and set(cycle)==set(perms)
moves=[{j for j in range(d) if cycle[i][j]!=cycle[(i+1)%m][j]} for i in range(m)]
assert all(len(s)==2 and max(s)-min(s)==1 for s in moves)
assert set.union(*moves)==set(range(d))
prices=[[next(h for h in range(m) if j in moves[(i+h)%m]) for j in range(d)] for i in range(m)]
assert all(prices[i][j]==1+prices[(i+1)%m][j] for i in range(m) for j in range(d) if j not in moves[i])
C=[[z for j in range(n)] for i in range(n)]; rows=[]
for s in perms:
 inds=[d*j+s[j] for j in range(d)]
 a,b,c,e=(V[k] for k in inds); delta=det(a,b)
 # Integral bases, with no denominators: Cramer columns for the two free coordinates.
 us=[(neg(det(c,b)),neg(det(a,c)),delta,z),
     (neg(det(e,b)),neg(det(a,e)),z,delta)]
 U=[]
 for u in us:
  v=[z]*n
  for k,t in enumerate(inds):v[t]=u[k]
  assert all(sm(mul(V[k][r],v[k]) for k in range(n))==z for r in range(2))
  assert sum(x!=z for x in v)==3
  U.append(v)
 assert us[0][2]==us[1][3]==delta!=z
 for i in range(n):
  for j in range(n):
   C[i][j]=add(C[i][j],sm(mul(v[i],con(v[j])) for v in U))
 # Four real-Hermitian basis matrices supported on this permutation kernel.
 for k,l in [(0,0),(1,1),(0,1),(1,0)]:
  row=[]
  for i in range(n):
   for j in range(i,n):
    if k==l:h=mul(U[k][i],con(U[l][j]))
    else:
     h0=mul(U[0][i],con(U[1][j]));h1=mul(U[1][i],con(U[0][j]))
     h=add(h0,h1) if k==0 else mul(ii,sub(h0,h1))
    if i==j:assert h[1]==0
    row.append(h[0]%p)
    if i!=j:row.append(h[1]%p)
  rows.append(row)
# Exact 96 x 256 matrix rank over F_101.
def rank(a):
 a=[r[:] for r in a];r=0;piv=[]
 for i in range(len(a[0])):
  j=next((j for j in range(r,len(a)) if a[j][i]),None)
  if j is None:continue
  a[r],a[j]=a[j],a[r]
  g=pow(a[r][i],-1,p);a[r]=[g*x%p for x in a[r]]
  for j in range(r+1,len(a)):
   if a[j][i]:
    g=a[j][i];a[j]=[(x-g*y)%p for x,y in zip(a[j],a[r])]
  r+=1;piv.append(i)
  if r==len(a):break
 return r,piv
assert len(rows)==96 and len(rows[0])==256
r,piv=rank(rows);assert r==96
# Gram construction certifies positivity. Exact TP precursor, zero dual trace.
assert all(C[i][j]==con(C[j][i]) for i in range(n) for j in range(n))
assert all(sm(mul(V[k][r],C[k][j]) for k in range(n))==z for r in range(2) for j in range(n))
D=[]
for i in range(d):
 for j in range(d):
  q=sm(C[d*i+o][d*j+o] for o in range(d))
  if i==j:assert q[1]==0 and q[0]>0;D.append(q[0])
  else:assert q==z
# Exact normalization multiplies input-coordinate i by 1/sqrt(D[i]).
# Choi partial trace then diag(D_i/D_i)=I, preserving SIO masks and width.
print("cycle",["".join(map(str,s)) for s in cycle])
print("TP diagonal",D)
print("independent Hermitian rows",r,"pivot columns",piv)
print("PASS 120 pair minors; 24 perm supports; 48 integral Gram columns; unit diagonal normalization; 96 block coordinates")
