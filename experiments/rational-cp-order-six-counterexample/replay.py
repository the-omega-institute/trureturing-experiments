from fractions import Fraction as F
from itertools import combinations
T=(0,1);Z=(0,0);O=(1,0)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def sub(x,y):return add(x,neg(y))
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def div(x,y):
 d=y[0]*y[0]-2*y[1]*y[1];assert d
 z=mul(x,(y[0],-y[1]));return F(z[0],d),F(z[1],d)
def pos(x):
 a,b=x
 if a>=0 and b>=0:return a>0 or b>0
 if a<=0 and b<=0:return False
 return a*a>2*b*b if a>0 else 2*b*b>a*a
def summ(xs):
 z=Z
 for x in xs:z=add(z,x)
 return z
def dot(x,y):return summ(mul(a,b)for a,b in zip(x,y))
def det(A):
 n=len(A)
 if n==0:return O
 A=[list(row)for row in A];d=O
 for i in range(n):
  k=next((k for k in range(i,n)if A[k][i]!=Z),None)
  if k is None:return Z
  if k!=i:A[k],A[i]=A[i],A[k];d=neg(d)
  v=A[i][i];d=mul(d,v)
  for j in range(i+1,n):
   q=div(A[j][i],v)
   for l in range(i+1,n):A[j][l]=sub(A[j][l],mul(q,A[i][l]))
  # below pivot ignored
 return d
def rref(A,nvars):
 A=[list(row)for row in A];p=[];r=0
 for i in range(nvars):
  k=next((k for k in range(r,len(A))if A[k][i]!=Z),None)
  if k is None:continue
  A[k],A[r]=A[r],A[k];v=A[r][i];A[r]=[div(x,v)for x in A[r]]
  for j in range(len(A)):
   if j!=r and A[j][i]!=Z:
    q=A[j][i];A[j]=[sub(a,mul(q,b))for a,b in zip(A[j],A[r])]
  p.append(i);r+=1
  if r==len(A):break
 return A,p
W=[((1,0),Z),((-3,1),(-1,-1)),((3,-1),(2,1)),(Z,(-162,-49)),((-94,-87),(-59,113)),((4,2),(2,-3))]
S=[]
for i in range(6):
 row=[]
 for j in range(6):
  x=add(mul(W[i][0],W[j][0]),mul(T,mul(W[i][1],W[j][1])))
  if abs(i-j)==3:x=Z
  elif abs(i-j)>3:x=neg(x)
  row.append(x)
 S.append(row)
subs=[I for r in range(1,7)for I in combinations(range(6),r)]
DD={I:det([[S[i][j]for j in I]for i in I])for I in subs}
def psd(I):return all(not pos(neg(DD[J]))for J in subs if set(J)<=set(I))
maxpsd=[I for I in subs if psd(I) and not any(set(I)<set(J)and psd(J)for J in subs)]
print("maxpsd",maxpsd)
assert not [I for I in subs if psd(I)and DD[I]==Z and not any(set(I)<={j%6,(j+1)%6,(j+2)%6,(j+3)%6}for j in range(6))]
cnts={}
for I in subs:
 n=len(I);B=[[S[i][j]for j in I]+[neg(O),Z]for i in I]+[[O]*n+[Z,O]]
 R,p=rref(B,n+1)
 if any(all(x==Z for x in row[:-1])and row[-1]!=Z for row in R):
  cnts["inconsistent"]=cnts.get("inconsistent",0)+1;continue
 assert n in p and all(R[p.index(n)][j]==Z for j in range(n))
 l=R[p.index(n)][-1]
 if not pos(neg(l)):
  cnts["lambda>=0"]=cnts.get("lambda>=0",0)+1;continue
 # negative stationary: any pivot coordinate fixed <=0 certifies not interior.
 bad=[j for j in p if j<n and all(R[p.index(j)][k]==Z for k in range(n+1)if k not in p)and not pos(R[p.index(j)][-1])]
 print("negative stationary",I,"bad",bad,"rank",len(p),"lambda",l)
 assert bad
 cnts["negative/no interior"]=cnts.get("negative/no interior",0)+1
print("copositive stationary counts",cnts)

# Actual minimal zero rays, normalized CP weights, and literal integer matrix.
def lift(i):
 q,j=divmod(i,6)
 return tuple(neg(x)for x in W[j])if q%2 else W[j]
def wedge(x,y):return sub(mul(x[0],y[1]),mul(x[1],y[0]))
V=[];VT=[]
for j in range(6):
 I=[j-1,j,j+1];w=[lift(i)for i in I]
 c=[wedge(w[1],w[2]),wedge(w[2],w[0]),wedge(w[0],w[1])]
 if pos(neg(c[0])):c=list(map(neg,c))
 assert all(map(pos,c))
 v=[Z]*6;vt=[Z]*6
 for k,i in enumerate(I):
  v[i%6]=c[k]; vt[i%6]=neg(c[k])if (i//6)%2 else c[k]
 V.append(v);VT.append(vt)
 assert all(dot(vt,[W[i][k]for i in range(6)])==Z for k in range(2))
 assert dot(v,[dot(row,v)for row in S])==Z
def outer(v,w):return [[mul(x,y)for y in w]for x in v]
def op(a,b):return [[add(x,y)for x,y in zip(ar,br)]for ar,br in zip(a,b)]
def basis(V,tw=False):
 B=[outer(v,v)for v in V]
 for j in range(6):
  w=V[(j+1)%6]
  if tw and j==5:w=list(map(neg,w))
  B.append(op(outer(V[j],w),outer(w,V[j])))
 return B
B=basis(V);BT=basis(VT,True)
C=[[ (b[i][j][1],0)for b in B]+[(b[i][j][0],0)for b in B]+[Z]for i in range(6)for j in range(i,6)]
R,p=rref(C,24);free=[i for i in range(24)if i not in p]
assert len(p)==19 and free==[19,20,21,22,23]
x=[Z]*24
for j,a in zip(free,[1438211,-72,44,-93,323578]):x[j]=(a,0)
for i,j in enumerate(p):x[j]=neg(dot(R[i][:24],x))
assert all(dot(row[:24],x)==Z for row in C)
assert all(y[1]==0 for y in x)
v=[(x[j][0],x[j+12][0])for j in range(12)]
n=[(-4,17),(2,1),(388,-15),(23754,18700),(23754,18700),(-118,226)]
assert all(map(pos,n))
ad=[mul(v[j],mul(n[j],n[j]))for j in range(6)]
ed=[mul(v[j+6],mul(n[j],n[(j+1)%6]))for j in range(6)]
res=[sub(sub(ad[j],ed[j]),ed[(j-1)%6])for j in range(6)]
assert all(map(pos,ed+res))
def combine(B):return [[summ(mul(v[k],B[k][i][j])for k in range(12))for j in range(6)]for i in range(6)]
A=combine(B);M=combine(BT)
scale=3268217715946164613669170
Ai=[[mul((scale,0),z)for z in row]for row in A]
assert all(z[1]==0 and z[0].denominator==1 and z[0]>0 for row in Ai for z in row)
Aint=[[int(z[0])for z in row]for row in Ai]
literal=[[58723439868925152971119740161952200,8623272182898205784237964153843850,6858702165300054584260149093395650,14853038427641765991403101097165,623757372261679962140383310746390,28015730702182153953095581547692065],[8623272182898205784237964153843850,84965887371429449449610104574521932,81441933472366320208485730593328138,321186309457115495503895515041163,12742672599286616905724618764252,58958736096263341695972763818355],[6858702165300054584260149093395650,81441933472366320208485730593328138,81280606135262430736311304061464080,364174925651759906593315353904746,39717731430337377124275131278946,338459027907516435817017644876142],[14853038427641765991403101097165,321186309457115495503895515041163,364174925651759906593315353904746,2436680846526401148475626910854,2358239927406459091484099181767,63357455503926877383939109257136],[623757372261679962140383310746390,12742672599286616905724618764252,39717731430337377124275131278946,2358239927406459091484099181767,21324665276546699626242455059260,762729084403704620881338302735617],[28015730702182153953095581547692065,58958736096263341695972763818355,338459027907516435817017644876142,63357455503926877383939109257136,762729084403704620881338302735617,28263295867563399892764313188015178]]
assert Aint==literal
assert det(Ai)!=Z
assert summ(mul(S[i][j],Ai[i][j])for i in range(6)for j in range(6))==Z
for j in range(6):
 g=[div(z,n[j])for z in V[j]]
 h=[div(z,n[(j+1)%6])for z in V[(j+1)%6]]
 q=[add(a,b)for a,b in zip(g,h)]
 assert dot(q,[dot(row,q)for row in S])==Z
 assert all(dot(row,q)==Z or pos(dot(row,q))for row in S)
 assert len([z for z in q if z!=Z])==4
# Check rank4 twist and exact irrational opposite entry.
for i in range(6):
 for k in range(2):assert dot(M[i],[W[j][k]for j in range(6)])==Z
 for j in range(6):
  if abs(i-j)!=3:
   assert M[i][j]==(neg(A[i][j])if abs(i-j)>3 else A[i][j])
assert any(det([[M[i][j]for j in I]for i in I])!=Z for I in combinations(range(6),4))
M03=mul((scale,0),M[0][3])
assert M03[1]!=0
print("integer A",Aint)
print("M03 exact =",M03)
print("rank A=6, rank M=4, rational CP impossible; 63 simplex supports, 63 principal minors, 12 strictly positive cone weights, all six mixed arc orientations")
