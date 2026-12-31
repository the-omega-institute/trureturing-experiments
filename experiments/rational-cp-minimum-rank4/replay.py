# Exact rank-four irrational CP counterexample, standard library only
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd
from functools import reduce
from hashlib import sha256

def K(a=0,b=0): return (F(a),F(b))
Z=K(); I=K(1); T=K(0,1)
def add(a,b): return K(a[0]+b[0],a[1]+b[1])
def neg(a): return K(-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def mul(a,b): return K(a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sig(a): return K(a[0],-a[1])
def sign(a):
    x,y=a
    if x>=0 and y>=0: return int(x>0 or y>0)
    if x<=0 and y<=0: return -int(x<0 or y<0)
    d=x*x-2*y*y
    assert d!=0
    return (1 if d>0 else -1)*(1 if x>0 else -1)
def ks(a): return reduce(add,a,Z)
def q(x):
    return sub(sub(mul(x[1],x[2]),mul(x[0],x[3])),
               mul(K(0,2),add(mul(x[0],x[2]),mul(x[1],x[3]))))
def polar(x,y): return sub(sub(q([add(a,b) for a,b in zip(x,y)]),q(x)),q(y))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def det(M):
    n=len(M)
    if n==1:return M[0][0]
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(n))
def primitive(a):
    d=reduce(gcd,map(abs,a))
    assert d>0
    return tuple(x//d for x in a)
P=[(K(0,-5),K(-6)),(K(0,-4),K(-5)),(K(0,-3),K(-3)),
   (K(0,-2),K(-2)),(K(0,-1),K(-1)),(K(1),K(-7,5)),
   (K(2),K(-1,1)),(K(3),K(1,1)),(K(4),K(7,5))]
B=[[add(I,mul(T,v)),sub(v,T),mul(u,sub(I,mul(T,v))),mul(u,add(T,v))]
   for u,v in P]
W=[K(-12893815880418192,9709218307944480),
   K(57818102345615556,-40631102024500440),
   K(-255731957963887006,181073630199674760),
   K(1320431826109365880,-933411621706117040),
   K(879353637095068354,-621570589924001280),
   K(6594707084132511,-4411208042089400),
   K(-995661157826959519,704298274803721400),
   K(-1639189429560161879,1159331918435786880),
   K(694154648842665503,-490589087867550920)]
G=[[229176601412763096,162902555177092020,-22124349865887816,226891401839021964],
   [162902555177092020,132356220398013888,226891401839021964,22124349865887816],
   [-22124349865887816,226891401839021964,6788668204588765524,-3908247336339839460],
   [226891401839021964,22124349865887816,-3908247336339839460,2465542101576788556]]
assert all(sign(w)>0 for w in W)
assert all(q(b)==Z and polar(b,[sig(x) for x in b])==Z and
           sign(q([sig(x) for x in b]))>0 for b in B)
assert all(sign(polar(a,b))>0 for a,b in combinations(B,2))
for i,j in permutations(range(4),2):
    assert ks(mul(w,mul(b[i],b[j])) for w,b in zip(W,B))==K(G[i][j])
for i in range(4):
    assert ks(mul(w,mul(b[i],b[i])) for w,b in zip(W,B))==K(G[i][i])
assert all(det([r[:k] for r in G[:k]])>0 for k in range(1,5))
assert det(G)==188607041537920068801896044864257894269635216567193634340869740495616
assert -G[0][3]+G[1][2]==0 and G[0][2]+G[1][3]==0

# Rational thickening: p=5 Re_coeff + 7 sqrt2_coeff and q=2 Re_coeff + 3 sqrt2_coeff.
# Both scalings are positive; 7/5 < sqrt2 < 3/2. Each pair spans its actual b,b^sigma plane.
Y=[tuple(int(5*a+7*b) for a,b in x) for x in B]+[tuple(int(2*a+3*b) for a,b in x) for x in B]
assert 49<50 and 8<9
assert all(dot((5,-7,0,0),y)>0 for y in Y)
assert any(det(list(rows))!=0 for rows in combinations(Y,4))
for i in range(9):
    assert any(Y[i][k]*Y[i+9][j]-Y[i][j]*Y[i+9][k]!=0 for k,j in combinations(range(4),2))
for i,j in combinations(range(18),2):
    if i%9!=j%9: assert sign(polar(list(map(K,Y[i])),list(map(K,Y[j]))))>0

# All facet normals: every dual extreme ray has 3 independent active generators.
# Enumerate their 3x4 integer cofactor normals, orient to be nonnegative on every generator.
R=set()
for rows in combinations(Y,3):
    n=tuple((-1)**i*det([r[:i]+r[i+1:] for r in rows]) for i in range(4))
    if not any(n):continue
    ds=[dot(n,y) for y in Y]
    if min(ds)>=0:R.add(primitive(n))
    elif max(ds)<=0:R.add(primitive(tuple(-x for x in n)))
R=sorted(R)
assert R==[tuple(r) for r in [[-97657,-19328,15316,55626],[-36526,-61020,35371,67995],[-15372,-6744,-77,6476],[-878,-596,-195,268],[-406,-3284,1491,2629],[-278,-500,-195,28],[-17,-16,-13,6],[-4,-6,-4,1],[1,1,-1,1],[10,-21,-8,-7],[17,-7,1,11],[18,-105,-40,-23],[40,-10,-1,17],[45,-168,-37,-26],[85,10,-19,-2],[139,257,-247,279],[498,-294,29,143],[568,-1044,-248,-281],[584,-398,61,223],[680,-20,-132,-81],[750,-150,-91,-13],[1164,-932,93,263],[1332,-1176,149,363],[1625,-625,-357,-451],[3930,-3336,-1058,-1857],[4298,-4278,452,951],[5120,-6540,-226,-667],[5250,-5230,452,951],[8344,-10579,1961,3589],[23860,-22038,-6016,-10871],[56367,-162972,44623,68777],[197230,-316100,29266,33787]]]
assert any(det(list(rows))!=0 for rows in combinations(R,4))
assert all(dot(r,y)>=0 for r in R for y in Y)
A=[[sum(r[i]*G[i][j]*s[j] for i in range(4) for j in range(4)) for s in R] for r in R]
C=[[ks(mul(K(r[k]),b[k]) for k in range(4)) for b in B] for r in R]
assert all(sign(c)>=0 for row in C for c in row)
for i in range(len(R)):
    for j in range(len(R)):
        assert ks(mul(w,mul(C[i][k],C[j][k])) for k,w in enumerate(W))==K(A[i][j])
        assert A[i][j]>0
assert all(A[i][i]>0 for i in range(len(R)))
assert any(det([[A[i][j] for j in ix] for i in ix])>0 for ix in combinations(range(len(R)),4))
print('P rays (18):',Y)
print('R facet normals',len(R),':',R)
print('G determinant',det(G))
print('positive weights, actual Q zero and conjugates: PASS')
print('144 cross-thickening positive pair products: PASS')
print('literal A order',len(R),'rank 4; all',len(R)**2,'factor identities: PASS')
print('A zero entries:',sum(x==0 for row in A for x in row))
print('A SHA256:',sha256(('\n'.join(','.join(map(str,row)) for row in A)+'\n').encode()).hexdigest())

def inv(a):
    d=a[0]*a[0]-2*a[1]*a[1]
    assert d
    return K(a[0]/d,-a[1]/d)
def kdet(M):
    M=[list(r) for r in M]; d=I
    for j in range(len(M)):
        p=next((i for i in range(j,len(M)) if M[i][j]!=Z),None)
        if p is None:return Z
        if p!=j:M[j],M[p]=M[p],M[j];d=neg(d)
        z=M[j][j];d=mul(d,z);w=inv(z)
        for i in range(j+1,len(M)):
            f=mul(M[i][j],w)
            M[i]=[sub(x,mul(f,y)) for x,y in zip(M[i],M[j])]
    return d
pairidx=list(combinations(range(4),2))+[(i,i) for i in range(4)]
mat=[[mul(b[i],b[j]) for b in B] for i,j in pairidx]
for omit in range(10):
    d=kdet([r for i,r in enumerate(mat) if i!=omit])
    if d!=Z:
        print('tensor rank9 minor omit pair',pairidx[omit],'det',d);break
else:raise AssertionError
assert sign(sig(W[0]))<0
assert d==K(-10889138644992,-8502955223040) and pairidx[omit]==(0,2)
print('all 9 exposed atom directions necessary; first weight has negative conjugate')
