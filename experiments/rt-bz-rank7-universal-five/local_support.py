from fractions import Fraction as F
from itertools import product
M=101
# dual number polynomial derivative vector mod 101
class D:
    def __init__(self,v,ds=None): self.v=v%M; self.ds=tuple(ds or [0]*15)
    def __add__(self,o):
        if not isinstance(o,D):o=D(o)
        return D(self.v+o.v,[(a+b)%M for a,b in zip(self.ds,o.ds)])
    __radd__=__add__
    def __neg__(self):return D(-self.v,[(-a)%M for a in self.ds])
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return D(o)+(-self)
    def __mul__(self,o):
        if not isinstance(o,D):o=D(o)
        return D(self.v*o.v,[(self.v*b+o.v*a)%M for a,b in zip(self.ds,o.ds)])
    __rmul__=__mul__
def var(x,i): return D(x,[int(j==i) for j in range(15)])
def matmul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def evalword(w,A,B):
    I=[[1,0],[0,1]]
    for c in w: I=matmul(I,A if c=='X' else B)
    return I
def det(A,p):
    A=[[a%p for a in r] for r in A]; d=1
    for i in range(len(A)):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:return 0
        if j!=i:A[i],A[j]=A[j],A[i];d=-d
        v=A[i][i]; d=d*v%p; inv=pow(v,-1,p)
        for j in range(i+1,len(A)):
            q=A[j][i]*inv%p
            for k in range(i,len(A)):A[j][k]=(A[j][k]-q*A[i][k])%p
    return d%p
inv100=pow(100,-1,M); inv2=pow(2,-1,M)
vals=[2,-1,3,1,-2,0,0,1,2,-2,3,4,-1,3*inv100,5*inv100]
p=[var(x,i) for i,x in enumerate(vals)]
X=[[p[0],0],[0,p[1]]]; Y=[[p[2],p[3]],[p[3],p[4]]]
scalars=[(p[2*i+5],p[2*i+6]) for i in range(4)]
weights=[p[13],p[14],7*inv100,11*inv100]
w=1-sum(weights)
ws=['X','Y','XX','XY','YY','XXX','XXY','XYY','YYY','XXXX','XXXY','XXYY','XYXY','XYYY','YYYY']
J=[]
for z in ws:
    R=evalword(z,X,Y); value=w*inv2*(R[0][0]+R[1][1])
    for (x,y),q in zip(scalars,weights):
        zval=D(1)
        for c in z:zval=zval*(x if c=='X' else y)
        value=value+q*zval
    J.append(value.ds)
d=det(J,M);print('Jacobian det mod101',d);assert d==96
X=[[2,0],[0,-1]]; Y=[[3,1],[1,-2]]
ws7=['','X','Y','XX','XY','YX','YY']
R=[evalword(z,X,Y) for z in ws7]
G=[[37*sum(R[i][a][b]*R[j][a][b] for a,b in product(range(2),repeat=2)) for j in range(7)] for i in range(7)]
for (a,b),w in zip([(0,0),(1,2),(-2,3),(4,-1)],[3,5,7,11]):
    p=[1,a,b,a*a,a*b,a*b,b*b]
    G=[[G[i][j]+w*p[i]*p[j] for j in range(7)] for i in range(7)]
d=det(G,M);print('100*Gram det mod101',d);assert d==98
print('PASS')
