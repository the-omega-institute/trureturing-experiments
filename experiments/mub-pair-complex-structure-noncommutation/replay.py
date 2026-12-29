import sympy as s
from itertools import product
I=s.I
w=(-1+s.sqrt(3)*I)/2
def N(x): return s.expand_complex(s.expand(x)).simplify()
def wp(j): return [s.Integer(1),w,s.conjugate(w)][j%3]
def rank_for(e):
    e=s.Matrix(e)
    cols=[]
    for z0,z1 in [(1,0),(I,0),(0,1),(0,I)]:
        z2=-z0-z1
        H=s.Matrix([[0,z0,s.conjugate(z2)],[s.conjugate(z0),0,z1],[z2,s.conjugate(z1),0]])
        v=H*e
        # H e proportional to e; Hermitian then eigenvalue is automatically real.
        q=e.cross(v)
        cols.append(s.Matrix([N(s.re(x)) for x in q]+[N(s.im(x)) for x in q]))
    return s.Matrix.hstack(*cols).rank()
for sigma,b in product([-1,1],range(3)):
    e=[wp(sigma*i*i+b*i) for i in range(3)]
    assert rank_for(e)==2
for zero,b in product(range(3),repeat=2):
    e=[0]*3;e[(zero+1)%3]=1;e[(zero+2)%3]=-wp(b)
    assert rank_for(e)==2
generic=0
for a,b,c in product(range(3),repeat=3):
    if a==b==c==0:continue
    e=[a+I,b+2*I,c+3*I]
    assert rank_for(e)>=3;generic+=1
for b in range(3):
    assert rank_for([1,wp(b),0])>=3
    assert rank_for([1,2*wp(b),0])>=3
for i in range(3):
    e=[0]*3;e[i]=1
    assert rank_for(e)==4
# Exact tracefree reflection projectors, E=(1,-1,0)/sqrt2.
E=s.Matrix([1,-1,0])/s.sqrt(2)
A=s.Matrix([0,0,1]); B=s.Matrix([1,1,1])/s.sqrt(3)
cen=lambda v:v*v.H-s.eye(3)/3
S,X,Y=map(cen,[E,A,B]); dot=lambda a,b:N(s.trace(a*b))
assert dot(X,Y)==0
assert dot(X,X)==dot(Y,Y)==dot(S,S)==s.Rational(2,3)
assert dot(S,X)==dot(S,Y)==-s.Rational(1,3)
assert dot(S+(X+Y)/2,S+(X+Y)/2)==s.Rational(1,3)
# Exact complex tetrahedral line gauge and literal spin rotation.
V=[s.Matrix([1,0])]+[s.Matrix([1/s.sqrt(3),s.sqrt(2)/s.sqrt(3)*wp(j)]) for j in range(3)]
for i in range(4):
    assert N((V[i].H*V[i])[0])==1
    for j in range(i):
        z=N((V[i].H*V[j])[0])
        assert N(z*s.conjugate(z))==s.Rational(1,3)
        assert (s.re(z)==0) if j else (s.im(z)==0)
# Diagonalization of bilinear restriction, using formal cos(theta)=a, sin(theta)=b.
a,b=s.symbols('a b',real=True)
R=s.diag(1,-1,-1)
n=s.Matrix([a,b,0])
P=s.Matrix.hstack(s.Matrix([-b,a,0]),s.Matrix([0,0,1]))
K=P.T*R*P
assert s.expand(K[0,0])==b*b-a*a and K[1,1]==-1 and K[0,1]==K[1,0]==0
assert (1-s.Rational(1,2))/(1+3*s.Rational(1,2))==s.Rational(1,5)
print('PASS 6 chirps, 9 reflections,',generic,'generic full-support, 9 one/two-zero exclusions, exact reflection Gram and tetrahedron, restricted bilinear.')
