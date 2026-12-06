"""Exact verification of the specified-bit three-call bounds. Requires NumPy and SymPy."""
# Exact certificate verification; NumPy is used only for integer-valued complex arrays.
# Every entry constructed before conversion to SymPy is a small exact binary integer.
import sympy as s, numpy as np
from itertools import product
I=np.eye(2); X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.]); C=(I-1j*(X+Y+Z))/2
Jn=[]
for cs in [C,C.conj().T]:
    Jn.append([4*np.outer((p@cs).reshape(-1),(p@cs).reshape(-1).conj()) for p in [I,X,Y,Z]])
G=np.zeros((64,64),complex)
for a,b,c in product(range(4),repeat=3):
    if a!=b and b!=c:
        G+=np.kron(np.kron(Jn[0][a],Jn[0][b]),Jn[0][c])-np.kron(np.kron(Jn[1][a],Jn[1][b]),Jn[1][c])
assert np.all(G.real==np.rint(G.real)) and np.all(G.imag==np.rint(G.imag))
D=s.Matrix(64,64,lambda i,j:(int(G[i,j].real)+s.I*int(G[i,j].imag))/s.Integer(2304))
assert D==D.conjugate().T
E=s.eye(64); D2=D*D; D4=D2*D2
assert D*(D2-E/27)*(D2-5*E/108)==s.zeros(64)
def ptr(A,k,n):
    # Trace qubit k from n qubits, with the leftmost qubit indexed 0.
    n2=2**(n-1)
    def embed(i,b):
        low=i%(2**(n-1-k)); high=i//(2**(n-1-k))
        return high*(2**(n-k))+b*2**(n-1-k)+low
    return s.Matrix(n2,n2,lambda i,j:sum(A[embed(i,b),embed(j,b)] for b in range(2)))
Rs=[]; Ss=[]; Fs=[]
for A in [15*D2-324*D4,(-24*D2+648*D4)/5]:
    M=ptr(A,4,6); B=ptr(M,4,5)/2
    Rs.append(M-s.kronecker_product(B,s.eye(2)))
    N=ptr(B,2,4); E0=ptr(N,2,3)/2
    Ss.append(N-s.kronecker_product(E0,s.eye(2)))
    Fs.append(ptr(E0,0,2))
# Exact matrix-pair arithmetic represents A + sqrt(5) B.
def plus(a,b): return (a[0]+b[0],a[1]+b[1])
def scale(a,c): return (a[0]*c,a[1]*c)
def mul(a,b): return (a[0]*b[0]+5*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scalar(c,n): return (c[0]*s.eye(n),c[1]*s.eye(n))
R=tuple(Rs)
l=scalar((s.Rational(20,405),-s.Rational(2,405)),32)
m=scalar((0,s.Rational(1,135)),32)
u=scalar((-s.Rational(20,405),-s.Rational(1,405)),32)
v=scalar((-s.Rational(14,10935),s.Rational(4,10935)),32)
pol=mul(R,plus(R,scale(l,-1)))
pol=mul(pol,plus(R,scale(l,2)))
pol=mul(pol,plus(R,scale(m,-1)))
quad=plus(plus(mul(R,R),scale(mul(u,R),-1)),v)
pol=mul(pol,quad)
assert pol==(s.zeros(32),s.zeros(32))
S=tuple(Ss); b=scalar((s.Rational(2,81),s.Rational(11,1620)),8)
assert mul(plus(S,scale(b,-1)),plus(S,scale(b,3)))==(s.zeros(8),s.zeros(8))
assert Fs[0]==s.Rational(4,9)*s.eye(2)
assert Fs[1]==s.Rational(1,18)*s.eye(2)
# Largest roots are l and b: l>m>0, u<0, v<0, and l*l-u*l+v>0.
root5=s.sqrt(5); ls=(20-2*root5)/405; us=(-20-root5)/405; vs=(-14+4*root5)/10935
assert s.simplify(ls*ls-us*ls+vs)==(120-8*root5)/32805
lam1=(20*s.sqrt(3)-2*s.sqrt(15))/405
lam2=(40*s.sqrt(3)+11*s.sqrt(15))/1620
f0=4*s.sqrt(3)/9+s.sqrt(15)/18
t=s.simplify(f0+4*lam1+2*lam2)
assert t==(56*s.sqrt(3)+4*s.sqrt(15))/81
upper=s.Rational(19,100)+s.Rational(81,100)*(s.Rational(1,2)+t/4)
print('all exact matrix identities verified')
print('universal chosen-bit upper',s.simplify(upper),s.N(upper,16))

# Verify the two rational input-state blocks by direct history enumeration.
psi=s.zeros(8,1)
for index,value in zip([0,3,5,6],[77,11,5,-62]):
    psi[index]=value
paulis=[s.eye(2),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
clifford=(paulis[0]-s.I*sum(paulis[1:],s.zeros(2)))/2
G=[s.Matrix([[50204,-2801,-3353,47585],[-2801,-46816,-47740,-770],[-3353,-47740,-48664,-1694],[47585,-770,-1694,45276]]),s.Matrix([[-43428,-8403,3353,-47585],[-8403,53592,47740,770],[3353,47740,41888,-5082],[-47585,770,-5082,-52052]])]
assert (psi.conjugate().T*psi)[0]==9919
for flag in [0,1]:
    states=[]
    for cs in [clifford,clifford.conjugate().T]:
        us=[p*cs for p in paulis]
        out=s.zeros(8)
        for a,b,c in product(range(4),repeat=3):
            if (a!=b)!=bool(flag): continue
            probability=s.Rational(1,4)*(1 if flag==0 else s.Rational(1,3))*s.Rational(1 if b==c else 3,10)
            v=(s.kronecker_product(us[a],us[b],us[c])*psi).applyfunc(s.expand)
            out+=probability*v*v.conjugate().T/9919
        out=out.applyfunc(s.expand)
        assert s.trace(out)==1
        states.append(out)
    difference=states[0]-states[1]
    even=[0,3,5,6]
    odd=[7,4,2,1]
    expected=G[flag]/([20,60][flag]*9919)
    assert difference.extract(even,even)==expected
    assert difference.extract(odd,odd)==expected
    assert difference.extract(even,odd)==s.zeros(4)
x=s.symbols('x')
polynomials=[x**4-9131130843*x**2+1154767965120*x+446868820689984,x**4-9262766915*x**2-2517710783280*x+722956515290102016]
brackets=[[-95619866,-166849,293315,95493398],[-95694882,-9011728,8735215,95971393]]
for g,p,ls in zip(G,polynomials,brackets):
    assert g.charpoly(x).as_expr()==p
    for lo in ls:
        a=s.Rational(lo,1000); b=a+s.Rational(1,1000)
        assert p.subs(x,a)*p.subs(x,b)<0
lo=s.Rational(1,2)+(s.Rational(191573426,1000)+3*s.Rational(209413216,1000))/(400*9919)
hi=s.Rational(1,2)+(s.Rational(191573430,1000)+3*s.Rational(209413220,1000))/(400*9919)
assert lo>s.Rational(70662694,100000000)
print('certified specified-bit lower interval',lo,hi)
