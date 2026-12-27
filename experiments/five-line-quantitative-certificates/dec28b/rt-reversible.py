from fractions import Fraction as F
from itertools import product

# Literal shared/private source caps and partition floor at isolated algebraic root.
def check_family(k, n, m, lo, hi, lam):
    N = sum(n)
    S = k*N
    q = [F(x,N) for x in n]
    def hs(t):
        return [t+(1-a*(1-t))/S for a in m]
    def ff(t):
        return sum(w/h for w,h in zip(q,hs(t)))
    assert lo >= max(1-F(1,a) for a in m if a) and ff(lo)>1>ff(hi)
    L,U=hs(lo),hs(hi)
    assert U[1]/L[0]<lo
    Rupper=q[0]/L[0]+q[1]/L[1]
    for i,j in product(range(3),repeat=2):
        bound=F(1) if i==j else L[j]/U[i]*(1-lam+(lam/Rupper if i<2 and j<2 else 0))
        assert bound>hi, (i,j,bound)
    print(k,n,m,ff(lo),ff(hi),Rupper,"six exact off-diagonal checks PASS")

check_family(1,[1,1,3],[0,6,3],F(8763,10000),F(8764,10000),F(1,32))
check_family(2,[2,2,3],[0,15,8],F(95416,100000),F(95417,100000),F(1,100))

# Rational exact root beyond a single reciprocal matrix.
h=[F(9,10),F(11,10),F(99,97)]
q=[F(1,3)]*3
r=[q[i]/h[i] for i in range(3)]
assert sum(r)==1
t=F(41,50)
blocks=[0,0,1]
R=[r[0]+r[1],r[2]]
M=[[h[j]/h[i]*(F(99,100)+(F(1,100)/R[blocks[i]] if blocks[i]==blocks[j] else 0)) for j in range(3)] for i in range(3)]
assert min(min(row) for row in M)>=t>min(h)/max(h)
caps=[3*(v-t) for v in h]
for j in range(3):
    assert 0<=caps[j]<=1
    assert sum(M[i][j]-t for i in range(3))==caps[j]
count=0
for a in range(41):
    for b in range(41-a):
        p=[F(a,40),F(b,40),F(40-a-b,40)]
        assert sum(p[i]/sum(M[i][j]*p[j] for j in range(3)) for i in range(3))<=1
        count+=1
assert count==861
print("rational partition witness, 861 exact gates PASS")

# Exact directed Hessian relaxation counterexample.
K=[[F(35,100),F(24,100),F(41,100)],
   [F(41,100),F(35,100),F(24,100)],
   [F(24,100),F(41,100),F(35,100)]]
assert all(sum(K[i])==1 for i in range(3))
assert all(sum(K[i][j] for i in range(3))==1 for j in range(3))
a,b,c=K[0]
real=a-(b+c)/2
mod2=real**2+F(3,4)*(b-c)**2
assert real==F(1,40) and mod2==F(223,10000)<real
assert min(3*v for row in K for v in row)==F(18,25)>F(7,10)
assert all(sum(3*K[i][j]-F(7,10) for i in range(3))==F(9,10) for j in range(3))
x=[0,22,28]
gate=sum(F(x[i],3)/sum(K[i][j]*x[j] for j in range(3)) for i in range(3))
assert gate==F(681500,678461)>1
print("directed Hessian counterexample exact PASS")

