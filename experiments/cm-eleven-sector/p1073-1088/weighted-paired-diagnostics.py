"""Exact finite diagnostics of the scalar consumer and polynomial reduction.
No subprocesses, compilers or external programs are called by this program.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,importlib.util,json,random,math
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('consumer',B/'weighted-paired-certificate.py')
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
count=0
def check(x):
    global count
    assert x
    count+=1

def mv(A,w):return [sum((x*y for x,y in zip(row,w)),F()) for row in A]
def mm(A,B):return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def majorant(R):return [[2*abs(x) for x in row] for row in mm(R,R)]
def direct(r,ns,ws,hs,p):
    if r<0:return False
    for a,w,h in zip(ns,ws,hs):
        if h/2>r*r:return False
        # Equivalent rational squared comparison, separately written after sign check.
        if F(p*p*a,2*w)>(r*r-F(h,2))**2:return False
    return True

# Exact native diagonal-weight rule improves both earlier combinations.
R=[[1,2],[2,4]];M=majorant(R);w=[3,5];ns=mv(M,w);hs=[1,0];r=F(7,3)
check(M==[[10,20],[20,40]] and ns==[130,260])
check(c.admitted(r,ns,w,hs,1))
check(not c.admitted(r,mv(M,[1,1]),[1,1],hs,1))
# Taking maximum weighted row and maximum residue separately fails.
check(not c.admitted(r,[max(F(a,b) for a,b in zip(ns,w))],[1],[max(hs)],1))
check(c.admitted(r,[44,52],[1,1],hs,1)) # Even row ceiling is sufficient here.
# Native diagonal weights can also worsen the gate: retain the unit fallback.
R=[[1,1,1],[1,0,0],[1,0,-1]];M=majorant(R);w=[2,1,2];r=F(29,20)
check(max(mv(M,[1]*3))==8)
check(max(F(a,b) for a,b in zip(mv(M,w),w))==10)
check(c.admitted(r,mv(M,[1]*3),[1]*3,[0]*3,1))
check(not c.admitted(r,mv(M,w),w,[0]*3,1))
# The sign guard cannot be replaced by squaring. Keep weak equality separately.
check(not c.admitted(F(1),[0],[1],[3],1))
check(c.admitted(F(1),[0],[1],[2],1))
check(c.admitted(F(1),[2],[1],[0],1))
# Two-step polynomial certificate with genuinely unequal row thresholds.
M=[[0,4],[4,0]];theta=[F(1),F(25)];A=[[F(x)/theta[i] for x in row] for i,row in enumerate(M)]
one=[F(1),F(1)];a1=mv(A,one);a2=mv(A,a1);z=[one[i]+a1[i] for i in range(2)]
check(a1==[4,F(4,25)] and a2==[F(16,25)]*2)
check(all(x<1 for x in a2))
check(all(x<y for x,y in zip(mv(M,z),[theta[i]*z[i] for i in range(2)])))
G=[[0,100],[4,0]];v=[125,29];gv=mv(G,v)
check([25*v[i]-gv[i] for i in range(2)]==[225,225])
# Every positive weight can fail although the original PSD matrix meets the target.
R=[[2,-1,-1],[-1,2,-1],[-1,-1,2]];M=majorant(R);r=F(9,5)
check(mm(R,R)==[[3*x for x in row] for row in R])
check(mv(M,[1]*3)==[24]*3 and 2*r**4<24)
check(F(3)<r*r) # R has eigenvalues 0,3,3; Q^2=R has norm 3.
# Equality A=I yields weak feasibility but no strict polynomial certificate.
check(mv([[1,0],[0,1]],one)==one)

rng=random.Random(278)
for _ in range(1200):
    n=rng.randrange(1,6);R=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i,n):R[i][j]=R[j][i]=rng.randrange(-4,5)
    M=majorant(R);w=[rng.randrange(1,8) for _ in range(n)];ns=mv(M,w)
    hs=[rng.randrange(0,13) for _ in range(n)];p=rng.randrange(1,6);r=F(rng.randrange(0,80),rng.randrange(1,10))
    check(c.admitted(r,ns,w,hs,p)==direct(r,ns,w,hs,p))
    # Common scaling of weights preserves every rational row ratio.
    q=rng.randrange(1,13)
    check(c.admitted(r,ns,w,hs,p)==c.admitted(r,[q*a for a in ns],[q*a for a in w],hs,p))
    # Verify the weighted quadratic-form comparison on signed rational vectors.
    x=[F(rng.randrange(-10,11),rng.randrange(1,5)) for _ in range(n)]
    R2=mm(R,R);rx=mv(R2,x)
    quad=sum(xi*yi for xi,yi in zip(x,rx))
    bound=sum(F(a,2*b)*xi*xi for a,b,xi in zip(ns,w,x))
    check(quad>=0 and quad<=bound)
    upper=1
    while not c.admitted(upper,ns,w,hs,p):upper*=2
    k=c.least(ns,w,hs,upper,p)
    check(all(not c.admitted(j,ns,w,hs,p) for j in range(k)))
    check(all(c.admitted(j,ns,w,hs,p) for j in range(k,k+3)))
    # Every admitted relative supplier enlargement remains admitted below it.
    factor=F(rng.randrange(1,11),rng.randrange(1,11))
    if factor>=1 and c.admitted(r,[factor*a for a in ns],w,[factor*h for h in hs],p):
        check(c.admitted(r,ns,w,hs,p))

for _ in range(400):
    n=rng.randrange(1,6);A=[[F(rng.randrange(0,4),20*n) for j in range(n)] for i in range(n)]
    power=[F(1)]*n;z=[F(0)]*n;m=rng.randrange(1,8)
    for j in range(m):
        z=[x+y for x,y in zip(z,power)];power=mv(A,power)
    az=mv(A,z)
    check(all(z[i]-az[i]==1-power[i] for i in range(n)))
    check(all(x<1 for x in power) and all(x>0 for x in z))
    check(all(x<y for x,y in zip(az,z)))

# Complex conjugation and the noncommuting diagonal order step receive
# separate exact diagnostics; real vectors alone do not exercise these.
import itertools
zero=(F(0),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def conj(a):return (a[0],-a[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def csum(xs):
    z=zero
    for x in xs:z=add(z,x)
    return z
def cmm(A,B):return [[csum(mul(A[i][k],B[k][j]) for k in range(len(B))) for j in range(len(B))] for i in range(len(A))]
def det(A):
    if not A:return (F(1),F(0))
    return csum(mul((F((-1)**j),F(0)),mul(A[0][j],det([[A[i][k] for k in range(len(A)) if k!=j] for i in range(1,len(A))]))) for j in range(len(A)))
for _ in range(300):
    n=rng.randrange(1,4);R=[[zero for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i,n):
            z=(F(rng.randrange(-3,4)),F(0 if i==j else rng.randrange(-3,4)))
            R[i][j]=z;R[j][i]=conj(z)
    R2=cmm(R,R)
    M=[[2*(math.isqrt(int(a*a+b*b))+(math.isqrt(int(a*a+b*b))**2<a*a+b*b)) for a,b in row] for row in R2]
    w=[rng.randrange(1,7) for _ in range(n)];ns=mv(M,w);hs=[rng.randrange(0,8) for _ in range(n)]
    upper=1
    while not c.admitted(upper,ns,w,hs,1):upper*=2
    C=[F(2*upper*upper-h,2) for h in hs]
    order=[[add((C[i] if i==j else F(0),F(0)),neg(R[i][j])) for j in range(n)] for i in range(n)]
    for size in range(1,n+1):
        for indices in itertools.combinations(range(n),size):
            z=det([[order[i][j] for j in indices] for i in indices])
            check(z[1]==0 and z[0]>=0)
    x=[(F(rng.randrange(-4,5),3),F(rng.randrange(-4,5),5)) for i in range(n)]
    quad=csum(mul(conj(x[i]),mul(R2[i][j],x[j])) for i in range(n) for j in range(n))
    bound=sum(F(a,2*b)*(z[0]**2+z[1]**2) for a,b,z in zip(ns,w,x))
    check(quad[1]==0 and 0<=quad[0]<=bound)

report=dict(status='pass',exact_assertions=count,consumer_sha256=hashlib.sha256((B/'weighted-paired-certificate.py').read_bytes()).hexdigest(),
            source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),external_executables_called=False,
            real_symmetric_finite_diagnostics=True,complex_Hermitian_finite_diagnostics=True,full_complex_analytic_proof_checked_by_Lean=False,
            native_matrices_independently_replayed=False)
(B/'weighted-paired-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
