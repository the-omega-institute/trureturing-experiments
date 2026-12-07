"""Independent normalized-coordinate rational feasibility and explicit boundaries."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,importlib.util,itertools,json,random
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('affine',B/'affine-weight-certificate.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
checks=0;cases=0;least_cases=0

def expect(ok):
 global checks
 checks+=1
 assert ok

def normalized(M,v,H,r,P):
    # Normalize w at the smallest v-coordinate to one. Thus w=1+t(v-m).
    # This solver uses rational division and carries the strict positivity
    # boundary explicitly, independently of the endpoint-generator solver.
    n=len(v);m=min(v);spread=max(v)-m
    if any(2*r*r<h for h in H):return False
    if spread==0:return all((2*r*r-H[i])**2>=2*P*P*sum(M[i]) for i in range(n))
    lower=F(-1,spread);lower_open=True;upper=None
    for i in range(n):
        theta=(2*r*r-H[i])**2/(2*F(P*P))
        const=theta-sum(M[i]);slope=theta*(v[i]-m)-sum(M[i][j]*(v[j]-m) for j in range(n))
        if slope==0:
            if const<0:return False
        elif slope>0:
            t=-const/slope
            if t>lower:lower,lower_open=t,False
        else:
            t=-const/slope
            upper=t if upper is None else min(upper,t)
    return upper is None or lower<upper or (lower==upper and not lower_open)

def one(M,v,H,r,P):
 global cases
 cases+=1
 n=len(v);b=list(map(sum,M));c=[sum(M[i][j]*v[j] for j in range(n)) for i in range(n)]
 got=a.interval(v,b,c,H,r,P);expected=normalized(M,v,H,r,P)
 expect(got['admitted']==expected)
 if not got['admitted'] and got['reason']=='separated bounds':
    Al,Bl=map(F,got['lower_coefficients']);Au,Bu=map(F,got['upper_coefficients'])
    expect(Al>0 and Au<0 and (-Au)*Bl+Al*Bu==F(got['negative_elimination'])<0)
    for row,A,Bc in [(got['lower_row'],Al,Bl),(got['upper_row'],Au,Bu)]:
        m,mx=min(v),max(v);d=2*r*r-H[row]
        expect(A==d*d*(v[row]-m)-2*P*P*(c[row]-m*b[row]))
        expect(Bc==d*d*(mx-v[row])-2*P*P*(mx*b[row]-c[row]))
 if got['admitted']:
    out=a.witness(v,b,c,H,r,got['ratio'],P);w=out['weights'];act=out['action']
    expect(min(w)>0)
    expect(act==[sum(M[i][j]*w[j] for j in range(n)) for i in range(n)])
    expect(all((2*r*r-H[i])**2*w[i]>=2*P*P*act[i] for i in range(n)))
 return got

# Weak singleton boundary, requiring both signs of the affine coefficients.
for L,ratio in [([[9,-6],[-6,4]],F(3,2)),([[4,-6],[-6,9]],F(2,3)),([[16,-4],[-4,1]],F(4))]:
 M=[[32*(i==j)-L[i][j] for j in range(2)] for i in range(2)]
 v=[1,3];b=list(map(sum,M));c=[sum(M[i][j]*v[j] for j in range(2)) for i in range(2)]
 got=one(M,v,[0,0],F(2),1)
 expect(got['admitted'] and got['ratio']==ratio and F(got['lower'])==F(got['upper']))
 expect(any(32<b[i] for i in range(2)))
 expect(any(32*v[i]<c[i] for i in range(2)))
# A global positive witness can lie outside the affine span.
M=[[28,2,1],[2,28,1],[1,1,31]];w=[1,1,2]
expect([sum(M[i][j]*w[j] for j in range(3)) for i in range(3)]==[32*z for z in w])
expect(not one(M,[1,2,3],[0]*3,F(2),1)['admitted'])
# Zero, constant, sign, zero-residual and disconnected boundaries.
for M,v,H,r in [([[0]],[1],[0],F(0)),([[0]],[1],[1],F(0)),([[2,0],[0,2]],[2,2],[0,0],F(1)),([[0,0],[0,0]],[1,3],[2,2],F(1))]:one(M,v,H,r,1)

rng=random.Random(286)
for n in range(1,9):
 for trial in range(70):
    M=[[0]*n for _ in range(n)]
    for i in range(n):
     for j in range(i,n):M[i][j]=M[j][i]=rng.randrange(13)
    v=[rng.randrange(1,10) for _ in range(n)];H=[rng.randrange(13) for _ in range(n)];P=rng.randrange(1,5)
    for numerator in range(0,21):one(M,v,H,F(numerator,3),P)
    upper=20
    b=list(map(sum,M));c=[sum(M[i][j]*v[j] for j in range(n)) for i in range(n)]
    k,_,_=a.least(v,b,c,H,upper,P)
    independent=next(r for r in range(upper+1) if normalized(M,v,H,F(r),P))
    expect(k==independent);least_cases+=1
    expect(all(not normalized(M,v,H,F(r),P) for r in range(k)))
report=dict(status='pass',rational_radius_cases=cases,integer_leastness_cases=least_cases,exact_assertions=checks,
 independent_coordinate='w=1+t(v-min(v)); strict t>-1/(max(v)-min(v))',
 singleton_boundaries_retained=True,signed_affine_coefficients_required=True,
 full_all_weight_equivalence_refuted=True,Lean_verified=False,
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 producer_sha256=hashlib.sha256((B/'affine-weight-certificate.py').read_bytes()).hexdigest())
(B/'affine-weight-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
