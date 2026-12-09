from fractions import Fraction as F
from math import isqrt, floor
import json, random, sys, time
from pathlib import Path
from flint import arb, acb, ctx
assert sys.version_info >= (3, 12)
ctx.prec = 256
count = 0

def ck(p):
    global count
    assert p
    count += 1

def ar(q):
    if isinstance(q, F): return arb(q.numerator) / q.denominator
    return arb(q)

def fr(q): return q - floor(q)

def b(q):
    q=fr(q)
    return q*q-q+F(1,6)

def select(mid,delta):
    # Q=floor(sqrt(1/delta)), evaluated by integer inequalities.
    Q=isqrt(delta.denominator // delta.numerator)
    ck(Q>=1 and Q*Q*delta<=1 and (Q+1)*(Q+1)*delta>1)
    phase=sorted((fr(i*mid),i) for i in range(Q+1))
    choices=[]
    for k in range(Q+1):
        u,i=phase[k]
        v,j=phase[(k+1)%(Q+1)]
        wrap=1 if k==Q else 0
        gap=v+wrap-u
        q=j-i
        a=floor(j*mid)-floor(i*mid)-wrap
        # q*mid-a equals the directed circular gap.
        ck(q*mid-a==gap)
        if q<0: q,a=-q,-a
        choices.append((gap,abs(q),a))
    gap,q,a=min(choices)
    ck(q>=1 and q<=Q and gap<=F(1,Q+1))
    r=F(a,q)
    q=r.denominator
    ck(q<=Q and abs(q*mid-r.numerator)<=F(1,Q+1))
    return r,q

rng=random.Random(537901)
fixtures=[]
for dden in range(1,65):
  for mn in range(-11,12):
    delta=F(1,dden)
    mid=F(mn,7)
    fixtures.append((mid-delta/2,mid+delta/2))
for k in range(1800):
    delta=F(rng.randint(1,12),rng.randint(12,220))
    mid=F(rng.randint(-130,130),rng.randint(1,83))
    fixtures.append((mid-delta/2,mid+delta/2))
for x,z in fixtures:
    delta=z-x; mid=(x+z)/2
    r,q=select(mid,delta)
    dmax=max(abs(x-r),abs(z-r))
    # Square q*dmax <= 3 sqrt(delta)/2, no irrational comparisons.
    ck(4*q*q*dmax*dmax<=9*delta)
    HH=q*q*delta*delta
    HU=q*q*delta*(abs(x-r)+abs(z-r))
    HW=2*q*q*dmax*dmax
    ck(HH<=delta); ck(HU<=3*delta); ck(HW<=F(9,2)*delta)
    for c in (F(1),F(1,2),F(4,5)):
      for A in (F(1,2),F(3,5),F(1),F(9,2)):
        actual=(HU*(1+F(2,q)+2/c)/(c*c)+2*HW*A/(c*c)+HH*(1+1/c)/(2*A*c**3))/(16*A*A)
        uniform=delta*(F(27,8)/c**2+F(7,4)/c**3+F(1,4)/c**4)
        ck(actual<=uniform)
    for A in (F(1,2),F(3,5),F(1),F(9,2)):
      ck(HW/(8*A)<=F(9,8)*delta)
      ck(HU*(3+F(2,q))/(16*A*A)<=F(15,4)*delta)
      ck(HH/(32*A**3)<=delta/4)

# Directed complete source, without any finite source truncation.
def source_laplace(v,N,t):
    S=v.denominator
    s=acb(0)
    for j in range(S):
        s += ar(b((N+1+j)*v)) * (-j*t).exp()
    return (-(N+1)*t).exp()*s/(1-(-S*t).exp())

def collapsed(c,A,lam):
    if not c: return (-lam*ar(A)).exp()/(6*lam)
    k=abs(c)
    om=fr(k*A)
    return (-lam*ar(A)).exp()*(ar(b(om))/lam+ar(k*(2*om-1))/lam**2+2*ar(k*k)/lam**3-2*ar(k)*(-lam*ar((1-om)/k)).exp()/(lam**2*(1-(-lam/ar(k)).exp())))

node_tests=0
for _ in range(32):
    x=F(rng.randint(-6,6),rng.randint(1,12))
    delta=F(1,rng.randint(1,25)); z=x+delta
    r,q=select((x+z)/2,delta)
    alpha=(z-r)/delta; beta=(x-r)/delta
    N=(delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
    A=N*delta
    J1=delta/(A*A)*sum((F(1,2)-F(j,q))*(b(r*(N+j)+alpha*A)-b(r*(N+j)+beta*A)) for j in range(1,q+1))
    U=abs(alpha)+abs(beta); W=2*max(alpha*alpha,beta*beta); HH=q*q*delta*delta
    for rho in (F(1,4),F(1),F(4),F(13)):
      for complex_strip in (False,True):
        v=arb.pi()/3 if complex_strip else arb(0)
        rr=ar(rho)*acb(0,v).exp()
        t=rr/N; lam=rr/ar(A)
        f=rr*rr/ar(delta*N*N)*(source_laplace(z,N,t)-source_laplace(x,N,t))
        f0=rr*rr/ar(q*q*A*A)*(collapsed(q*alpha,A,lam)-collapsed(q*beta,A,lam))
        f1=rr*rr*(-rr).exp()*ar(J1)
        e=f-f0-f1
        c=F(1,2) if complex_strip else F(1)
        local=ar(HH)*ar(rho*rho)*(-ar(c*rho)).exp()/ar(16*A*A)*(ar(U*(1+F(2,q)+2/c))+ar(2*W*A/(c*rho))+ar(rho*(1+1/c)/(4*A)))
        ck(abs(e)<local)
        if not complex_strip:
            uniform=ar(delta)*(-ar(rho)).exp()*ar(F(9,8)*rho+F(15,4)*rho*rho+rho**3/4)
            ck(abs(e)<uniform)
        node_tests += 1

# All-p schedule analytic inequalities, checked through 4000 exact p.
# pi²>9 and log2<3/4 imply the discretization exponential exceeds 2^(p+16).
# Left E <= 2s; right E < (2p+27)^2 * 2^(-2p-24).
for p in range(1,4001):
    ck((2*p+27)**2<=2**(p+10))
    ck(F(63,2**(p+16)-1)+F(1,2**(p+11))+F(1,2**(p+14)) < F(1,2**(p+9)))
ck(F(27,8)*4+F(7,4)*8+F(1,4)*16==F(63,2))
# Rational endpoint perturbation uses the same complete source and cutoff.
def exact_tail(v,N):
    S=v.denominator
    return sum((ar(b((N+j)*v))*arb(2).zeta(ar(F(N+j,S))) for j in range(1,S+1)),arb(0))/S**2

def modulus(N,h):
    if not h: return arb(0)
    if h<=F(1,4*N):
        return ar(h)*(1+ar(F(1,4*N)/h).log())
    return ar(F(1,4*N))

endpoint_tests=0
for _ in range(45):
    N=rng.randint(1,50)
    t=F(rng.randint(-10,10),rng.randint(1,12))
    h=F(rng.choice((-1,1)),rng.randint(2,40))
    actual=exact_tail(t+h,N)-exact_tail(t,N)
    ck(abs(actual)<modulus(N,abs(h)))
    # Direct finite envelope checks exercise both branches and negative shift.
    finite=sum((min(abs(h)/n,F(1,4*n*n)) for n in range(N+1,N+1001)),F(0))
    ck(ar(finite)<modulus(N,abs(h)))
    endpoint_tests+=1

result={"endpoint_modulus_tests":endpoint_tests,"assertions":count,"exact_pair_fixtures":len(fixtures),"direct_complete_period_nodes":node_tests,"schedule_integer_p_checks":4000,"precision_bits":ctx.prec,"status":"pass","scope":"finite supporting assertions and direct complete-period pointwise enclosures; no physical roots, kernel acceptance, or universal complexity claim"}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
